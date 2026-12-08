# ------------------------------------------------------------------------------
# func_nsst-core.R — NSST core: decomposition, reconstruction, SMC
# (one function per step of the algorithm:
#  PRECOMPUTE, DRAW_SCENARIO, STEP, LOG_POTENTIAL,
#  SMC_PASS, CSMC_SWEEP, DISPATCH, RECONSTRUCT, SF_PGAS)
#
# Predictor contact: ONLY through theta$F_batch (the A7 seam, func_nsst-fx.R).
# Nothing in this file may reference BART, dbarts, trees, or GPs.
#
# Conventions:
#   theta : list(F_batch, H, Hinv), Hinv %*% t(Hinv) = Sigma
#   spec  : list(S, perh, cross) — restriction primitives in their OWN units
#           (y-units / u-units); conversion through Hinv happens only inside
#           PRECOMPUTE
#   pre   : output of PRECOMPUTE — per-horizon patterns + stacked scenario law
#   All per-particle quantities are BATCHED: matrices with one row per
#   particle; exactly one F_batch call per horizon per pass.
# ------------------------------------------------------------------------------

# informative rank-deficiency error (condition class nsst_rank_error)
rank_error <- function(msg) {
  stop(structure(list(message = paste0("A3 RankError: ", msg), call = NULL),
                 class = c("nsst_rank_error", "error", "condition")))
}

# ------------------------------------------------------------------------------
# internal: echelonize observable-loading rows by terminal horizon
# L: q_obs x (n*S) loadings on the stacked y. Rows are
# grouped by resolution time tau_j = max{h : row j loads on horizon h}; if the
# terminal-loading blocks are rank-deficient within a group, an invertible
# (orthogonal, block-row) transformation A zeroes the terminal loadings of the
# dependent rows, demoting them to earlier resolution times — content-free
# reindexing, since z |-> Az is a bijection. Unrepairable redundancy (a row
# transformed to zero loadings everywhere) raises the A3 RankError.
echelonize_rows <- function(L, n, S, tol = 1e-10) {
  qo <- nrow(L)
  A <- diag(qo)
  echelonized <- FALSE
  blk <- function(h) ((h - 1) * n + 1):(h * n)
  row_tau <- function(row) {
    nz <- abs(row) > tol * max(abs(row), 1e-300)
    hs <- which(vapply(1:S, function(h) any(nz[blk(h)]), logical(1)))
    if (length(hs) == 0) return(0L)                    # zero row
    max(hs)
  }
  taus <- vapply(seq_len(qo), function(i) row_tau(L[i, ]), integer(1))
  if (any(taus == 0L)) rank_error("observable restriction row with zero loadings")

  for (h in S:1) {
    rows <- which(taus == h)
    m <- length(rows)
    if (m == 0) next
    B <- L[rows, blk(h), drop = FALSE]
    sv <- svd(B)
    rk <- sum(sv$d > tol * max(sv$d, 1e-300))
    if (rk < m) {
      echelonized <- TRUE
      group_scale <- max(abs(L[rows, , drop = FALSE]))
      Ah <- t(svd(B, nu = m)$u)                        # m x m orthogonal
      Lg <- Ah %*% L[rows, , drop = FALSE]
      # zero the transform's numerical dust EXACTLY, judged against the group
      # scale (an all-tiny row must read as a redundant zero row, not as a
      # spurious restriction with catastrophic Gpinv)
      Lg[abs(Lg) < 1e-12 * group_scale] <- 0
      L[rows, ] <- Lg
      A[rows, ] <- Ah %*% A[rows, , drop = FALSE]
      demoted <- rows[(rk + 1):m]
      L[demoted, blk(h)] <- 0                          # exact zero terminal block
      for (i in demoted) {
        nzb <- which(vapply(1:S, function(k) any(L[i, blk(k)] != 0), logical(1)))
        if (length(nzb) == 0)
          rank_error(sprintf(
            "redundant cross-horizon restriction (row transformed to zero at horizon %d)", h))
        taus[i] <- max(nzb)
      }
    }
  }
  list(L = L, A = A, taus = taus, echelonized = echelonized)
}

# ------------------------------------------------------------------------------
# Covariance checks. All discrepancies
# are coordinate-scaled max absolute errors; tau uses the spectral norm.
covariance_error <- function(category, label, detail) {
  stop(structure(list(message = paste0(label, ": ", detail), call = NULL,
                      category = category),
                 class = c("nsst_covariance_error", "error", "condition")))
}

covariance_input <- function(Omega, q = nrow(as.matrix(Omega)), label = "Omega") {
  if (!is.numeric(Omega) || is.complex(Omega))
    covariance_error("nonnumeric", label, "covariance must be real numeric")
  Omega <- as.matrix(Omega)
  if (!identical(dim(Omega), as.integer(c(q, q))))
    covariance_error("dimension", label, sprintf("expected a %d x %d covariance", q, q))
  if (any(!is.finite(Omega)))
    covariance_error("nonfinite", label, "covariance contains nonfinite entries")
  if (any(diag(Omega) < 0))
    covariance_error("negative_diagonal", label, "negative diagonal variance")
  hard <- diag(Omega) == 0
  if (any(Omega[hard, , drop = FALSE] != 0) || any(Omega[, hard, drop = FALSE] != 0))
    covariance_error("hard_cross", label, "nonzero covariance involving an exact zero variance")
  soft <- which(!hard); d <- sqrt(diag(Omega)[soft])
  R <- Omega[soft, soft, drop = FALSE] / outer(d, d)
  if (any(!is.finite(R)))
    covariance_error("nonfinite", label, "covariance cannot be equilibrated in finite arithmetic")
  tau <- 64 * q * .Machine$double.eps * if(length(soft)) max(1, norm(R, "2")) else 1
  if (!is.finite(tau))
    covariance_error("nonfinite", label, "scaled covariance norm is nonfinite")
  if (length(soft) && norm(R - t(R), "2") > tau)
    covariance_error("asymmetric", label, "asymmetry exceeds the coordinate-scaled roundoff envelope")
  Rs <- R / 2 + t(R) / 2
  ch <- if(length(soft)) tryCatch(chol(Rs), error = function(e) NULL) else matrix(0,0,0)
  eig <- NULL
  if (is.null(ch)) {
    eig <- eigen(Rs, symmetric = TRUE)
    if (any(eig$values < -tau))
      covariance_error("indefinite", label, "negative eigenvalue exceeds the coordinate-scaled roundoff envelope")
  }
  list(requested = Omega, q = q, hard = hard, soft = soft, d = d,
       R = R, tau = tau, ch = ch, eig = eig)
}

# A supplied factor is used for assembly: an invertible row transformation
# propagates primitive positive directions without forming a covariance and
# then trying to recover those directions from its rounded entries.
covariance_law <- function(Omega, q = nrow(as.matrix(Omega)), label = "Omega",
                           factor = NULL, rank = NULL, reasons = character()) {
  v <- covariance_input(Omega, q, label)
  if (is.null(factor)) {
    factor <- matrix(0, q, q); rank <- length(v$soft)
    if (rank) {
      # Exact zero cross-block entries identify independent components. Solve
      # these separately, so an unrelated scale/eigenvalue cannot manufacture
      # a positive direction in an exactly singular component.
      remaining <- seq_along(v$soft); components <- list()
      while (length(remaining)) {
        group <- remaining[1L]
        repeat {
          linked <- which(colSums(abs(v$R[group,,drop=FALSE])) > 0 |
                          rowSums(abs(v$R[,group,drop=FALSE])) > 0)
          next_group <- sort(unique(c(group, linked)))
          if (identical(group, next_group)) break
          group <- next_group
        }
        components[[length(components)+1L]] <- group
        remaining <- setdiff(remaining, group)
      }
      if (length(components) > 1L) {
        rank <- 0L
        for (group in components) {
          ii <- v$soft[group]
          block <- covariance_law(v$requested[ii,ii,drop=FALSE], label=label)
          factor[ii,ii] <- block$Omega_half
          rank <- rank + block$numerical_rank
          reasons <- c(reasons, block$correction_reason)
        }
      } else if (!is.null(v$ch)) {
        B <- t(v$ch)
        factor[v$soft, v$soft] <- B * v$d
      } else {
        lam <- v$eig$values
        if (any(lam > 0 & lam <= v$tau))
          covariance_error("representation", label,
                           "singular factorization has an unresolved positive eigenvalue within the roundoff envelope; no direction was thresholded")
        if (any(lam < 0)) reasons <- c(reasons, "negative eigenvalues within envelope corrected to zero")
        lam[lam < 0] <- 0       # NEVER threshold a positive eigenvalue.
        rank <- sum(lam > 0)
        B <- sweep(v$eig$vectors, 2, sqrt(lam), "*")
        # Restore the supplied diagonal after the bounded negative correction.
        B <- B / sqrt(rowSums(B^2))
        factor[v$soft, v$soft] <- B * v$d
      }
    }
  }
  if (!is.matrix(factor) || !identical(dim(factor), as.integer(c(q,q))) ||
      any(!is.finite(factor)))
    covariance_error("nonfinite", label, "factor is not a finite q x q matrix")
  if (any(factor[v$hard, , drop=FALSE] != 0))
    covariance_error("representation", label,
                     "transformed zero variance has a nonzero propagated factor; cancellation is unresolved")
  effective <- tcrossprod(factor)
  if (any(!is.finite(effective)) || any(diag(effective)[v$soft] <= 0))
    covariance_error("representation", label, "factor overflows or loses a positive coordinate variance")
  discrepancy <- if(length(v$soft))
    max(abs((effective-v$requested)[v$soft,v$soft,drop=FALSE]/outer(v$d,v$d))) else 0
  if (!is.finite(discrepancy) || discrepancy > 4*v$tau)
    covariance_error("representation", label, "realized scaled factor discrepancy exceeds 4*tau")
  if (rank > 0) {
    ds <- svd(factor[v$soft,,drop=FALSE] / v$d, nu=0, nv=0)$d
    if (length(ds) < rank || any(ds[seq_len(rank)] <= 0))
      covariance_error("representation", label, "propagated factor lost a retained direction")
  }
  if (any(v$R != t(v$R))) reasons <- c(reasons, "asymmetry within envelope symmetrized")
  if (any(effective != v$requested)) reasons <- c(reasons, "reported factor reconstruction roundoff")
  reasons <- unique(reasons[reasons != "none"])
  list(Omega_requested = v$requested, Omega_effective = effective,
       Omega = effective, Omega_half = factor, scaled_discrepancy = discrepancy,
       correction_reason = if(length(reasons)) paste(reasons, collapse="; ") else "none",
       numerical_rank = as.integer(rank), hard_mask = v$hard, tau = v$tau)
}

# ------------------------------------------------------------------------------
# PRECOMPUTE
# Assembles, per horizon: the constraint loading G_h = [Aobs_h Hinv ; Ru_h]
# (obs rows converted to shock units through Hinv HERE and nowhere else),
# pseudo-inverse / kernel / logdet from ONE SVD per distinct pattern, and the
# pre-terminal loadings feeding the m_h partial sums; plus the stacked
# scenario law (r, Omega, Omega_half) in canonical order.
#
# Canonical z ordering: rows sorted by resolution horizon; within a horizon,
# observable-type rows (per-horizon rows, then cross rows, in input order —
# possibly transformed by echelonization) come before shock rows.
#
# spec:
#   spec$S       : number of horizons
#   spec$perh    : length-S list; NULL or list(Ry = qy x n | NULL, ry, Oy,
#                                              Ru = qu x n | NULL, ru, Ou)
#   spec$cross   : list of list(L = 1 x (n*S) loadings on stacked y,
#                               r = numeric(1), omega = numeric(1))
PRECOMPUTE <- function(theta, spec, tol = 1e-10) {
  n <- nrow(theta$Hinv)
  S <- spec$S
  stopifnot(length(spec$perh) == S)
  blk <- function(h) ((h - 1) * n + 1):(h * n)

  ## ---- collect observable-type rows on the stacked y ------------------------
  Lobs <- matrix(0, 0, n * S)
  robs <- numeric(0)
  Vobs <- matrix(0, 0, 0)
  Fobs <- matrix(0, 0, 0)
  primitive_rank <- 0L; primitive_reasons <- character()
  primitive_laws <- list()
  # Validate ALL primitive blocks before any echelonization or assembly.
  for (h in seq_len(S)) {
    ph <- spec$perh[[h]]
    if (!is.null(ph$Ry)) primitive_laws[[paste0("y",h)]] <-
      covariance_law(ph$Oy, nrow(as.matrix(ph$Ry)), paste0("Oy at horizon ",h))
    if (!is.null(ph$Ru)) primitive_laws[[paste0("u",h)]] <-
      covariance_law(ph$Ou, nrow(as.matrix(ph$Ru)), paste0("Ou at horizon ",h))
  }
  for (i in seq_along(spec$cross)) {
    cr <- spec$cross[[i]]
    qc <- if(is.matrix(cr$L)) nrow(cr$L) else 1L
    primitive_laws[[paste0("c",i)]] <- covariance_law(cr$omega, qc, paste0("cross omega ",i))
  }
  for (law in primitive_laws) {
    primitive_rank <- primitive_rank + law$numerical_rank
    primitive_reasons <- c(primitive_reasons, law$correction_reason)
  }
  add_V <- function(V, block) {                        # grow block-diagonal
    q0 <- nrow(V); q1 <- nrow(block)
    out <- matrix(0, q0 + q1, q0 + q1)
    if (q0 > 0) out[1:q0, 1:q0] <- V
    if (q1 > 0) out[q0 + 1:q1, q0 + 1:q1] <- block
    out
  }
  for (h in 1:S) {
    ph <- spec$perh[[h]]
    if (!is.null(ph) && !is.null(ph$Ry)) {
      Ry <- as.matrix(ph$Ry)
      stopifnot(ncol(Ry) == n, length(ph$ry) == nrow(Ry),
                all(dim(as.matrix(ph$Oy)) == nrow(Ry)))
      Lh <- matrix(0, nrow(Ry), n * S); Lh[, blk(h)] <- Ry
      Lobs <- rbind(Lobs, Lh)
      robs <- c(robs, ph$ry)
      Vobs <- add_V(Vobs, as.matrix(ph$Oy))
      Fobs <- add_V(Fobs, primitive_laws[[paste0("y",h)]]$Omega_half)
    }
  }
  for (i in seq_along(spec$cross)) {
    cr <- spec$cross[[i]]
    # each cross element is one row (L a vector, omega scalar) or, as an extension needed for the reindexing-invariance gate
    # 4e, a multi-row block (L a k x nS matrix, omega a full k x k covariance)
    L <- if (is.matrix(cr$L)) cr$L else matrix(as.numeric(cr$L), 1)
    stopifnot(ncol(L) == n * S, length(cr$r) == nrow(L))
    Om_c <- as.matrix(cr$omega)
    stopifnot(all(dim(Om_c) == nrow(L)))
    Lobs <- rbind(Lobs, L)
    robs <- c(robs, cr$r)
    Vobs <- add_V(Vobs, Om_c)
    Fobs <- add_V(Fobs, primitive_laws[[paste0("c",i)]]$Omega_half)
  }
  q_obs <- nrow(Lobs)

  ## ---- echelonize by terminal horizon; transform (r, V) by the same A -------
  if (q_obs > 0) {
    ech <- echelonize_rows(Lobs, n, S, tol)
    Lt <- ech$L
    rt <- as.numeric(ech$A %*% robs)
    Vt <- ech$A %*% Vobs %*% t(ech$A)
    Ft <- ech$A %*% Fobs
    # Cancellation is judged against the propagated absolute quadratic form,
    # not a global variance cutoff. Structurally hard rows have scale zero.
    # Reject unresolved cancellation; never manufacture a hard coordinate.
    propagated_scale <- diag(abs(ech$A) %*% abs(Vobs) %*% t(abs(ech$A)))
    cancellation_bound <- 64*q_obs*.Machine$double.eps*propagated_scale
    if (any(!is.finite(propagated_scale)) ||
        any(propagated_scale > 0 & diag(Vt) <= cancellation_bound))
      covariance_error("representation", "observable covariance transformation",
                       "variance cancellation is unresolved at the propagated primitive scale; no hard coordinate was introduced")
    taus <- ech$taus
    echelonized <- ech$echelonized
  } else {
    Lt <- Lobs; rt <- robs; Vt <- Vobs; Ft <- Fobs
    taus <- integer(0); echelonized <- FALSE
  }

  ## ---- canonical ordering and global (r, Omega) ------------------------------
  ord <- order(taus, seq_along(taus))                  # by resolution time
  Lt <- Lt[ord, , drop = FALSE]; rt <- rt[ord]
  Vt <- Vt[ord, ord, drop = FALSE]; taus <- taus[ord]
  Ft <- Ft[ord, , drop = FALSE]

  qu_h <- integer(S); Ru_list <- vector("list", S)
  ru_list <- vector("list", S); Ou_list <- vector("list", S)
  for (h in 1:S) {
    ph <- spec$perh[[h]]
    if (!is.null(ph) && !is.null(ph$Ru)) {
      Ru <- as.matrix(ph$Ru)
      stopifnot(ncol(Ru) == n, length(ph$ru) == nrow(Ru),
                all(dim(as.matrix(ph$Ou)) == nrow(Ru)))
      qu_h[h] <- nrow(Ru); Ru_list[[h]] <- Ru
      ru_list[[h]] <- ph$ru; Ou_list[[h]] <- as.matrix(ph$Ou)
    } else {
      Ru_list[[h]] <- matrix(0, 0, n)
      ru_list[[h]] <- numeric(0); Ou_list[[h]] <- matrix(0, 0, 0)
    }
  }

  q <- q_obs + sum(qu_h)
  r_all <- numeric(q)
  Omega <- matrix(0, q, q)
  Omega_half <- matrix(0, q, q)
  obs_idx_h <- shock_idx_h <- vector("list", S)        # canonical z indices
  pos <- 0L
  obs_canon <- integer(q_obs)                          # canonical index per Lt row
  for (h in 1:S) {
    io <- which(taus == h)
    if (length(io) > 0) {
      obs_idx_h[[h]] <- pos + seq_along(io)
      obs_canon[io] <- obs_idx_h[[h]]
      pos <- pos + length(io)
    } else obs_idx_h[[h]] <- integer(0)
    if (qu_h[h] > 0) {
      shock_idx_h[[h]] <- pos + 1:qu_h[h]
      pos <- pos + qu_h[h]
    } else shock_idx_h[[h]] <- integer(0)
  }
  if (q_obs > 0) {
    r_all[obs_canon] <- rt
    Omega[obs_canon, obs_canon] <- Vt
    Omega_half[obs_canon, seq_len(q_obs)] <- Ft
  }
  for (h in 1:S) if (qu_h[h] > 0) {
    r_all[shock_idx_h[[h]]] <- ru_list[[h]]
    Omega[shock_idx_h[[h]], shock_idx_h[[h]]] <- Ou_list[[h]]
    cols <- q_obs + sum(qu_h[seq_len(h-1L)]) + seq_len(qu_h[h])
    Omega_half[shock_idx_h[[h]], cols] <- primitive_laws[[paste0("u",h)]]$Omega_half
  }

  law <- covariance_law(Omega, q, "assembled scenario covariance",
                        factor=Omega_half, rank=primitive_rank, reasons=primitive_reasons)
  law$primitive_laws <- primitive_laws

  ## ---- per-horizon patterns: one SVD per distinct G ----------
  svd_cache <- new.env(parent = emptyenv())
  pat <- vector("list", S)
  v_pos <- 0L
  for (h in 1:S) {
    io <- which(taus == h)
    Aobs <- Lt[io, blk(h), drop = FALSE]               # terminal loadings, y-units
    Lpre <- Lt[io, , drop = FALSE]                     # pre-terminal loadings
    if (length(io) > 0) for (k in h:S) Lpre[, blk(k)] <- 0
    Ru <- Ru_list[[h]]
    G <- rbind(Aobs %*% theta$Hinv, Ru)                # <- the ONLY Hinv conversion
    q_h <- nrow(G)
    if (q_h > n)
      rank_error(sprintf("q_h = %d > n = %d restrictions resolve at horizon %d (over-identified)",
                         q_h, n, h))
    if (q_h > 0) {
      key <- paste(format(G, digits = 17), collapse = ",")
      if (!is.null(svd_cache[[key]])) {
        dec <- svd_cache[[key]]
      } else {
        sv <- svd(G, nu = q_h, nv = n)
        if (any(sv$d < tol * max(sv$d, 1e-300)))
          rank_error(sprintf(
            "G_%d is rank-deficient (singular values %s): joint rank of stacked [Ry Hinv; Ru] fails at horizon %d",
            h, paste(sprintf("%.2e", sv$d), collapse = ", "), h))
        dec <- list(
          Gpinv  = sv$v[, 1:q_h, drop = FALSE] %*% diag(1 / sv$d, q_h) %*% t(sv$u),
          Gker   = t(sv$v[, seq_len(n - q_h) + q_h, drop = FALSE]),  # orthonormal rows
          U = sv$u, d = sv$d,
          logdet = 2 * sum(log(sv$d)))
        svd_cache[[key]] <- dec
      }
      pat[[h]] <- list(q = q_h, G = G, Gpinv = dec$Gpinv, Gker = dec$Gker,
                       U = dec$U, d = dec$d, logdet = dec$logdet,
                       condition_number = max(dec$d)/min(dec$d), rank_tolerance = tol,
                       sel = c(obs_idx_h[[h]], shock_idx_h[[h]]),
                       vsel = if (q_h < n) v_pos + 1:(n - q_h) else integer(0),
                       q_obs = length(io), Aobs = Aobs, Lpre = Lpre,
                       qu = qu_h[h], Ru = Ru)
    } else {
      pat[[h]] <- list(q = 0L, G = matrix(0, 0, n), Gpinv = matrix(0, n, 0),
                       Gker = diag(n), U = matrix(0, 0, 0), d = numeric(0), logdet = 0,
                       condition_number = 1, rank_tolerance = tol,
                       sel = integer(0), vsel = v_pos + 1:n,
                       q_obs = 0L, Aobs = matrix(0, 0, n),
                       Lpre = matrix(0, 0, n * S), qu = 0L, Ru = matrix(0, 0, n))
    }
    v_pos <- v_pos + (n - q_h)
  }

  list(pat = pat,
       nu = c(list(r = r_all), law),
       q = q, nv = n * S - q, S = S, n = n,
       Lt = Lt, obs_canon = obs_canon, taus = taus, echelonized = echelonized)
}

# ------------------------------------------------------------------------------
# DRAW_SCENARIO — z = r + Omega_half %*% eta. Hard rows (exact zero rows
# of Omega_half) return r bitwise — no special-casing downstream.
# Non-Gaussian nu (e.g. ELICIT_NU's shifted pushforward)
# supplies a $sampler closure instead — nothing else in the machinery uses
# Gaussianity of nu (it enters only at this step).
DRAW_SCENARIO <- function(nu) {
  if (!is.null(nu$sampler)) return(as.numeric(nu$sampler()))
  as.numeric(nu$r + nu$Omega_half %*% rnorm(ncol(nu$Omega_half)))
}

# ------------------------------------------------------------------------------
# particle state: lag windows + reconstructed path.
# Smat  : N x (n*p) lag windows, most recent first (F_batch convention)
# Ypath : N x (n*S) reconstructed forecasts, block h = y_{T+h}; feeds the
#         cross-horizon partial sums Lpre %*% ystack
STATE_INIT <- function(s0, N, n, S) {
  list(Smat = matrix(s0, N, length(s0), byrow = TRUE),
       Ypath = matrix(0, N, n * S))
}

# predictable mean m_h: for observable
# rows, terminal-loading times F(x) plus accumulated pre-terminal partial
# sums; zero for shock rows. Fx must be F_batch(state$Smat) for the CURRENT
# horizon (passed in so one F-evaluation serves potential + step).
MH_BATCH <- function(pat, Fx, state) {
  N <- nrow(Fx)
  if (pat$q == 0) return(matrix(0, N, 0))
  m <- matrix(0, N, pat$q)
  if (pat$q_obs > 0)
    m[, 1:pat$q_obs] <- Fx %*% t(pat$Aobs) + state$Ypath %*% t(pat$Lpre)
  m
}

# ------------------------------------------------------------------------------
# STEP (batched over particles): pin the constrained
# coordinate, draw only the free one, reconstruct the shock and the outcome.
#   zeta = z_h - m ; u = Gpinv zeta + Gker' v ; y = F(x) + Hinv u
# Returns the updated state plus U (shocks) and Ynew.
STEP <- function(theta, pat, state, h, z, V, Fx, m) {
  N <- nrow(state$Smat)
  n <- ncol(Fx)
  if (pat$q > 0) {
    zeta <- matrix(z[pat$sel], N, pat$q, byrow = TRUE) - m
    U <- zeta %*% t(pat$Gpinv) + V %*% pat$Gker
  } else {
    U <- V
  }
  Ynew <- Fx + U %*% t(theta$Hinv)
  np <- ncol(state$Smat)
  state$Smat <- if (np > n) cbind(Ynew, state$Smat[, 1:(np - n), drop = FALSE]) else Ynew
  state$Ypath[, ((h - 1) * n + 1):(h * n)] <- Ynew
  list(state = state, U = U, Ynew = Ynew)
}

# ------------------------------------------------------------------------------
# RECONSTRUCT — Psi_theta: map
# (z, v) to the outcome path y (S x n) and shocks u (S x n). Exactly one
# F_batch call per horizon.
RECONSTRUCT <- function(theta, pre, z, v, s0) {
  n <- pre$n; S <- pre$S
  state <- STATE_INIT(s0, 1L, n, S)
  Ymat <- Umat <- matrix(NA_real_, S, n)
  for (h in 1:S) {
    pat <- pre$pat[[h]]
    Fx <- theta$F_batch(state$Smat)
    m <- MH_BATCH(pat, Fx, state)
    V <- matrix(v[pat$vsel], 1)
    st <- STEP(theta, pat, state, h, z, V, Fx, m)
    state <- st$state
    Ymat[h, ] <- st$Ynew
    Umat[h, ] <- st$U
  }
  list(y = Ymat, u = Umat)
}

# ==============================================================================
# SMC core
# ==============================================================================

# log-sum-exp and effective sample size on log weights
logsumexp <- function(lw) {
  m <- max(lw)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(lw - m)))
}

ess_logw <- function(lw) {
  w <- exp(lw - max(lw))
  sum(w)^2 / sum(w^2)
}

# ------------------------------------------------------------------------------
# LOG_POTENTIAL:
#   g_h = phi(z_h; m_h, G_h G_h') — FIXED covariance, path-dependent mean;
# APF timing: weigh BEFORE mutating (m needs only s_{h-1}), so the current
# horizon contributes zero weight variance; all weight comes from strictly
# future constraints. Structural tripwire: this — the
# tilt potential at the SCENARIO draw z — is the only potential used by the
# tilt sampler; the Bayes potential phi(r_h; ., Omega_h) at the DATA exists
# only in the explicitly named comparator (func_nsst-aux.R).
LOG_POTENTIAL <- function(pat, z, m) {
  N <- nrow(m)
  if (pat$q == 0) return(rep(0, N))
  resid <- matrix(z[pat$sel], N, pat$q, byrow = TRUE) - m
  w <- crossprod(pat$U, t(resid)) / pat$d
  quadratic <- colSums(w^2)
  if (any(!is.finite(quadratic)))
    stop(sprintf("LOG_POTENTIAL: nonfinite whitened quadratic (min singular value %.3e, condition %.3e); residual is outside finite numerical range",
                 min(pat$d), max(pat$d)/min(pat$d)))
  -0.5 * quadratic - 0.5 * pat$logdet - 0.5 * pat$q * log(2 * pi)
}

# internal: reorder all per-particle objects by resampled ancestor indices
resample_rows <- function(state, Vhist, Fx, m, idx) {
  list(state = list(Smat = state$Smat[idx, , drop = FALSE],
                    Ypath = state$Ypath[idx, , drop = FALSE]),
       Vhist = Vhist[idx, , drop = FALSE],
       Fx = Fx[idx, , drop = FALSE],
       m = m[idx, , drop = FALSE])
}

# ------------------------------------------------------------------------------
# SMC_PASS — one unconditional SMC pass with the potentials g_h at z
# (warm start), returning a selected path v* and the UNBIASED log-normalizing
# constant estimate log Zhat, E[exp(logZ)] = p_z(z) (feeds the KL plausibility
# metric). Adaptive multinomial resampling at ESS < N/2.
# Exactly one batched F_batch call per horizon. h_max < S (GIRF path only)
# stops after horizon h_max; columns of later horizons
# stay 0 and are drawn by the caller. The default h_max = S is unchanged.
SMC_PASS <- function(theta, pre, z, N, s0, return_ess = FALSE, h_max = pre$S) {
  n <- pre$n; S <- pre$S
  stopifnot(length(h_max) == 1L, h_max %in% 0:S)
  state <- STATE_INIT(s0, N, n, S)
  Vhist <- matrix(0, N, pre$nv)
  logW <- rep(0, N)
  logZ <- 0
  ess_h <- rep(NA_real_, S)
  for (h in seq_len(h_max)) {
    pat <- pre$pat[[h]]
    Fx <- theta$F_batch(state$Smat)
    m <- MH_BATCH(pat, Fx, state)
    logw <- LOG_POTENTIAL(pat, z, m)
    ## unbiased ladder: logZ += log( sum W g / sum W )
    logZ <- logZ + logsumexp(logW + logw) - logsumexp(logW)
    logW <- logW + logw
    ess_h[h] <- ess_logw(logW)
    if (ess_logw(logW) < N / 2) {                       # multinomial resampling
      p <- exp(logW - logsumexp(logW))
      idx <- sample.int(N, N, replace = TRUE, prob = p)
      rs <- resample_rows(state, Vhist, Fx, m, idx)
      state <- rs$state; Vhist <- rs$Vhist; Fx <- rs$Fx; m <- rs$m
      logW <- rep(0, N)
    }
    nv_h <- n - pat$q
    V <- matrix(rnorm(N * nv_h), N, nv_h)
    if (nv_h > 0) Vhist[, pat$vsel] <- V
    state <- STEP(theta, pat, state, h, z, V, Fx, m)$state
  }
  jstar <- sample.int(N, 1, prob = exp(logW - logsumexp(logW)))
  out <- list(v = Vhist[jstar, ], logZ = logZ)
  if (return_ess) out$ess <- ess_h
  out
}

# ------------------------------------------------------------------------------
# ANCESTOR_LOGW — log ancestor-sampling weights for the reference path at
# horizon h (Lindsten, Jordan & Schoen 2014, non-Markovian form). The state of
# the chain is the vector of free innovations v, i.i.d. N(0, I) a priori, so no
# transition density enters: the weight of history i is the product of the
# potentials g_s, s = h..h_to, of the path that continues history i with the
# reference's free innovations v_ref from horizon h on,
#   log a_i = sum_{s=h}^{h_to} log g_s(v^i_{1:h-1}, v_ref_{h:s-1}).
# The term s = h is logw (already computed); each further horizon costs one
# F_batch call on all N rows. Exact for h_to = last path-dependent horizon;
# a smaller h_to truncates the product.
ANCESTOR_LOGW <- function(theta, pre, z, v_ref, state, Fx, m, logw, h, h_to) {
  N <- nrow(Fx)
  la <- logw
  s <- h
  while (s < h_to) {
    pat <- pre$pat[[s]]
    V <- matrix(v_ref[pat$vsel], N, pre$n - pat$q, byrow = TRUE)
    state <- STEP(theta, pat, state, s, z, V, Fx, m)$state
    s <- s + 1L
    Fx <- theta$F_batch(state$Smat)
    m <- MH_BATCH(pre$pat[[s]], Fx, state)
    la <- la + LOG_POTENTIAL(pre$pat[[s]], z, m)
  }
  la
}

# ------------------------------------------------------------------------------
# CSMC_SWEEP — one conditional SMC sweep holding v_ref as the
# retained reference path (particle N). CONDITIONAL MULTINOMIAL resampling at
# every horizon (the invariance and uniform-ergodicity results are
# proved for it; no systematic option exists in this code path). The kernel
# leaves pi_z exactly invariant for every N >= 2.
# h_max as in SMC_PASS (GIRF path only; default S unchanged).
# ancestor = FALSE (default): plain CSMC, particle N keeps its own ancestor.
# ancestor = TRUE: at every horizon h > 1 the ancestor of particle N is drawn
# with the weights of ANCESTOR_LOGW. With as_lag = Inf the kernel still leaves
# pi_z exactly invariant; a finite as_lag truncates the weights and does not.
# return_paths = TRUE returns list(v, Ypath) with the N candidate paths of the
# sweep (rows; horizon blocks of n) besides the new reference; no extra draws.
CSMC_SWEEP <- function(theta, pre, z, v_ref, N, s0, h_max = pre$S,
                       ancestor = FALSE, as_lag = Inf, return_paths = FALSE) {
  n <- pre$n; S <- pre$S
  stopifnot(length(h_max) == 1L, h_max %in% 0:S)
  if (ancestor) h_as <- min(LAST_PATH_DEPENDENT_HORIZON(pre), h_max)
  state <- STATE_INIT(s0, N, n, S)
  Vhist <- matrix(0, N, pre$nv)
  for (h in seq_len(h_max)) {
    pat <- pre$pat[[h]]
    Fx <- theta$F_batch(state$Smat)
    m <- MH_BATCH(pat, Fx, state)
    logw <- LOG_POTENTIAL(pat, z, m)
    p <- exp(logw - logsumexp(logw))
    idx <- c(sample.int(N, N - 1, replace = TRUE, prob = p), N)  # cond. multinomial
    if (ancestor && h > 1L) {                          # histories at h = 1 are identical
      la <- ANCESTOR_LOGW(theta, pre, z, v_ref, state, Fx, m, logw, h,
                          min(h + as_lag, h_as))
      idx[N] <- sample.int(N, 1, prob = exp(la - logsumexp(la)))
    }
    rs <- resample_rows(state, Vhist, Fx, m, idx)
    state <- rs$state; Vhist <- rs$Vhist; Fx <- rs$Fx; m <- rs$m
    nv_h <- n - pat$q
    V <- matrix(rnorm(N * nv_h), N, nv_h)
    if (nv_h > 0) {
      V[N, ] <- v_ref[pat$vsel]                        # reference re-inserted
      Vhist[, pat$vsel] <- V
    }
    state <- STEP(theta, pat, state, h, z, V, Fx, m)$state
  }
  # terminal weights are uniform (all potentials consumed by the per-horizon
  # conditional resampling); draw the new reference uniformly
  jstar <- sample.int(N, 1)
  if (return_paths) return(list(v = Vhist[jstar, ], Ypath = state$Ypath))
  Vhist[jstar, ]
}

# ------------------------------------------------------------------------------
# DISPATCH — the fast-path condition: exact i.i.d.
# forward sampling obtains iff no path-dependent potential lies strictly in
# the future of any free innovation. A potential is path-dependent iff its
# horizon has observable-type rows at k > 1 (m_k involves F(x_k) and/or
# pre-terminal partial sums; at k = 1 the mean is data-determined).
DISPATCH <- function(pre) {
  S <- pre$S
  pathdep <- vapply(1:S, function(k) pre$pat[[k]]$q_obs > 0 && k > 1, logical(1))
  for (h in 1:S) {
    if (pre$n - pre$pat[[h]]$q > 0 && h < S && any(pathdep[(h + 1):S]))
      return(FALSE)
  }
  TRUE
}

# LAST_PATH_DEPENDENT_HORIZON — h*: the largest
# horizon k > 1 with observable-type rows, by the DISPATCH criterion above;
# shock-type rows do not count. 0 if there is none. No potential after h*
# depends on the path, so free innovations of horizons >= h* are untilted
# given the past.
LAST_PATH_DEPENDENT_HORIZON <- function(pre) {
  k <- which(vapply(seq_len(pre$S), function(h) pre$pat[[h]]$q_obs > 0 && h > 1,
                    logical(1)))
  if (length(k)) max(k) else 0L
}

# ------------------------------------------------------------------------------
# SF_PGAS — Algorithm 1, conditional on
# one theta. Per output draw j: ONE fresh scenario draw z_j (never refreshed
# inside the inner sweeps: z is drawn here and passed
# const into the sweeps), then either the fast path (exact i.i.d.,
# free coordinates plain N(0, I)) or warm start + M CSMC sweeps; finally
# reconstruct. Outputs are i.i.d. across j.
#   Returns: Y (J x S x n), U (J x S x n), Z (J x q), logZ (J), fast flag.
# average = "last" or "pool" adds Ybar (J x S x n): per output draw the equal-
# weight mean over the N candidate paths of the last sweep ("last") or of
# sweeps floor(M/2)+1..M ("pool"). The terminal weights of a sweep are uniform,
# so Ybar has the same expectation given (theta, z) as the kept path Y, with
# smaller variance. Ybar estimates conditional means only; quantiles and fans
# need Y. On the fast path Ybar = Y. Y, U, Z, logZ and the random-number
# stream do not depend on average.
SF_PGAS <- function(theta, pre, s0, N = 256, M = 25, J = 100,
                    use_dispatch = TRUE, average = c("none", "last", "pool")) {
  average <- match.arg(average)
  n <- pre$n; S <- pre$S
  fast <- use_dispatch && DISPATCH(pre)
  avg <- average != "none"
  stopifnot(!avg || M >= 1)
  if (avg) {
    w_avg <- if (average == "last") M else (M %/% 2 + 1):M
    Ybar <- array(NA_real_, dim = c(J, S, n))
  }
  Y <- U <- array(NA_real_, dim = c(J, S, n))
  Z <- matrix(NA_real_, J, pre$q)
  logZ <- rep(NA_real_, J)
  for (j in 1:J) {
    z <- DRAW_SCENARIO(pre$nu)
    if (fast) {
      # fast path: no weighting; one single-particle forward pass gives
      # an exact i.i.d. draw AND the exact log p_z(z) (all potentials are
      # constant across particles by the dispatch condition)
      v <- rnorm(pre$nv)
      state <- STATE_INIT(s0, 1L, n, S)
      lZ <- 0
      for (h in 1:S) {
        pat <- pre$pat[[h]]
        Fx <- theta$F_batch(state$Smat)
        m <- MH_BATCH(pat, Fx, state)
        lZ <- lZ + LOG_POTENTIAL(pat, z, m)
        V <- matrix(v[pat$vsel], 1)
        st <- STEP(theta, pat, state, h, z, V, Fx, m)
        state <- st$state
        Y[j, h, ] <- st$Ynew
        U[j, h, ] <- st$U
      }
      logZ[j] <- lZ
      if (avg) Ybar[j, , ] <- Y[j, , ]
    } else {
      ws <- SMC_PASS(theta, pre, z, N, s0)             # warm start + free Zhat
      v <- ws$v
      if (avg) acc <- numeric(n * S)
      if (M > 0) for (mm in 1:M) {
        if (avg) {
          sw <- CSMC_SWEEP(theta, pre, z, v, N, s0, return_paths = TRUE)
          v <- sw$v
          if (mm %in% w_avg) acc <- acc + colMeans(sw$Ypath)
        } else {
          v <- CSMC_SWEEP(theta, pre, z, v, N, s0)
        }
      }
      rec <- RECONSTRUCT(theta, pre, z, v, s0)
      Y[j, , ] <- rec$y
      U[j, , ] <- rec$u
      logZ[j] <- ws$logZ
      if (avg) Ybar[j, , ] <- matrix(acc / length(w_avg), S, n, byrow = TRUE)
    }
    Z[j, ] <- z
  }
  out <- list(Y = Y, U = U, Z = Z, logZ = logZ, fast = fast, N = N, M = M)
  if (avg) out$Ybar <- Ybar
  out
}

# ------------------------------------------------------------------------------
# SF_PGAS_GIRF — expected-response GIRF paths only; cells, scoring and the
# oracle never call it. Same invariant target law as SF_PGAS; for finite M the
# output laws differ through mixing. With
# h* = LAST_PATH_DEPENDENT_HORIZON(pre), the SMC route sweeps horizons 1..h*
# only (all later log potentials are path-independent constants, zero where no
# row restricts the horizon; they cancel from the normalised weights and no logZ
# is returned) and draws the free innovations of horizons > h* fresh N(0, I).
# Besides the simulated path Y it returns R: for h >= max(h*, 1) the exact
# conditional mean E[y_h | retained history through h-1, z] (with cross-horizon
# rows this includes the retained partial sums, not only the lag window x_{h-1};
# STEP with V = 0: v_h enters no path-dependent potential at k >= h), for h < h*
# the simulated y_h. On the fast path, or with h* = S, Y and the
# random stream equal SF_PGAS bit-for-bit.
SF_PGAS_GIRF <- function(theta, pre, s0, N = 256, M = 25, J = 100) {
  n <- pre$n; S <- pre$S
  hs <- LAST_PATH_DEPENDENT_HORIZON(pre); h_rb <- max(hs, 1L)
  fast <- DISPATCH(pre)
  late <- if (hs < S) unlist(lapply(pre$pat[(hs + 1L):S], function(p) p$vsel)) else integer(0)
  Y <- R <- array(NA_real_, dim = c(J, S, n))
  for (j in 1:J) {
    z <- DRAW_SCENARIO(pre$nu)
    if (fast) {
      v <- rnorm(pre$nv)
    } else {
      v <- SMC_PASS(theta, pre, z, N, s0, h_max = hs)$v
      if (M > 0) for (mm in 1:M) v <- CSMC_SWEEP(theta, pre, z, v, N, s0, h_max = hs)
      if (length(late)) v[late] <- rnorm(length(late))
    }
    state <- STATE_INIT(s0, 1L, n, S)
    for (h in 1:S) {
      pat <- pre$pat[[h]]
      Fx <- theta$F_batch(state$Smat)
      m <- MH_BATCH(pat, Fx, state)
      V <- matrix(v[pat$vsel], 1)
      st <- STEP(theta, pat, state, h, z, V, Fx, m)
      Y[j, h, ] <- st$Ynew
      R[j, h, ] <- if (h >= h_rb) STEP(theta, pat, state, h, z, 0 * V, Fx, m)$Ynew else st$Ynew
      state <- st$state
    }
  }
  list(Y = Y, R = R, hstar = hs, fast = fast, N = N, M = M)
}

# ------------------------------------------------------------------------------
# SF_PGAS_OUTER — Option 2 (no feedback): attach Algorithm
# 1 to each retained draw theta_j — the unique coherent joint whose
# theta-marginal is the untouched posterior and whose y|theta conditional is
# the per-theta tilt. Embarrassingly parallel across draws and output draws;
# run sequentially here.
#   thetas : list of ThetaDraw objects (list(F_batch, H, Hinv))
#   spec   : RestrictionSpec (PRECOMPUTE runs per theta — G_h depends on Hinv)
# Returns stacked outputs with a draw index (and Ybar, see SF_PGAS, unless
# average = "none").
SF_PGAS_OUTER <- function(thetas, spec, s0, N = 256, M = 25, J_per_theta = 10,
                          use_dispatch = TRUE, average = c("none", "last", "pool")) {
  average <- match.arg(average)
  outs <- vector("list", length(thetas))
  for (jj in seq_along(thetas)) {
    pre <- PRECOMPUTE(thetas[[jj]], spec)
    o <- SF_PGAS(thetas[[jj]], pre, s0, N = N, M = M, J = J_per_theta,
                 use_dispatch = use_dispatch, average = average)
    o$theta_id <- rep(jj, J_per_theta)
    outs[[jj]] <- o
  }
  res <- list(Y = do.call(abind_1, lapply(outs, `[[`, "Y")),
              U = do.call(abind_1, lapply(outs, `[[`, "U")),
              Z = do.call(rbind, lapply(outs, `[[`, "Z")),
              logZ = do.call(c, lapply(outs, `[[`, "logZ")),
              theta_id = do.call(c, lapply(outs, `[[`, "theta_id")))
  if (average != "none") res$Ybar <- do.call(abind_1, lapply(outs, `[[`, "Ybar"))
  res
}

# bind 3-d arrays along the first dimension (base-R helper; no abind dep)
abind_1 <- function(...) {
  xs <- list(...)
  d <- dim(xs[[1]])
  out <- array(NA_real_, dim = c(sum(vapply(xs, function(x) dim(x)[1], numeric(1))),
                                 d[2], d[3]))
  at <- 0
  for (x in xs) {
    out[at + seq_len(dim(x)[1]), , ] <- x
    at <- at + dim(x)[1]
  }
  out
}
