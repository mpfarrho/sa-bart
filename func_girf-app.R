# ------------------------------------------------------------------------------
# func_girf-app.R — application GIRFs on the NSST machinery. Sourced after
# the NSST modules (needs girf_bands and
# girf_input_error from func_nsst-girf.R and the ThetaDraw seam F_batch/Hinv).
#
# Structural GIRF (paper App. "Variants of GIRFs", eq. SGIRF) and restricted
# GIRF ("no spillovers"), time-averaged over histories, for one parameter
# draw. Both are pure shock-restriction scenarios: scenario and baseline differ
# at h = 1 only through the j-th structural shock (d0 + d vs d0 = 0), every
# other shock keeps its own law N(0, 1) and is drawn ONCE per pair (common
# random numbers). This is the exact special case of Algorithm 1 (the fast path:
# no particles, no weights) written as the recursive substitution of the
# appendix: each pair is a single forward simulation of both paths.
#
# Per pair, the contrast y^s_h - y^b_h = F(x^s_h) - F(x^b_h) + Hinv (u^s_h - u^b_h)
# contains no current-period randomness: the shared shocks cancel, and the
# shocks that differ are determined (d e_j at h = 1; for the restricted GIRF
# the driving foreign shocks solve the pins). It therefore equals the
# Rao-Blackwellised per-pair value of SF_PGAS_GIRF (conditional mean given the
# two histories), and the per-draw expected response is its mean over pairs.
#
# Restricted GIRF (paper: foreign variables do not respond; all domestic
# shocks keep their unconditional law; the foreign shocks drive): for each
# pair the baseline path y^b is drawn first; the scenario holds every domestic
# shock at the baseline's realised value (EBP: d instead of 0 at h = 1) and at
# every horizon chooses the foreign shocks u^s_F so that the foreign
# observables match y^b exactly:
#   (Hinv[F, F]) u^s_F = y^b_{h,F} - F(x^s_h)_F - Hinv[F, D] u^s_D.
# Hinv[F, F] is a principal submatrix of a lower-triangular matrix with a
# positive diagonal, hence invertible. The pinned coordinates are exact
# (contrast set to 0 and flagged in `exact`). tests/test_girf_app.R checks
# this construction against the NSST core (fully hard spec, nv = 0) and
# against closed forms in the linear model.
#
# Time average (paper: Delta-bar = sum_tau Delta_tau / T): histories enter
# with equal weight; the per-draw time average of the per-history means has
# MCSE^2 = sum_tau MCSE_tau^2 / T^2 (independent pairs across histories).
# Bands across parameter draws and the inflation diagnostic come from
# girf_bands (func_nsst-girf.R), unchanged.
# ------------------------------------------------------------------------------

# girf_recursive — one parameter draw, all histories x J pairs in one batch.
#   theta     : ThetaDraw (F_batch, Hinv)
#   S0        : T_b x (n*p) matrix of initial lag windows (rows = histories,
#               F_batch convention: most recent period first)
#   d         : shock size (structural units); d0 = 0
#   shock_pos : position of the shocked structural shock (= variable, recursive)
#   J, S      : pairs per history, horizons
#   restr_pos : NULL (structural GIRF) or positions of the pinned (foreign)
#               variables; their shocks are the driving shocks
# Returns per history: g (T_b x S x n) mean contrast, cmcse (T_b x S x n)
# MCSE of that mean from the J pairs, exact (S x n), plus the mean scenario
# and baseline paths (T_b x S x n) for reference. Uses the current RNG stream.
# keep_paths = TRUE adds the per-pair paths and shocks (K x S x n, rows ordered
# history-major) for tests.
girf_recursive <- function(theta, S0, d, shock_pos, J, S, restr_pos = NULL,
                           keep_paths = FALSE) {
  Hinv <- theta$Hinv; n <- nrow(Hinv)
  S0 <- as.matrix(S0); Tb <- nrow(S0); np <- ncol(S0)
  if (!is.numeric(S0) || Tb < 1L || np %% n != 0L || any(!is.finite(S0)) ||
      !is.numeric(d) || length(d) != 1L || !is.finite(d) ||
      !(shock_pos %in% seq_len(n)) || !is.numeric(J) || J < 2L || !is.numeric(S) || S < 1L ||
      !(is.null(restr_pos) || (all(restr_pos %in% seq_len(n)) && !anyDuplicated(restr_pos) &&
                                 !(shock_pos %in% restr_pos))))
    girf_input_error("girf_recursive: invalid inputs")
  J <- as.integer(J); S <- as.integer(S); K <- Tb * J
  tH <- t(Hinv)
  restr <- !is.null(restr_pos)
  if (restr) {
    Fp <- sort(restr_pos); Dp <- setdiff(seq_len(n), Fp)
    HFF <- Hinv[Fp, Fp, drop = FALSE]; HFD <- Hinv[Fp, Dp, drop = FALSE]
    if (rcond(HFF) < 1e-12) girf_input_error("girf_recursive: Hinv[F, F] is singular")
    HFF_inv_t <- t(solve(HFF))
  }
  idx <- rep(seq_len(Tb), each = J)                     # path -> history
  Xs <- Xb <- S0[idx, , drop = FALSE]
  D <- Ys <- Yb <- array(NA_real_, c(K, S, n))
  if (keep_paths) UsA <- UbA <- array(NA_real_, c(K, S, n))
  for (h in seq_len(S)) {
    U <- matrix(rnorm(K * n), K, n)                      # shared shocks, own law
    Ub <- U; Us <- U
    if (h == 1L) { Ub[, shock_pos] <- 0; Us[, shock_pos] <- d }
    Fs <- theta$F_batch(Xs); Fb <- theta$F_batch(Xb)
    yb <- Fb + Ub %*% tH
    if (restr) {
      # foreign shocks deliver the pins y^s_F = y^b_F given the domestic shocks
      Us[, Fp] <- (yb[, Fp, drop = FALSE] - Fs[, Fp, drop = FALSE] -
                     Us[, Dp, drop = FALSE] %*% t(HFD)) %*% HFF_inv_t
    }
    ys <- Fs + Us %*% tH
    if (restr) ys[, Fp] <- yb[, Fp]                      # pinned: exact
    Ys[, h, ] <- ys; Yb[, h, ] <- yb; D[, h, ] <- ys - yb
    if (keep_paths) { UsA[, h, ] <- Us; UbA[, h, ] <- Ub }
    Xs <- if (np > n) cbind(ys, Xs[, seq_len(np - n), drop = FALSE]) else ys
    Xb <- if (np > n) cbind(yb, Xb[, seq_len(np - n), drop = FALSE]) else yb
  }
  if (any(!is.finite(D))) girf_input_error("girf_recursive: nonfinite paths")
  by_hist <- function(A, f) {                            # (K x S x n) -> (T_b x S x n)
    out <- array(NA_real_, c(Tb, S, n))
    for (t in seq_len(Tb)) out[t, , ] <- apply(A[idx == t, , , drop = FALSE], c(2, 3), f)
    out
  }
  exact <- matrix(FALSE, S, n); if (restr) exact[, Fp] <- TRUE
  list(g = by_hist(D, mean), cmcse = by_hist(D, function(x) sd(x) / sqrt(length(x))),
       exact = exact, mean_scenario = by_hist(Ys, mean), mean_baseline = by_hist(Yb, mean),
       J = J, d = d, shock_pos = shock_pos, restr_pos = if (restr) Fp else integer(0),
       paths = if (keep_paths) list(Ys = Ys, Yb = Yb, Us = UsA, Ub = UbA, hist = idx) else NULL)
}

# girf_time_average — per-draw time averages over histories and bands across
# draws.
#   g_hist, cmcse_hist : B x T x S x n (per draw, per history), as stacked by
#                        the driver (histories of several batches may be
#                        concatenated along dimension 2 before calling)
# Returns the girf_summarize-style fields: girf_mean (B x S x n, the per-draw
# time averages), contrast_mcse, point_estimate, posterior_quantiles (type 7
# across draws, uncorrected: the reported band), and the girf_bands
# diagnostics (noise_var, parameter_var, corrected band, inflation,
# max_inflation).
girf_time_average <- function(g_hist, cmcse_hist, parameter_ids, probs = c(.05, .5, .95),
                              exact = NULL) {
  dims <- dim(g_hist)
  if (!is.numeric(g_hist) || length(dims) != 4L || !identical(dims, dim(cmcse_hist)) ||
      any(!is.finite(g_hist)) || any(!is.finite(cmcse_hist)) ||
      !is.character(parameter_ids) || length(parameter_ids) != dims[1L] ||
      anyDuplicated(parameter_ids) || any(!nzchar(parameter_ids)) ||
      !is.numeric(probs) || any(!is.finite(probs)) || any(probs < 0 | probs > 1))
    girf_input_error("girf_time_average: finite B x T x S x n arrays, unique ids and valid probs required")
  B <- dims[1L]; Th <- dims[2L]; shape <- dims[c(1L, 3L, 4L)]
  g <- array(apply(g_hist, c(1L, 3L, 4L), mean), shape)
  cm <- array(sqrt(apply(cmcse_hist^2, c(1L, 3L, 4L), sum)) / Th, shape)
  if (is.null(exact)) exact <- matrix(FALSE, dims[3L], dims[4L])
  bands <- array(apply(g, c(2L, 3L), quantile, probs = probs, type = 7),
                 c(length(probs), dims[3L], dims[4L]))
  cb <- girf_bands(g, cm, probs)
  c(list(girf_mean = g, contrast_mcse = cm, parameter_ids = parameter_ids,
         n_histories = Th,
         point_estimate = array(apply(g, c(2L, 3L), mean), dims[3:4]),
         posterior_quantiles = bands, probs = probs,
         band_label = "Reported band: posterior quantiles of per-parameter time-averaged expected responses (uncorrected; inner-noise effect summarised by `inflation`)",
         exact = exact,
         estimator = "recursive substitution with common random numbers (exact special case of Algorithm 1 for shock restrictions); per-pair contrast equals the Rao-Blackwellised value; equal-weight time average over histories",
         sampling = "paired (common random numbers) scenario and baseline complete paths"),
    cb)
}

# ------------------------------------------------------------------------------
# Scenario contrasts for conditional forecasts (est_cf.R, DFA rows)
#
# girf_linear_mean — exact tilted (or unconditional) predictive mean of the
# path for one linear-Gaussian parameter draw. With u = (u_1, ..., u_S) ~ N(0, I)
# the path is y = b + M u (b and M by forward recursion through F_batch, which
# must be affine); the restrictions stack to z = K u + k0 (observable rows
# R_h y_h, shock rows R_h u_h). The tilt sets the law of z to N(r, Omega) and
# keeps u | z, so E u = K'(KK')^-1 (r - k0) and E y = b + M E u. Omega does not
# enter the mean. This is the reference closed form of
# tests/test_port_acceptance.R (checked there against SF_PGAS at the
# application's dimensions). Returns an S x n matrix in the model's variable
# order and standardized units.
girf_linear_mean <- function(theta, spec, s0) linear_tilt(theta, spec, s0)$mean

# linear_tilt — the closed-form mean above and, for soft restrictions
# (Omega positive definite), the exact plausibility KL(nu || p_z) with
# p_z = N(k0, KK'), the model's own law of z for this draw:
#   KL = (tr((KK')^-1 Omega) + (r - k0)'(KK')^-1 (r - k0) - q
#         + log|KK'| - log|Omega|) / 2.
# KL is NA without restrictions or with a hard row. cov = TRUE adds the
# covariance of the stacked path (h-major) under the tilt,
#   M (I - K'(KK')^-1 K + K'(KK')^-1 Omega (KK')^-1 K) M',
# which is M M' without restrictions.
linear_tilt <- function(theta, spec, s0, cov = FALSE) {
  n <- ncol(theta$Hinv); S <- spec$S; np <- length(s0)
  if (length(spec$cross)) girf_input_error("linear_tilt: cross-horizon rows are not supported")
  blk <- function(h) ((h - 1) * n + 1):(h * n)
  ypath <- function(U) {                               # S x n shocks -> stacked y (h-major)
    st <- s0; y <- numeric(n * S)
    for (h in 1:S) {
      yh <- as.numeric(theta$F_batch(matrix(st, 1))) + as.numeric(theta$Hinv %*% U[h, ])
      y[blk(h)] <- yh
      st <- c(yh, st)[seq_len(np)]
    }
    y
  }
  b <- ypath(matrix(0, S, n))
  M <- vapply(seq_len(n * S), function(j) {
    e <- numeric(n * S); e[j] <- 1
    ypath(matrix(e, S, n, byrow = TRUE)) - b
  }, numeric(n * S))
  K <- matrix(0, 0, n * S); k0 <- r <- numeric(0); om <- list()
  for (h in 1:S) {
    ph <- spec$perh[[h]]
    if (!is.null(ph$Ry)) { K <- rbind(K, ph$Ry %*% M[blk(h), , drop = FALSE])
      k0 <- c(k0, ph$Ry %*% b[blk(h)]); r <- c(r, ph$ry); om <- c(om, list(as.matrix(ph$Oy))) }
    if (!is.null(ph$Ru)) { Ku <- matrix(0, nrow(ph$Ru), n * S); Ku[, blk(h)] <- ph$Ru
      K <- rbind(K, Ku); k0 <- c(k0, rep(0, nrow(ph$Ru))); r <- c(r, ph$ru); om <- c(om, list(as.matrix(ph$Ou))) }
  }
  if (!nrow(K)) return(c(list(mean = matrix(b, S, n, byrow = TRUE), KL = NA_real_, q = 0L),
                         if (cov) list(cov = M %*% t(M))))
  KK <- K %*% t(K)
  y <- b + as.numeric(M %*% (t(K) %*% solve(KK, r - k0)))
  q <- length(r); Om <- matrix(0, q, q); pos <- 0L
  for (O in om) { k <- nrow(O); Om[pos + seq_len(k), pos + seq_len(k)] <- O; pos <- pos + k }
  KL <- if (all(diag(Om) > 0))
    0.5 * (sum(diag(solve(KK, Om))) + sum((r - k0) * solve(KK, r - k0)) - q +
           as.numeric(determinant(KK)$modulus) - as.numeric(determinant(Om)$modulus)) else NA_real_
  V <- NULL
  if (cov) {
    P <- t(K) %*% solve(KK, K)                         # projection on the row space of K
    A <- t(K) %*% solve(KK)
    V <- M %*% (diag(n * S) - P + A %*% Om %*% t(A)) %*% t(M)
  }
  c(list(mean = matrix(y, S, n, byrow = TRUE), KL = KL, q = q), if (cov) list(cov = V))
}

# girf_unequal — expected responses and bands from independent scenario and
# baseline samples of different sizes per draw. ms, vs (mb, vb): B x S x n
# per-draw means and variances over Js (Jb) paths. The contrast noise is
# vs/Js + vb/Jb; girf_assemble reads it as vd/Js, so vd carries
# vs + vb Js/Jb. With Jb = Js this is girf_summarize(paired = FALSE) up to
# vd, which there is the sample variance of the unpaired differences (the same
# quantity in expectation).
girf_unequal <- function(ms, vs, Js, mb, vb, Jb, parameter_ids, probs, exact) {
  if (!identical(dim(ms), dim(mb)) || !identical(dim(vs), dim(ms)) || !identical(dim(vb), dim(ms)) ||
      any(!is.finite(c(ms, vs, mb, vb))) || any(c(vs, vb) < 0) || Js < 2 || Jb < 2)
    girf_input_error("girf_unequal: finite B x S x n moments and J >= 2 required")
  mom <- list(ms = ms, mb = mb, vs = vs, vb = vb, vd = vs + vb * Js / Jb)
  g <- girf_assemble(mom, Js, parameter_ids, probs, paired = FALSE, exact = exact)
  g$inner_mcse <- g$contrast_mcse
  g$J <- c(scenario = Js, baseline = Jb)
  g
}
