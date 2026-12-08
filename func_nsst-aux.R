# ------------------------------------------------------------------------------
# func_nsst-aux.R — everything the main NSST algorithms do not need:
# comparators, extra diagnostics, test helpers, the simulation DGP evaluators
# and the linear precision sampler used by the acceptance tests. The functions
# are identical to those of the simulation modules
# func_nsst-{core,fx,diag,girf,comp}.R and func_cf-draw.R in simulation/
# (tests/verify_split.R). Source after the main modules (uses core primitives).
# ------------------------------------------------------------------------------

# ==============================================================================
# Comparators (from func_nsst-comp.R)
# ==============================================================================

# ------------------------------------------------------------------------------
# func_nsst-comp.R — labeled COMPARATORS, not the tilt. These implement objects the tilt is compared
# against; neither is ever the NSST implementation.
#
# STRUCTURAL TRIPWIRE: this file contains the ONLY code
# site in the codebase that evaluates the Bayes potential phi(r_h; ., Omega_h)
# at the DATA (inside BAYES_PGAS_COMPARATOR). The tilt samplers in
# func_nsst-core.R evaluate phi(z_h; m_h, G_h G_h') at the SCENARIO DRAW only.
#
# Comparators live outside func_nsst-core.R so the tilt core stays tilt-only
# and the tripwire grep is unambiguous.
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# BAYES_PGAS_COMPARATOR — soft Bayesian conditioning p_B(y) \propto
# p(y) phi(r; S(y), Omega), sampled with the same
# machinery as the tilt but with the Bayes potentials evaluated at the data:
# mutation u_h ~ N(0, I_n) (no zeta-pinning!), potential AFTER mutation
#   phi(r_h; G_h u_h + m_h, Omega_h).
# Under Bayes the z-marginal is \propto p_z(z) phi(r; z, Omega) — SHRUNK
# toward the model; the tilt's stays N(r, Omega) exactly.
# Requires soft, per-horizon block-diagonal Omega.
BAYES_PGAS_COMPARATOR <- function(theta, pre, s0, N = 256, M = 25, J = 100) {
  n <- pre$n; S <- pre$S
  ## per-horizon Bayes ingredients: r_h and chol(Omega_h) in canonical order
  r_h <- omch_h <- vector("list", S)
  for (h in 1:S) {
    sel <- pre$pat[[h]]$sel
    if (length(sel) == 0) next
    Om_h <- pre$nu$Omega[sel, sel, drop = FALSE]
    off <- pre$nu$Omega[sel, -sel, drop = FALSE]
    if (length(off) > 0 && any(off != 0))
      stop("Bayes comparator requires per-horizon (block-diagonal) Omega")
    if (any(diag(Om_h) == 0))
      stop("Bayes comparator requires soft restrictions (Omega > 0)")
    r_h[[h]] <- pre$nu$r[sel]
    omch_h[[h]] <- chol(Om_h)
  }
  ## Bayes log potential: phi(r_h; z_h, Omega_h) EVALUATED AT THE DATA r_h
  ## (the tripwire site — grep: BAYES_POTENTIAL_AT_DATA)
  bayes_logpot <- function(h, Zmat) {                  # BAYES_POTENTIAL_AT_DATA
    q_h <- length(r_h[[h]])
    resid <- matrix(r_h[[h]], nrow(Zmat), q_h, byrow = TRUE) - Zmat
    w <- backsolve(omch_h[[h]], t(resid), transpose = TRUE)
    -0.5 * colSums(w^2) - sum(log(diag(omch_h[[h]]))) - 0.5 * q_h * log(2 * pi)
  }
  ## z realized along a path: z_h = G_h u_h + m_h
  z_of <- function(pat, Umat, m) {
    if (pat$q == 0) return(matrix(0, nrow(Umat), 0))
    Umat %*% t(pat$G) + m
  }
  ## one forward pass; if v_ref (nS-dim stacked u) is given, run conditionally
  pass <- function(v_ref = NULL) {
    state <- STATE_INIT(s0, N, n, S)
    Uhist <- matrix(0, N, n * S)
    logW <- rep(0, N)
    for (h in 1:S) {
      pat <- pre$pat[[h]]
      Fx <- theta$F_batch(state$Smat)
      m <- MH_BATCH(pat, Fx, state)
      Umat <- matrix(rnorm(N * n), N, n)               # bootstrap mutation
      if (!is.null(v_ref)) Umat[N, ] <- v_ref[((h - 1) * n + 1):(h * n)]
      Uhist[, ((h - 1) * n + 1):(h * n)] <- Umat
      if (pat$q > 0) logW <- logW + bayes_logpot(h, z_of(pat, Umat, m))
      ## step with the drawn shock directly (no pinning): y = F + Hinv u
      Ynew <- Fx + Umat %*% t(theta$Hinv)
      np <- ncol(state$Smat)
      state$Smat <- if (np > n) cbind(Ynew, state$Smat[, 1:(np - n), drop = FALSE]) else Ynew
      state$Ypath[, ((h - 1) * n + 1):(h * n)] <- Ynew
      if (h < S) {                                     # resample (multinomial)
        p <- exp(logW - logsumexp(logW))
        idx <- if (is.null(v_ref)) sample.int(N, N, replace = TRUE, prob = p)
               else c(sample.int(N, N - 1, replace = TRUE, prob = p), N)
        state$Smat <- state$Smat[idx, , drop = FALSE]
        state$Ypath <- state$Ypath[idx, , drop = FALSE]
        Uhist <- Uhist[idx, , drop = FALSE]
        logW <- rep(0, N)
      }
    }
    jstar <- sample.int(N, 1, prob = exp(logW - logsumexp(logW)))
    list(u = Uhist[jstar, ], y = matrix(state$Ypath[jstar, ], S, n, byrow = TRUE))
  }
  Y <- U <- array(NA_real_, dim = c(J, S, n))
  for (j in 1:J) {
    ref <- pass()                                      # warm start
    if (M > 0) for (mm in 1:M) ref <- pass(v_ref = ref$u)
    Y[j, , ] <- ref$y
    U[j, , ] <- matrix(ref$u, S, n, byrow = TRUE)
  }
  list(Y = Y, U = U)
}

# ------------------------------------------------------------------------------
# MYOPIC_CF_COMPARATOR — the myopic horizon-wise scheme:
# simulate forward, impose each horizon's
# restriction as it arrives — a FRESH z_h ~ N(r_h, Omega_h) per horizon,
# zeta-pinned, free coordinates N(0, I). The restricted coordinates follow nu with block-diagonal
# Omega, but v is independent of z, so future restrictions
# never inform earlier states (the tilt
# coincides with this exactly iff the fast-path condition of DISPATCH holds).
# It is a comparator, never the implementation.
MYOPIC_CF_COMPARATOR <- function(theta, pre, s0, J = 100) {
  n <- pre$n; S <- pre$S
  ## per-horizon scenario-law factors (block-diagonal reading of nu)
  omh_h <- vector("list", S)
  for (h in 1:S) {
    sel <- pre$pat[[h]]$sel
    if (length(sel) > 0)
      omh_h[[h]] <- pre$nu$Omega_half[sel, , drop = FALSE]
  }
  Y <- U <- array(NA_real_, dim = c(J, S, n))
  Z <- matrix(NA_real_, J, pre$q)
  for (j in 1:J) {
    state <- STATE_INIT(s0, 1L, n, S)
    z <- numeric(pre$q)
    for (h in 1:S) {
      pat <- pre$pat[[h]]
      if (pat$q > 0)                                   # fresh z_h AT horizon h
        z[pat$sel] <- pre$nu$r[pat$sel] + as.numeric(omh_h[[h]] %*% rnorm(ncol(omh_h[[h]])))
      Fx <- theta$F_batch(state$Smat)
      m <- MH_BATCH(pat, Fx, state)
      V <- matrix(rnorm(n - pat$q), 1)
      st <- STEP(theta, pat, state, h, z, V, Fx, m)
      state <- st$state
      Y[j, h, ] <- st$Ynew
      U[j, h, ] <- st$U
    }
    Z[j, ] <- z
  }
  list(Y = Y, U = U, Z = Z)
}

# ==============================================================================
# Diagnostics not needed for the reported results (from func_nsst-diag.R)
# ==============================================================================

# ------------------------------------------------------------------------------
# DIAG_PROFILE — inner-mixing diagnostics:
# within-sweep ESS profiles by horizon (from the warm start), reference-path
# update rates by horizon across the M CSMC sweeps, and Var(log Zhat) across
# scenario draws (calibrates N and feeds the KL bias correction).
DIAG_PROFILE <- function(theta, pre, s0, N = 256, M = 25, J = 50) {
  S <- pre$S
  ess_mat <- matrix(NA_real_, J, S)
  upd_mat <- matrix(0, J, S)
  logZs <- numeric(J)
  for (j in 1:J) {
    z <- DRAW_SCENARIO(pre$nu)
    ws <- SMC_PASS(theta, pre, z, N, s0, return_ess = TRUE)
    logZs[j] <- ws$logZ
    ess_mat[j, ] <- ws$ess
    v <- ws$v
    for (mm in seq_len(M)) {
      v_new <- CSMC_SWEEP(theta, pre, z, v, N, s0)
      for (h in 1:S) {
        vs <- pre$pat[[h]]$vsel
        if (length(vs) > 0 && any(v_new[vs] != v[vs]))
          upd_mat[j, h] <- upd_mat[j, h] + 1
      }
      v <- v_new
    }
  }
  list(ess_by_horizon = colMeans(ess_mat), ess_mat = ess_mat,
       update_rate_by_horizon = colMeans(upd_mat) / max(M, 1),
       var_logZ = var(logZs), logZ = logZs, N = N, M = M)
}

# ------------------------------------------------------------------------------
# ELICIT_NU — coherent elicitation modes for the scenario law nu. Once p_z is non-Gaussian,
# "my mean, the model's uncertainty" has several INEQUIVALENT formalizations
# that collapse onto the same object only in the linear-Gaussian case.
# This function implements exactly the coherent
# menu — nothing else:
#
#   mode = "one_step"            nu = N(r, bdiag_h(c * G_h G_h')): closed form
#     from the PRECOMPUTE SVDs, no pre-pass. Asserts
#     restricted coordinates independent across horizons with innovation-scale
#     dispersion; NOT the unconditional Var(z) except for restrictions
#     confined to h = 1. c = 0 gives the fully hard mean path (native).
#   mode = "uncond_gauss"        nu = N(r, c * Cov_hat(z)) from an
#     unconditional pre-pass (the APRR Omega_f = DD' analogue,
#     c = 1: relocate the mean, keep model dispersion). Gaussianizes the SHAPE
#     of the z-marginal even at r = E_P z.
#   mode = "shifted_pushforward" nu = the model's own z-law, translated to
#     mean r: z = Z0[i] + (r - mean(Z0)) over a STORED pre-pass sample.
#     Preserves every centered feature of the
#     model's z-marginal; nu is the FIXED empirical pushforward, so the
#     pre-pass contributes elicitation error O(J0^{-1/2}), not sampling error.
#     No closed-form density: KL_PLAUSIBILITY refuses it.
#   mode = "shock_space"         returns a NEW pure-shock RestrictionSpec
#     zeta_h = G_h u_{T+h} ~ N(g_h, Omega_zeta_h): the
#     researcher sizes the deviations, the model does the propagating —
#     cross-horizon dependence, shape and nonlinear transmission retained
#     exactly. Routes to the fast path (DISPATCH = TRUE, asserted).
#     g = 0 ("add these innovations"; calibrate = FALSE) or calibrated toward
#     E[z] = r by an unconditional pre-pass plus cal_iter fast-path
#     iterations (default 2 —
#     for a LINEAR model the feedback of g on E[z] is affine with strictly
#     lower-triangular I - B, so the k-th iterate is exact for restrictions
#     on k horizons by nilpotency; nonlinear models remain approximate BY
#     DESIGN: the mode targets innovations, not observable means).
#     The original spec's Oy/Ou are ignored: the
#     zeta law is (g, Omega_zeta).
#
# The spec supplies the restriction ROWS and the target r; its Omega entries
# are replaced by the mode (that is the point of elicitation). Omega_zeta
# (shock_space only): NULL -> c * G_h G_h' per horizon (model innovation-sized
# slack; with g = 0 and c = 1 this reproduces the model's own zeta-law — a
# null tilt); a scalar s -> s * I_{q_h}; or a length-S list of q_h x q_h
# matrices (NULL at unrestricted horizons). Hard zeta (0) is native.
#
# Coherence (grep: NU_FIXED_EX_ANTE): every mode
# consumes one FIXED theta and returns a nu (or spec) fixed ex ante relative
# to everything drawn after it within one output draw.
# Under Option 2, call per retained theta — nu_theta is automatically coherent
# and the posterior mixture of per-theta laws is the right object.
# No mode reads the free coordinates v; no mode re-forms Omega from a
# concurrently updated theta; horizon-wise conditional replacement is NOT a
# mode — it is the labeled myopic comparator (MYOPIC_CF_COMPARATOR).
#
# Returns list(mode, ...) with, per mode:
#   one_step / uncond_gauss / shifted_pushforward:
#     $pre — PRECOMPUTE(theta, spec) with $nu replaced, ready for SF_PGAS;
#     $nu  — the new scenario law (r from the spec, unchanged; pushforward:
#            $sampler closure + stored support $Z, Omega = NULL)
#   shock_space:
#     $spec — the new pure-shock RestrictionSpec; $pre — its PRECOMPUTE
#     (fast path); $g — zeta means, canonical stacked order; $target — r;
#     $achieved — post-calibration E_hat[z] (NA if calibrate = FALSE)
ELICIT_NU <- function(theta, spec, mode, s0 = NULL, c = 1, J0 = 5000,
                      Omega_zeta = NULL, calibrate = TRUE, J_cal = 2000,
                      cal_iter = 2L) {
  mode <- match.arg(mode, c("one_step", "uncond_gauss", "shifted_pushforward",
                            "shock_space"))
  pre <- PRECOMPUTE(theta, spec)
  if (pre$q == 0) stop("ELICIT_NU: spec has no restrictions")
  needs_prepass <- mode %in% c("uncond_gauss", "shifted_pushforward") ||
    (mode == "shock_space" && calibrate)
  if (needs_prepass && is.null(s0))
    stop("ELICIT_NU: s0 is required for the unconditional pre-pass of mode '",
         mode, "'")
  r <- pre$nu$r                # target mean, canonical order; NU_FIXED_EX_ANTE

  ## ---- one_step: Omega = bdiag_h(c * G_h G_h') -------------
  if (mode == "one_step") {
    Omega <- matrix(0, pre$q, pre$q)
    factor <- matrix(0, pre$q, pre$q)
    if (!is.numeric(c) || length(c)!=1L || !is.finite(c) || c < 0)
      stop("ELICIT_NU: c must be a finite nonnegative scalar")
    for (h in seq_len(pre$S)) {
      pat <- pre$pat[[h]]
      if (pat$q > 0) {
        Omega[pat$sel, pat$sel] <- c * tcrossprod(pat$G)
        factor[pat$sel, pat$sel] <- sweep(pat$U, 2, sqrt(c)*pat$d, "*")
      }
    }
    pre$nu <- c(list(r = r), covariance_law(Omega, label="ELICIT_NU one_step covariance",
                                          factor=factor, rank=if(c>0)pre$q else 0L))
    return(list(mode = mode, pre = pre, nu = pre$nu, c = c))
  }

  ## ---- uncond_gauss: Omega = c * Cov_hat(z) ----------------
  if (mode == "uncond_gauss") {
    Z0 <- sim_z_uncond(theta, pre, s0, J0)
    Omega <- c * cov(Z0)
    pre$nu <- c(list(r = r), covariance_law(Omega, label="ELICIT_NU uncond_gauss covariance"))
    return(list(mode = mode, pre = pre, nu = pre$nu, c = c, J0 = J0))
  }

  ## ---- shifted_pushforward: nu = empirical z-law + (r - mu_hat) ------------
  if (mode == "shifted_pushforward") {
    Z0 <- sim_z_uncond(theta, pre, s0, J0)
    Zs <- sweep(Z0, 2, r - colMeans(Z0), "+")          # mean(Zs) = r EXACTLY
    force(Zs)
    pre$nu <- list(r = r, Omega = NULL, Omega_half = NULL,
                   sampler = function() Zs[sample.int(nrow(Zs), 1L), ],
                   Z = Zs, kind = "shifted_pushforward", J0 = J0)
    return(list(mode = mode, pre = pre, nu = pre$nu, J0 = J0))
  }

  ## ---- shock_space: zeta_h = G_h u_{T+h} ~ N(g_h, Omega_zeta_h) ------
  ## per-horizon zeta covariance (see header for the Omega_zeta conventions)
  om_z <- vector("list", pre$S)
  for (h in seq_len(pre$S)) {
    pat <- pre$pat[[h]]
    if (pat$q == 0) next
    om_z[[h]] <- if (is.null(Omega_zeta)) c * tcrossprod(pat$G)
    else if (is.list(Omega_zeta)) {
      O <- Omega_zeta[[h]]
      if (is.null(O) || !all(dim(as.matrix(O)) == pat$q))
        stop("ELICIT_NU: Omega_zeta[[", h, "]] must be a ", pat$q, " x ",
             pat$q, " matrix")
      as.matrix(O)
    } else diag(as.numeric(Omega_zeta), pat$q)
    if (is.null(Omega_zeta) && c > 0 &&
        covariance_law(om_z[[h]])$numerical_rank != pat$q)
      covariance_error("representation", "ELICIT_NU shock_space",
                       "innovation covariance loses a positive SVD direction in the primitive covariance representation")
  }
  ## the new spec: shock rows G_h (u-units; obs rows already converted through
  ## Hinv inside PRECOMPUTE), zeta means from the stacked g in canonical order
  build_spec_z <- function(g_stack) {
    ph <- vector("list", pre$S)
    for (h in seq_len(pre$S)) {
      pat <- pre$pat[[h]]
      if (pat$q == 0) next
      ph[[h]] <- list(Ru = pat$G, ru = g_stack[pat$sel], Ou = om_z[[h]])
    }
    list(S = pre$S, perh = ph, cross = list())
  }
  ## assemble the ORIGINAL restricted coordinates z = S_theta(y) from
  ## fast-path output (obs rows via stacked loadings, shock rows via u) —
  ## same canonical assembly as sim_z_uncond, applied to SF_PGAS draws
  z_from_out <- function(out) {
    J <- dim(out$Y)[1]
    ystack <- matrix(NA_real_, J, pre$n * pre$S)
    for (h in seq_len(pre$S))
      ystack[, ((h - 1) * pre$n + 1):(h * pre$n)] <- out$Y[, h, ]
    Zm <- matrix(0, J, pre$q)
    if (length(pre$obs_canon) > 0) Zm[, pre$obs_canon] <- ystack %*% t(pre$Lt)
    for (h in seq_len(pre$S)) {
      pat <- pre$pat[[h]]
      if (pat$qu > 0)
        Zm[, pat$sel[pat$q_obs + 1:pat$qu]] <- out$U[, h, ] %*% t(pat$Ru)
    }
    Zm
  }
  g <- rep(0, pre$q)
  achieved <- rep(NA_real_, pre$q)
  if (calibrate) {
    ## g0 = r - E_hat[z | g = 0] from the pre-pass, then cal_iter fast-path
    ## iterations g <- g + (r - E_hat[z | g]):
    ## the residual after k iterations is (I - B)^{k+1}(r - a)
    ## for the affine linear-case feedback map E[z | g] = a + B g, which
    ## vanishes at k = #restricted horizons - 1 (I - B strictly lower
    ## triangular); nonlinear models: approximate, report $achieved
    g <- r - colMeans(sim_z_uncond(theta, pre, s0, J0))
    for (it in seq_len(cal_iter)) {
      out_cal <- SF_PGAS(theta, PRECOMPUTE(theta, build_spec_z(g)), s0, J = J_cal)
      stopifnot(out_cal$fast)
      g <- g + (r - colMeans(z_from_out(out_cal)))
    }
  }
  spec_z <- build_spec_z(g)
  pre_z <- PRECOMPUTE(theta, spec_z)
  if (!DISPATCH(pre_z))
    stop("ELICIT_NU: shock_space spec failed to dispatch to the fast path")
  if (calibrate) {
    out_chk <- SF_PGAS(theta, pre_z, s0, J = J_cal)    # report what g achieves
    achieved <- colMeans(z_from_out(out_chk))
  }
  list(mode = mode, spec = spec_z, pre = pre_z, g = g,
       target = r, achieved = achieved, c = c)
}

# ==============================================================================
# GIRF stop-moving check for choosing J (from func_nsst-girf.R)
# ==============================================================================

# Descriptive stop-moving evidence, not an automatic statistical acceptance
# rule. Supply >=2 independent complete runs at each of >=2 inner counts.
# The production count is chosen from endpoint movement and its MC
# spread on all declared chart cases; no tolerance is relaxed here.
girf_stop_moving <- function(runs) {
  if (!is.list(runs) || length(runs) < 4L) girf_input_error("at least four GIRF runs required")
  first <- runs[[1L]]
  for (x in runs) {
    if (!identical(x$parameter_ids, first$parameter_ids) ||
        !identical(x$scenario, first$scenario) || !identical(x$baseline, first$baseline) ||
        !identical(x$initial_state, first$initial_state) || !identical(x$probs, first$probs) ||
        !identical(x$settings$N, first$settings$N) || !identical(x$settings$M, first$settings$M) ||
        !identical(dim(x$posterior_quantiles), dim(first$posterior_quantiles)) ||
        any(!is.finite(x$posterior_quantiles))) girf_input_error("incomparable stop-moving runs")
  }
  counts <- vapply(runs, function(x) x$settings$J, numeric(1))
  seeds <- vapply(runs, function(x) x$seed, numeric(1))
  if (anyDuplicated(seeds) || length(unique(counts)) < 2L || any(table(counts)<2L))
    girf_input_error("distinct seeds and at least two replicates at each of two counts required")
  counts_unique <- sort(unique(counts)); rows <- list(); previous <- NULL
  dims <- dim(first$posterior_quantiles)
  grid <- expand.grid(prob = first$probs, horizon = seq_len(dims[2L]), variable = seq_len(dims[3L]))
  for (J in counts_unique) {
    values <- vapply(runs[counts == J], function(x) as.numeric(x$posterior_quantiles), numeric(prod(dims)))
    avg <- rowMeans(values); spread <- apply(values, 1L, sd)
    rows[[length(rows)+1L]] <- cbind(J = J, replicates = ncol(values), grid,
      endpoint_mean = avg, replicate_mc_sd = spread,
      change_from_previous_J = if (is.null(previous)) rep(NA_real_,length(avg)) else avg-previous)
    previous <- avg
  }
  do.call(rbind, rows)
}

# ==============================================================================
# Test helpers (from func_nsst-core.R)
# ==============================================================================

# Matrix-only compatibility seam for callers that need just a validated factor.
omega_factor <- function(Omega) covariance_law(Omega)$Omega_half

# ------------------------------------------------------------------------------
# S_THETA — the restriction functional S_theta(y) in canonical z order
# (needed for the tests and the (z, v) inverse).
# Observable-type rows read the stacked y through the (echelonized) loadings;
# shock rows read u_{T+h} = H (y_{T+h} - F(x_{T+h})) along the path.
S_THETA <- function(theta, pre, y, s0) {
  n <- pre$n; S <- pre$S
  z <- numeric(pre$q)
  ystack <- as.numeric(t(y))
  if (length(pre$obs_canon) > 0)
    z[pre$obs_canon] <- pre$Lt %*% ystack
  state <- STATE_INIT(s0, 1L, n, S)
  for (h in 1:S) {
    pat <- pre$pat[[h]]
    Fx <- theta$F_batch(state$Smat)
    u_h <- as.numeric(theta$H %*% (y[h, ] - as.numeric(Fx)))
    if (pat$qu > 0) z[pat$sel[pat$q_obs + 1:pat$qu]] <- pat$Ru %*% u_h
    np <- ncol(state$Smat)
    state$Smat <- if (np > n)
      cbind(matrix(y[h, ], 1), state$Smat[, 1:(np - n), drop = FALSE]) else matrix(y[h, ], 1)
  }
  z
}

# recover (z, v) from an outcome path — inverse of RECONSTRUCT:
# z = S_theta(y); v_h = Gker u_{T+h}.
RECOVER_ZV <- function(theta, pre, y, s0) {
  n <- pre$n; S <- pre$S
  z <- S_THETA(theta, pre, y, s0)
  v <- numeric(pre$nv)
  state <- STATE_INIT(s0, 1L, n, S)
  for (h in 1:S) {
    pat <- pre$pat[[h]]
    Fx <- theta$F_batch(state$Smat)
    u_h <- as.numeric(theta$H %*% (y[h, ] - as.numeric(Fx)))
    if (length(pat$vsel) > 0) v[pat$vsel] <- pat$Gker %*% u_h
    np <- ncol(state$Smat)
    state$Smat <- if (np > n)
      cbind(matrix(y[h, ], 1), state$Smat[, 1:(np - n), drop = FALSE]) else matrix(y[h, ], 1)
  }
  list(z = z, v = v)
}

# ==============================================================================
# Simulation DGP evaluators and GP stub (from func_nsst-fx.R)
# ==============================================================================

# ------------------------------------------------------------------------------
# toy evaluator 1: F(x) = tanh(A'x + cons), elementwise tanh
# (the fixed nonlinear toy model, e.g. n = 2, p = 1, F = tanh(Ax))
make_F_tanh <- function(A, cons = NULL) {
  A <- as.matrix(A)
  np <- nrow(A)
  n  <- ncol(A)
  if (is.null(cons)) cons <- rep(0, n)
  cons <- as.numeric(cons)
  stopifnot(length(cons) == n)
  force(A); force(cons)
  function(X) {
    .check_X(X, np)
    out <- X %*% A
    if (any(cons != 0)) out <- sweep(out, 2, cons, "+")
    tanh(out)
  }
}

# ------------------------------------------------------------------------------
# toy evaluator 2: threshold VAR mean —
#   F(x) = A1'x + cons1  if  x[sl] <= thresh
#   F(x) = A2'x + cons2  otherwise
# (regime switches on one element of the lag window; simulation DGP-N)
make_F_threshold <- function(A1, A2, cons1 = NULL, cons2 = NULL,
                             sl = 1L, thresh = 0) {
  A1 <- as.matrix(A1); A2 <- as.matrix(A2)
  stopifnot(identical(dim(A1), dim(A2)))
  np <- nrow(A1)
  n  <- ncol(A1)
  if (is.null(cons1)) cons1 <- rep(0, n)
  if (is.null(cons2)) cons2 <- rep(0, n)
  cons1 <- as.numeric(cons1); cons2 <- as.numeric(cons2)
  stopifnot(length(cons1) == n, length(cons2) == n,
            sl >= 1L, sl <= np)
  force(A1); force(A2); force(cons1); force(cons2); force(sl); force(thresh)
  function(X) {
    .check_X(X, np)
    out <- sweep(X %*% A1, 2, cons1, "+")
    hi  <- X[, sl] > thresh
    if (any(hi)) out[hi, ] <- sweep(X[hi, , drop = FALSE] %*% A2, 2, cons2, "+")
    out
  }
}

# ------------------------------------------------------------------------------
# make_F_gp — STUB ONLY (not implemented).
# A GP evaluator must supply a *pathwise* draw of F (Matheron's rule /
# feature-based pathwise conditioning, Wilson et al.,
# 2020): re-conditioning the GP per particle-horizon would violate
# coherence within one output draw and be slow. The constructor will take the
# GP posterior objects + one realized pathwise draw and return an F_batch
# closure with the same contract as above.
make_F_gp <- function(...) {
  stop("make_F_gp: not implemented")
}

# ==============================================================================
# Linear precision-sampler conditional forecasts (from func_cf-draw.R; old PGAS part not copied)
# ==============================================================================

# ----------------------------------------------------------------------------------------------------------
# precision sampler
# ----------------------------------------------------------------------------------------------------------
# initialization of re-used objects
init_cf_prec <- function(fhorz, n, p, r_mat = NULL){
  num_fc <- fhorz * n
  i_H <- matrix(1, fhorz, 1)
  Alag_sl <- matrix(seq(1, n * p), n)
  
  Hf_ls <- list()
  for (pp in 0:p) {
    if (pp == p) h10 <- 1 else h10 <- (-1)
    Htmp <- matrix(0, fhorz, fhorz + p)
    for (hh in 1:fhorz) {
      Htmp[hh, hh + pp] <- h10
    }
    Hf_ls[[paste0("Hp", p - pp)]] <- Matrix(Htmp, sparse = TRUE)
  }
  
  ret_ls <- list(
    "Alag_sl" = Alag_sl,
    "i_H" = i_H,
    "Hf_ls" = Hf_ls
  )
  
  # -------------------------------------------
  # restrictions
  Yf_res <- r_mat
  
  r0_raw <- c(t(Yf_res))
  R_id <- !is.na(Yf_res)
  r_id <- c(t(R_id))
  yr <- yr_draw <- r0_raw[r_id]
  
  num_r <- length(yr_draw)
  num_0 <- num_fc - num_r
  
  # selection matrices
  Sr_ls <- S0_ls <- Srt_ls <- S0t_ls <- list()
  yr_ls <- list()
  Omega_ls <- list()
  num_rh_vec <- rep(NA,fhorz)
  
  for(hh in 1:fhorz){
    num_rh <- num_rh_vec[hh] <- sum(R_id[hh,])
    Sr_tmp <- matrix(0, num_rh, n)
    S0_tmp <- matrix(0, n - num_rh, n)
    
    count_r <- count_0 <- 0
    for(nn in 1:n){
      if(R_id[hh, nn]){
        count_r <- count_r+1
        Sr_tmp[count_r, nn] <- 1
      }else{
        count_0 <- count_0+1
        S0_tmp[count_0, nn] <- 1
      }
    }
    
    Sr_ls[[hh]] <- Sr_tmp
    S0_ls[[hh]] <- S0_tmp
    Srt_ls[[hh]] <- t(Sr_tmp)
    S0t_ls[[hh]] <- t(S0_tmp)
  }
  
  Sr <- bdiag(Sr_ls)
  S0 <- bdiag(S0_ls)
  Srt <- t(Sr)
  S0t <- t(S0)
  
  ret_ls$num_0 <- num_0
  ret_ls$yr_draw <- yr_draw
  ret_ls$Sr <- Sr
  ret_ls$S0 <- S0
  ret_ls$Srt <- Srt
  ret_ls$S0t <- S0t
  
  return(ret_ls)
}

# -------------------------------------------
# draw from predictive distribution
draw_cf_prec <- function(fhorz, n, p,
                         A_draw, a_draw, Sigma_draw, Y0,
                         cf_prec_init){
  
  # initialized quantities
  Alag_sl <- cf_prec_init$Alag_sl
  Hf_ls <- cf_prec_init$Hf_ls
  i_H <- cf_prec_init$i_H
  num_0 <- cf_prec_init$num_0
  yr_draw <- cf_prec_init$yr_draw
  Sr <- cf_prec_init$Sr
  Srt <- cf_prec_init$Srt
  S0 <- cf_prec_init$S0
  S0t <- cf_prec_init$S0t
  
  Hf <- kronecker(Hf_ls[[paste0("Hp", 0)]], diag(n))
  for (pp in 1:p) {
    Hf <- Hf + kronecker(Hf_ls[[paste0("Hp", pp)]], t(A_draw)[, Alag_sl[, pp]])
  }
  Hf <- Hf[,-c(1:(n*p))]
  hf <- kronecker(i_H, a_draw)
  hf0_mat <- matrix(0, fhorz, n)
  
  p_i <- 0
  for(pp in p:1){
    p_i <- p_i + 1
    hf0_mat[p_i,] <- t(A_draw)[, Alag_sl[, p_i:p]] %*% c(t(Y0[1:pp,]))
  }
  
  oti_H <- ot_H <- diag(fhorz)
  Of <- kronecker(ot_H, Sigma_draw)
  Ofi <- kronecker(oti_H, solve(Sigma_draw))
  
  hf <- hf + c(t(hf0_mat))
  Hfi <- solve(Hf)
  
  yf_mu <- Hfi %*% hf
  HiOHit <- Hfi %*% Of %*% t(Hfi) # covariance matrix
  HtOiH <- t(Hf) %*% Ofi %*% Hf # precision matrix
  
  y_V0i <- S0 %*% HtOiH %*% S0t
  Y_V0ichol <- chol(y_V0i)
  y_mu0 <- solve(Y_V0ichol, solve(t(Y_V0ichol), (S0 %*% HtOiH) %*% (yf_mu - Srt %*% yr_draw))) # precision-based computation
  y0_draw <- y_mu0 + solve(Y_V0ichol, rnorm(num_0))
  
  yfr_draw <- S0t %*% y0_draw + Srt %*% yr_draw
  yf_draw <- t(t(matrix(yfr_draw, fhorz, n, byrow = TRUE)))
  return(yf_draw)
}
