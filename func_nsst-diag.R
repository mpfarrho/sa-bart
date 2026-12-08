# ------------------------------------------------------------------------------
# func_nsst-diag.R — plausibility and mixing diagnostics. Predictor-free: touches the
# model only through the core primitives (which touch it only via F_batch).
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# COIN_BIAS — APRR coin calibration: the bias p in
# [1/2, 1] solving log2 + p log p + (1-p) log(1-p) = KL/q. KL/q >= log 2
# corresponds to a fully determined coin (p = 1).
COIN_BIAS <- function(klq) {
  if (!is.finite(klq) || klq < 0) return(NA_real_)
  if (klq >= log(2)) return(1)
  if (klq == 0) return(0.5)
  f <- function(p) log(2) + p * log(p) + (1 - p) * log(1 - p) - klq
  uniroot(f, c(0.5 + 1e-12, 1 - 1e-12))$root
}

# ------------------------------------------------------------------------------
# KL_PLAUSIBILITY — KL_hat = mean_j [ log phi(z_j; r, Omega)
# - log Zhat_j ], entirely from Algorithm-1 by-products (z draws + the warm
# start's unbiased log Zhat). Conservative: upward-biased by ~E[Var(log Zhat)]/2
# (Jensen), so implausibility is never understated. The summands are the log
# tilt weights — their histogram shows WHICH scenario draws carry the
# implausibility (returned for plotting).
#
# Requires a full-rank scenario factor. Singular support, including correlated
# singular laws with positive diagonals, has KL +Inf against the continuous
# predictive law. MODESTY_STAT is available on exact hard coordinates.
#
# screening = TRUE replaces log Zhat by a GAUSSIANIZED p_z (moment-matched
# from an unconditional pre-pass, passed via gauss_mom = list(mu, V)) —
# a screening device ONLY, never the honest number.
KL_PLAUSIBILITY <- function(Z, logZ, nu, screening = FALSE, gauss_mom = NULL) {
  q <- length(nu$r)
  if (!is.null(nu$sampler))
    stop("KL_PLAUSIBILITY: sampler-type nu (shifted pushforward) has no closed-form density; use a Gaussian scenario law if the KL diagnostic is required")
  if (is.null(nu$numerical_rank)) nu <- c(list(r=nu$r), covariance_law(nu$Omega))
  if (nu$numerical_rank < q)
    stop(structure(list(message = "KL_PLAUSIBILITY: singular scenario support has KL +Inf against the continuous predictive law; use MODESTY_STAT for exact hard coordinates (correlated null-space diagnostics are not implemented)",
                        call = NULL, KL = Inf),
                   class = c("nsst_singular_kl_error", "error", "condition")))
  if (q == 0) stop("KL_PLAUSIBILITY: no restrictions")
  # Evaluate the factor's law directly; its rounded Gram matrix can lose a
  # positive direction. Equilibrate before SVD to preserve coordinate scales.
  scale <- sqrt(diag(nu$Omega))
  sf <- svd(nu$Omega_half / scale, nu=q, nv=0)
  if (any(!is.finite(sf$d)) || any(sf$d <= 0))
    stop("KL_PLAUSIBILITY: scenario factor cannot be whitened reliably")
  logdet <- 2 * (sum(log(scale)) + sum(log(sf$d)))
  ldphi <- function(z, r, chol_V)
    -0.5 * sum(backsolve(chol_V, z - r, transpose = TRUE)^2) -
    sum(log(diag(chol_V))) - 0.5 * length(z) * log(2 * pi)
  if (screening) {
    if (is.null(gauss_mom)) stop("screening = TRUE needs gauss_mom = list(mu, V)")
    chG <- chol(gauss_mom$V)
    logZ <- vapply(seq_len(nrow(Z)), function(j)
      ldphi(Z[j, ], gauss_mom$mu, chG), numeric(1))
  }
  residual <- sweep(Z, 2, nu$r, "-")
  w <- crossprod(sf$u, t(sweep(residual, 2, scale, "/"))) / sf$d
  quadratic <- colSums(w^2)
  if (any(!is.finite(quadratic))) stop("KL_PLAUSIBILITY: nonfinite whitened quadratic")
  summands <- -0.5*quadratic - 0.5*logdet - 0.5*q*log(2*pi) - logZ
  kl <- mean(summands)
  list(KL = kl, KL_per_q = kl / q, coin_bias = COIN_BIAS(kl / q),
       se = sd(summands) / sqrt(length(summands)),
       summands = summands, q = q, screening = screening)
}

# ------------------------------------------------------------------------------
# internal: unconditional pre-pass — J0 plain forward simulations of the model
# at theta (no SMC, no weights),
# returning the simulated restricted coordinates z = S_theta(y) in canonical
# order (obs rows via the stacked loadings, shock rows via u). Shared by
# MODESTY_STAT and the pre-pass modes of ELICIT_NU.
sim_z_uncond <- function(theta, pre, s0, J0) {
  n <- pre$n; S <- pre$S
  state <- STATE_INIT(s0, J0, n, S)
  Umat <- array(NA_real_, dim = c(J0, S, n))
  for (h in 1:S) {
    Fx <- theta$F_batch(state$Smat)
    V <- matrix(rnorm(J0 * n), J0, n)
    Ynew <- Fx + V %*% t(theta$Hinv)
    np <- ncol(state$Smat)
    state$Smat <- if (np > n) cbind(Ynew, state$Smat[, 1:(np - n), drop = FALSE]) else Ynew
    state$Ypath[, ((h - 1) * n + 1):(h * n)] <- Ynew
    Umat[, h, ] <- V
  }
  Zsim <- matrix(0, J0, pre$q)
  if (length(pre$obs_canon) > 0)
    Zsim[, pre$obs_canon] <- state$Ypath %*% t(pre$Lt)
  for (h in 1:S) {
    pat <- pre$pat[[h]]
    if (pat$qu > 0)
      Zsim[, pat$sel[pat$q_obs + 1:pat$qu]] <- Umat[, h, ] %*% t(pat$Ru)
  }
  Zsim
}

# ------------------------------------------------------------------------------
# MODESTY_STAT — Leeper-Zha/Andersson-style modesty statistic for hard (or
# mixed) restrictions: forward-simulate z under the model
# at the same theta (cheap unconditional pre-pass, no SMC, no weights),
# estimate (mu_z, V_z), report the standardized distance
# (r - mu_z)' V_z^{-1} (r - mu_z) on the HARD coordinates against chi^2_{q_hard}.
MODESTY_STAT <- function(theta, pre, s0, J0 = 5000) {
  if (!is.null(pre$nu$sampler))
    stop("MODESTY_STAT: sampler-type nu has no hard rows - nothing to test")
  hard <- which(diag(pre$nu$Omega) == 0)
  if (length(hard) == 0)
    stop("MODESTY_STAT: no hard rows - use KL_PLAUSIBILITY")
  ## unconditional pre-pass, batched over J0 paths
  Zsim <- sim_z_uncond(theta, pre, s0, J0)
  mu_z <- colMeans(Zsim[, hard, drop = FALSE])
  V_z <- cov(Zsim[, hard, drop = FALSE])
  d <- pre$nu$r[hard] - mu_z
  stat <- as.numeric(t(d) %*% solve(V_z, d))
  list(stat = stat, df = length(hard), pval = pchisq(stat, length(hard), lower.tail = FALSE),
       mu_z = mu_z, V_z = V_z, hard = hard)
}
