# ------------------------------------------------------------------------------
# func_nsst-est.R — estimation routines for the NSST reference implementation:
# linear-VAR sampler and BART-VAR sampler with per-saved-draw tree retention
# (bart-store pattern).
#
# Adapted from r-code/func_npcf-VAR.R (equation-wise samplers, hierarchical
# Huang-Wand-type covariance prior) and r-code/func_utils.R (horseshoe).
#
# The estimation output feeds the tilt only through ThetaDraw:
#   theta <- list(F_batch = <closure from func_nsst-fx.R>,
#                 H = n x n, Hinv = n x n)          # Hinv %*% t(Hinv) = Sigma
#
# Per-variable outliers in both samplers (outlier = TRUE; Sigma_t =
# O_t Sigma O_t). They enter estimation only; ThetaDraw keeps the
# regular-regime Sigma (o = 1), so the predictive and scenario distributions
# are unchanged. With outlier = FALSE (default) no extra random numbers are
# drawn and the draws equal those of the homoskedastic samplers in
# simulation/func_nsst-est.R exactly.
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# outlier-robust moments for standardizing the data before estimation: per
# column, mean and standard deviation over the observations within 5 x IQR of
# the quartiles, so that a few extreme observations do not set the location
# and scale. The full series, extremes included, is standardized with them.
robust_moments <- function(Y) {
  Y <- as.matrix(Y)
  inside <- apply(Y, 2, function(x) {
    q <- quantile(x, c(0.25, 0.75)); H <- 5 * (q[2] - q[1])
    ifelse(x < q[1] - H | x > q[2] + H, NA_real_, x)
  })
  out <- list(mu = colMeans(inside, na.rm = TRUE), sd = apply(inside, 2, sd, na.rm = TRUE))
  names(out$mu) <- names(out$sd) <- colnames(Y)
  out
}

# ------------------------------------------------------------------------------
# horseshoe update (Makalic & Schmidt, 2015, slice-free inverse-gamma scheme).
# Audited copy of get.hs.min() from func_utils.R (base-R equivalent of
# get.hs(); invgamma::rinvgamma(shape, rate) == 1/rgamma(shape, rate), so the
# two old variants are the same sampler — we keep the dependency-free one).
# bdraw: vector of coefficients (already centered at their prior mean).
get_hs <- function(bdraw, lam_hs, nu_hs, tau_hs, zeta_hs) {
  k <- length(bdraw)
  # local scales
  lam_hs <- 1 / rgamma(k, shape = 1, rate = 1 / nu_hs + bdraw^2 / (2 * tau_hs))
  nu_hs  <- 1 / rgamma(k, shape = 1, rate = 1 + 1 / lam_hs)
  # global scale
  tau_hs  <- 1 / rgamma(1, shape = (k + 1) / 2,
                        rate = 1 / zeta_hs + sum(bdraw^2 / lam_hs) / 2)
  zeta_hs <- 1 / rgamma(1, shape = 1, rate = 1 + 1 / tau_hs)
  list(psi = lam_hs * tau_hs, lam = lam_hs, tau = tau_hs,
       nu = nu_hs, zeta = zeta_hs)
}

# ------------------------------------------------------------------------------
# structural impact factor from a reduced-form covariance draw:
# Hy_t = HF(x_t) + u_t, u_t ~ N(0, I_n), eps_t = Hinv u_t, so
# Hinv %*% t(Hinv) = Sigma. We use the lower-triangular Cholesky factor
# (fixed lower-triangular impact, as in the simulation design).
chol_impact <- function(Sigma) {
  Hinv <- t(chol(Sigma))                    # lower triangular
  H    <- forwardsolve(Hinv, diag(nrow(Sigma)))
  list(H = H, Hinv = Hinv)
}

# Calibrate the Huang-Wand marginal half-t(df = 2) scale so that
# P(sigma_i < sqrt(v_i)) = 0.75 before applying the fixed [.1, 10] prior
# bounds.  Return both the requested and effective calibration so clipping is
# explicit in saved estimator metadata.
calibrate_half_t <- function(v) {
  if (!is.numeric(v) || length(v) == 0L || any(!is.finite(v)) || any(v < 0)) {
    stop(structure(
      list(message = "half-t calibration variances must be finite and nonnegative",
           call = NULL),
      class = c("nsst_prior_input_error", "error", "condition")
    ))
  }
  raw <- sqrt(v) / stats::qt(0.875, df = 2)
  used <- pmin(pmax(raw, 0.1), 10)
  data.frame(
    v = v,
    raw = raw,
    used = used,
    achieved = 2 * stats::pt(sqrt(v) / used, df = 2) - 1,
    clipped = raw != used
  )
}

# ------------------------------------------------------------------------------
# outlier scales (ChaMPAsym, est_mfbart_est.R): eps_t = O_t epst_t with
# O_t = diag(o_t1, ..., o_tn), epst_t ~ N(0, Sigma); o_tn on the grid ot_grid
# with P(o = 1) = 1 - p_n and the remaining mass spread evenly over the other
# grid points; p_n ~ Beta(ot_Ba, ot_Bb).
#
# Closed-form grid posterior, vectorized over t. With Omega = Sigma^{-1} and
# the current standardized residuals epst = eps / O (incl. the updates of
# equations < nn), only coordinate nn of epst changes over the grid:
#   logpost_t(o) = -0.5 Omega_nn (eps_tn / o)^2 - (eps_tn / o) c_tn
#                  - log(o) + log prior(o) + const,
#   c_tn = Omega_{nn,-nn} epst_{t,-nn};
# -log(o) is the Jacobian of eps_tn = o epst_tn. Equations are sequential in
# nn; p_n is updated after each equation's scales.
# rows: periods at which the scales are free (NULL = all). With rows given,
# the scales of the other periods stay at their input values and p_n is held
# at its input value.
draw_outlier_scales <- function(eps, ot, ot_p, Sigmai, ot_grid,
                                ot_Ba = 1, ot_Bb = 99, rows = NULL) {
  T_ <- nrow(eps); n <- ncol(eps); G <- length(ot_grid)
  cum_sel <- outer(seq_len(G), seq_len(G), "<=") * 1
  for (nn in 1:n) {
    Etil <- eps / ot
    cvec <- as.numeric(Etil[, -nn, drop = FALSE] %*% Sigmai[-nn, nn])
    enn <- eps[, nn]
    lprior <- log(c(1 - ot_p[nn], rep(ot_p[nn] / (G - 1), G - 1)))
    logpost <- outer(-0.5 * Sigmai[nn, nn] * enn^2, 1 / ot_grid^2) -
      outer(enn * cvec, 1 / ot_grid) +
      matrix(lprior - log(ot_grid), T_, G, byrow = TRUE)
    logpost <- logpost - logpost[cbind(seq_len(T_), max.col(logpost, ties.method = "first"))]
    probs <- exp(logpost)
    probs <- probs / rowSums(probs)
    new <- ot_grid[rowSums((probs %*% cum_sel) < runif(T_)) + 1L]       # inverse-cdf draw per period
    if (is.null(rows)) {
      ot[, nn] <- new
      ot_sum <- sum(ot[, nn] != 1)
      ot_p[nn] <- rbeta(1, ot_Ba + ot_sum, ot_Bb + T_ - ot_sum)
    } else ot[rows, nn] <- new[rows]
  }
  list(ot = ot, ot_p = ot_p)
}

# conditional moments of eps_tn given eps_{t,-nn} under the outlier model
# (precision form, ChaMPAsym): epst_tn | epst_{t,-nn} ~
# N(-Omega_{nn,-nn} epst_{t,-nn} / Omega_nn, 1 / Omega_nn), scaled by o_tn.
# res: T x n current residuals; returns per-period mean m and variance S.
outlier_cond_moments <- function(res, ot, Sigmai, nn) {
  S <- ot[, nn]^2 / Sigmai[nn, nn]
  m <- -ot[, nn] * as.numeric((res[, -nn, drop = FALSE] / ot[, -nn, drop = FALSE]) %*%
                                Sigmai[-nn, nn]) / Sigmai[nn, nn]
  list(m = m, S = S)
}

# default outlier grid: residuals reach ~12-14 robust sd in 2020, so the
# grid extends to 20
OT_GRID_R1 <- c(1, 2, 3, 6, 8, 10, 15, 20)

# Series outlier scales with Sigma integrated out. Given the Huang-Wand scales,
# Sigma ~ IW(df0, S0); with E~ = eps / O (elementwise),
#   p(O | eps) propto p(O) prod_tn o_tn^-1 |S0 + E~'E~|^(-(df0 + T) / 2),
# o_tn^-1 the Jacobian of eps_tn = o_tn e~_tn. Each o_tn is drawn from this on
# the grid, date by date and series by series. With B = S0 + E~'E~ - e~_t e~_t'
# (date t removed), |S0 + E~'E~| = |B| (1 + e~_t' B^-1 e~_t), and over the
# grid only coordinate n of e~_t changes, so the quadratic form is updated in
# closed form. The inclusion probabilities p_n are then drawn given the scales,
# as in draw_outlier_scales. Drawn before Sigma, followed by Sigma given O,
# this is one exact blocked step for (O, Sigma).
# Joint move per date (sd_prop given): before the series-by-series draws, a
# Metropolis-Hastings move on the series of date t with |z_tn| > 3, z_tn =
# eps_tn / sd_n and sd_n a fixed robust error SD (the set depends on eps only,
# not on the scales). Each of them is proposed independently from
# q_n = (s_n + delta_1) / 2, s_n(g) propto prior(g) g^-1 exp(-(z_tn / g)^2 / 2)
# and delta_1 the point mass at 1 (the mass at 1 keeps the reverse move
# likely); the other series keep their scales; accepted on the collapsed
# target. Moving one series at a time, a date where several series share a
# large error can only be flagged through states far off the error
# correlation, which are much worse than either end; the joint move flags or
# unflags them together.
# rows: as in draw_outlier_scales; only these dates are visited.
draw_outlier_scales_collapsed <- function(eps, ot, ot_p, S0, df0, ot_grid,
                                          ot_Ba = 1, ot_Bb = 99, sd_prop = NULL,
                                          rows = NULL) {
  T_ <- nrow(eps); n <- ncol(eps); G <- length(ot_grid)
  a <- (df0 + T_) / 2
  lprior <- lapply(seq_len(n), function(nn)
    log(c(1 - ot_p[nn], rep(ot_p[nn] / (G - 1), G - 1))) - log(ot_grid))
  Et <- eps / ot
  A <- S0 + crossprod(Et)
  u <- matrix(runif(T_ * n), T_, n)
  for (t in if (is.null(rows)) seq_len(T_) else rows) {
    v <- Et[t, ]
    Binv <- solve(A - tcrossprod(v))
    w <- as.numeric(Binv %*% v)
    q0 <- sum(v * w)
    js <- if (is.null(sd_prop)) integer(0) else which(abs(eps[t, ] / sd_prop) > 3)
    if (length(js)) {
      lq <- lapply(js, function(nn) {
        l <- lprior[[nn]] - 0.5 * (eps[t, nn] / (ot_grid * sd_prop[nn]))^2
        pq <- exp(l - max(l)); pq <- pq / sum(pq)
        log(0.5 * pq + 0.5 * (seq_len(G) == 1L))
      })
      kc <- match(ot[t, js], ot_grid)
      kp <- vapply(lq, function(l) sum(cumsum(exp(l)) < runif(1)) + 1L, integer(1))
      vp <- v; vp[js] <- eps[t, js] / ot_grid[kp]
      wp <- as.numeric(Binv %*% vp); qp <- sum(vp * wp)
      lr <- -a * (log1p(qp) - log1p(q0))
      for (i in seq_along(js))
        lr <- lr + lprior[[js[i]]][kp[i]] - lprior[[js[i]]][kc[i]] + lq[[i]][kc[i]] - lq[[i]][kp[i]]
      if (log(runif(1)) < lr) {
        ot[t, js] <- ot_grid[kp]; v <- vp; w <- wp; q0 <- qp
      }
    }
    for (nn in seq_len(n)) {
      d <- eps[t, nn] / ot_grid - v[nn]               # change of e~_tn per grid point
      q <- q0 + 2 * d * w[nn] + d^2 * Binv[nn, nn]
      lw <- lprior[[nn]] - a * log1p(q)
      pr <- exp(lw - max(lw))
      k <- sum(cumsum(pr) < u[t, nn] * sum(pr)) + 1L
      ot[t, nn] <- ot_grid[k]
      v[nn] <- v[nn] + d[k]; w <- w + d[k] * Binv[, nn]; q0 <- q[k]
    }
    A <- A - tcrossprod(Et[t, ]) + tcrossprod(v)
    Et[t, ] <- v
  }
  if (is.null(rows)) for (nn in seq_len(n)) {
    ot_sum <- sum(ot[, nn] != 1)
    ot_p[nn] <- rbeta(1, ot_Ba + ot_sum, ot_Bb + T_ - ot_sum)
  }
  list(ot = ot, ot_p = ot_p)
}

# rows of the estimation sample (rows p + 1, ... of Yraw) at the dates ot_dates
ot_date_rows <- function(Yraw, p, ot_dates) {
  rows <- match(ot_dates, rownames(Yraw)[-(1:p)])
  if (anyNA(rows)) stop("ot_dates must be dates (rownames) of the estimation sample")
  rows
}

# robust residual SD of series n from an OLS AR(p) regression on its own lags
# (X in the embed() lag order: lag 1 of variables 1..n, then lag 2, ...).
# Sets the leaf scale of the forest, the cross-variable scaling of the mhs
# prior and the proposal SDs of the joint outlier move.
robust_ar_sd <- function(Y, X, p) {
  n <- ncol(Y)
  vapply(seq_len(n), function(nn)
    unname(robust_moments(residuals(lm(Y[, nn] ~ X[, nn + n * (0:(p - 1))])))$sd), numeric(1))
}

# starting values of the outlier scales (argument ot_init of the estimators):
# T x n on ot_grid, rows matching the estimation sample (rows p + 1, ... of
# Yraw). At the dates in flag_dates, series whose OLS AR(p) residual exceeds
# 3 robust SDs start at the grid value nearest to |residual| / SD; all other
# scales start at 1. Starting values only: the target is unchanged, but a
# chain started at o = 1 can stay for long in the state where these dates
# are absorbed into Sigma.
ot_init_dates <- function(Yraw, p, flag_dates = c("2020-04-01", "2020-07-01", "2020-10-01"),
                          ot_grid = OT_GRID_R1) {
  Yraw <- as.matrix(Yraw); n <- ncol(Yraw)
  Ylags <- embed(Yraw, p + 1)
  Y <- Ylags[, 1:n, drop = FALSE]; X <- Ylags[, -(1:n), drop = FALSE]
  rows <- match(flag_dates, rownames(Yraw)[-(1:p)])
  if (anyNA(rows)) stop("ot_init_dates: flag_dates must be dates (rownames) of the estimation sample")
  E <- vapply(seq_len(n), function(nn)
    as.numeric(residuals(lm(Y[, nn] ~ X[, nn + n * (0:(p - 1))]))), numeric(nrow(Y)))
  z <- abs(E[rows, , drop = FALSE]) / matrix(robust_ar_sd(Y, X, p), length(rows), n, byrow = TRUE)
  nearest <- apply(abs(outer(z, ot_grid, "-")), c(1, 2), which.min)
  ot <- matrix(1, nrow(Y), n)
  ot[rows, ] <- ifelse(z > 3, ot_grid[nearest], 1)
  ot
}

# ------------------------------------------------------------------------------
# Minnesota-type horseshoe (mhs; Chan 2021, eqs. 6-7) on the n p lag
# coefficients b_jn of equation n: mean zero, variance kappa_g lambda_jn^2 C_jn
# with C_jn = 1 / l^2 on own lags and sig_n^2 / (l^2 sig_m^2) on lag l of
# variable m != n (sig from robust_ar_sd), local scales lambda_jn ~ C+(0, 1),
# two global scales kappa_1 (own lags) and kappa_2 (other lags) pooled over
# all equations, sqrt(kappa_g) ~ C+(0, 1). Auxiliary-variable updates as in
# get_hs; lam here stores lambda^2 and kap stores kappa. Start at kappa =
# (1, 0.01), lambda = 1.
mhs_init <- function(sig, n, p) {
  kl <- n * p
  lag_of <- rep(seq_len(p), each = n); var_of <- rep(seq_len(n), times = p)
  list(own = vapply(seq_len(n), function(nn) var_of == nn, logical(kl)),        # kl x n
       Cm = vapply(seq_len(n), function(nn)
         ifelse(var_of == nn, 1, sig[nn]^2 / sig[var_of]^2) / lag_of^2, numeric(kl)),
       lam = matrix(1, kl, n), nu = matrix(1, kl, n),
       kap = c(1, 0.01), xi = c(1, 1))
}
# prior variances of the lag coefficients (kl x n), floored as in est_var_lin
mhs_psi <- function(mh) pmax(ifelse(mh$own, mh$kap[1], mh$kap[2]) * mh$lam * mh$Cm, 1e-10)
# local scales of equation nn given its lag coefficients b (length kl)
mhs_local <- function(mh, b, nn) {
  kl <- length(b)
  w <- b^2 / mh$Cm[, nn]
  kap_nn <- ifelse(mh$own[, nn], mh$kap[1], mh$kap[2])
  mh$lam[, nn] <- 1 / rgamma(kl, shape = 1, rate = 1 / mh$nu[, nn] + w / (2 * kap_nn))
  mh$nu[, nn]  <- 1 / rgamma(kl, shape = 1, rate = 1 + 1 / mh$lam[, nn])
  mh
}
# the two pooled global scales given all lag coefficients B (kl x n)
mhs_global <- function(mh, B) {
  wl <- B^2 / (mh$Cm * mh$lam)
  for (g in 1:2) {
    sel <- if (g == 1) mh$own else !mh$own
    mh$kap[g] <- 1 / rgamma(1, shape = (sum(sel) + 1) / 2, rate = 1 / mh$xi[g] + sum(wl[sel]) / 2)
    mh$xi[g]  <- 1 / rgamma(1, shape = 1, rate = 1 + 1 / mh$kap[g])
  }
  mh
}

# ------------------------------------------------------------------------------
# est_var_lin — Bayesian linear VAR, equation-wise Gibbs sampler.
#
# Model: y_t = A' x_t + cons + eps_t, eps_t ~ N(0, Sigma),
#        x_t = (y_{t-1}', ..., y_{t-p}')'.
# Priors: horseshoe on the lag coefficients (centered at a_prior_mean on own
#         first lags, 0 elsewhere); N(0, 10^2) on the intercept;
#         hierarchical Huang-Wand-type inverse-Wishart on Sigma
#         (Sigma | a ~ IW(nu + n - 1, 2 nu diag(1/a)), a_i ~ IG(1/2, 1/A_i^2)).
#
# Adapted from the cond_mean == "lin" branch of npcf_VAR() in func_npcf-VAR.R;
# outlier machinery, nowcasting, and the conditional-forecast path are
# dropped (comparators stay in the old file).
#
# lin_prior: "hs" (default) the horseshoe above with one global scale over all
# equations; "mhs" the Minnesota-type horseshoe of mhs_init, centred at the
# same prior mean, with sig from robust_ar_sd. Retained global scales of mhs
# in mh_kap_store.
# ot_collapse (outlier = TRUE only): FALSE draws the outlier scales given Sigma
# (draw_outlier_scales, after the Sigma step); TRUE draws them with Sigma
# integrated out before the Sigma step (draw_outlier_scales_collapsed). Given
# Sigma, a large error shared by several series can be absorbed into Sigma and
# then stays unflagged; the collapsed step compares both states with Sigma
# integrated out. ot_joint (with ot_collapse only) adds the joint move per
# date, with the proposal SDs from robust_ar_sd.
# ot_init (outlier = TRUE only): starting values of the outlier scales (T x n
# on ot_grid, e.g. from ot_init_dates); the starting Sigma is then drawn from
# the residuals scaled by them.
# ot_dates (outlier = TRUE only): dates (rownames of Yraw) at which the outlier
# scales are free; at all other dates o = 1. Within these dates P(o != 1) is
# held at 0.5 for every series instead of being drawn. NULL (default): scales
# free at every date.
#
# Returns retained draws; build ThetaDraw per draw j via
#   make_F_linear(A_store[j,,], cons_store[j,]) and chol_impact(Sigma_store[j,,]).
est_var_lin <- function(Yraw, p = 1, cons = TRUE,
                        nburn = 2000, nsave = 2000, nthin = 1,
                        a_prior_mean = 0, standardize = FALSE,
                        seed = NULL, quiet = TRUE,
                        outlier = FALSE, ot_grid = OT_GRID_R1,
                        lin_prior = "hs", ot_collapse = FALSE, ot_joint = ot_collapse,
                        ot_init = NULL, ot_dates = NULL) {
  lin_prior <- match.arg(lin_prior, c("hs", "mhs"))
  if ((ot_collapse || ot_joint || !is.null(ot_init) || !is.null(ot_dates)) && !outlier)
    stop("ot_collapse, ot_joint, ot_init and ot_dates need outlier = TRUE")
  if (ot_joint && !ot_collapse) stop("ot_joint needs ot_collapse = TRUE")
  if (!is.null(seed)) set.seed(seed)
  Yraw <- as.matrix(Yraw)
  n <- ncol(Yraw)

  # optional standardization (driver-level convention of est_cf.R)
  if (standardize) {
    Ymu <- colMeans(Yraw); Ysd <- apply(Yraw, 2, sd)
    Yraw <- scale(Yraw, center = Ymu, scale = Ysd)
  } else {
    Ymu <- rep(0, n); Ysd <- rep(1, n)
  }

  # design matrices (embed convention: lag-window ordering matches F_batch)
  Ylags <- embed(Yraw, p + 1)
  Y <- Ylags[, 1:n, drop = FALSE]
  Xlag <- Ylags[, -(1:n), drop = FALSE]
  X <- if (cons) cbind(Xlag, 1) else Xlag
  k  <- ncol(X)                              # n*p (+1 if cons)
  kl <- n * p                                # lag block size
  T_ <- nrow(Y)

  # prior mean: a_prior_mean on own first lag, 0 elsewhere (old code: A_mu = 1)
  A_prior <- matrix(0, k, n)
  A_prior[1:n, 1:n] <- diag(n) * a_prior_mean

  # horseshoe state on the lag block (intercept gets fixed N(0, 10^2) prior;
  # unlike func_npcf-VAR.R)
  lam_A <- nu_A <- matrix(1, kl, n)
  tau_A <- zeta_A <- 1
  theta_A <- matrix(1, k, n)
  if (cons) theta_A[k, ] <- 100
  ar_sd <- if (lin_prior == "mhs" || ot_joint) robust_ar_sd(Y, Xlag, p) else NULL
  if (lin_prior == "mhs") {
    mh <- mhs_init(ar_sd, n, p)
    theta_A[1:kl, ] <- mhs_psi(mh)
  }

  # OLS quantities for the covariance-prior calibration (as in old code)
  A_OLS <- tryCatch(solve(crossprod(X), crossprod(X, Y)),
                    error = function(e) solve(crossprod(X) + diag(k), crossprod(X, Y)))
  Sigma_OLS <- crossprod(Y - X %*% A_OLS) / max(T_ - k, 1)
  sig2_OLS <- diag(Sigma_OLS)

  # Huang-Wand-type hierarchical IW prior: calibrate half-t scales A_i so that
  # P(sigma_i < sqrt(sig2_OLS_i)) = 0.75 before the fixed prior bounds.
  Sig_s0nu <- 2
  Sig_s0 <- Sig_s0nu + n - 1
  prior_metadata <- calibrate_half_t(sig2_OLS)
  Sig_A0 <- prior_metadata$used
  Sig_a0 <- (1 / Sig_A0^2) / (1 / 2 + 1)

  # initialization
  A_draw <- A_prior
  s1 <- Sig_s0 + T_
  Sig_S0 <- 2 * Sig_s0nu * diag(1 / Sig_a0, n)
  Sigmai_draw <- matrix(rWishart(1, s1, solve(Sig_S0 + crossprod(Y - X %*% A_draw))), n, n)
  Sigma_draw <- solve(Sigmai_draw)

  # storage
  ntot <- nburn + nsave * nthin
  thin_set <- seq(nburn + 1, ntot, by = nthin)
  A_store     <- array(NA_real_, dim = c(nsave, kl, n))
  cons_store  <- matrix(0, nsave, n)
  Sigma_store <- array(NA_real_, dim = c(nsave, n, n))
  mh_kap_store <- if (lin_prior == "mhs") matrix(NA_real_, nsave, 2) else NULL
  savecount <- 0

  # outlier state (estimation only; see draw_outlier_scales)
  ot_draw <- matrix(1, T_, n)
  ot_rows <- if (is.null(ot_dates)) NULL else ot_date_rows(Yraw, p, ot_dates)
  ot_p <- rep(if (is.null(ot_rows)) 1e-4 else 0.5, n)
  if (outlier) {
    ot_store   <- array(NA_real_, dim = c(nsave, T_, n))
    ot_p_store <- matrix(NA_real_, nsave, n)
  }
  if (!is.null(ot_init)) {
    stopifnot(identical(dim(ot_init), c(T_, n)), all(ot_init %in% ot_grid),
              is.null(ot_rows) || all(ot_init[-ot_rows, ] == 1))
    ot_draw <- ot_init
    Sigmai_draw <- matrix(rWishart(1, s1, solve(Sig_S0 + crossprod((Y - X %*% A_draw) / ot_draw))), n, n)
    Sigma_draw <- solve(Sigmai_draw)
  }

  if (!quiet) pb <- txtProgressBar(min = 0, max = ntot, style = 3)
  for (irep in 1:ntot) {
    # (1) VAR coefficients equation-by-equation, conditional on Sigma:
    # regress on the conditional moments of eq nn given the other equations'
    # current residuals (old code, covariance-based variant; precision form
    # with per-period moments under the outlier model)
    for (nn in 1:n) {
      if (outlier) {
        cm <- outlier_cond_moments(Y - X %*% A_draw, ot_draw, Sigmai_draw, nn)
        m_nn <- cm$m; S_nn <- cm$S
      } else {
        Sn0 <- Sigma_draw[nn, -nn, drop = FALSE] %*% solve(Sigma_draw[-nn, -nn, drop = FALSE])
        m_nn <- t(tcrossprod(Sn0, (Y - X %*% A_draw)[, -nn, drop = FALSE]))
        S_nn <- as.numeric(Sigma_draw[nn, nn] - Sn0 %*% Sigma_draw[-nn, nn, drop = FALSE])
      }

      YY <- (Y[, nn] - m_nn) / sqrt(S_nn)
      XX <- X / sqrt(S_nn)

      VA_inv  <- diag(k) / theta_A[, nn]
      VA_post <- solve(crossprod(XX) + VA_inv)
      A_post  <- VA_post %*% (VA_inv %*% A_prior[, nn] + crossprod(XX, YY))
      A_draw[, nn] <- as.numeric(A_post + t(chol(VA_post)) %*% rnorm(k))
    }
    eps <- Y - X %*% A_draw

    # (2) covariance matrix: Huang-Wand hierarchical IW.
    # Full conditional of the scale hyperparameters a_i is
    # IG((nu + n)/2, nu (Sigma^{-1})_{ii} + 1/A_i^2) — shape uses the
    # DIMENSION n, not the sample size T.
    Sig_a0 <- 1 / rgamma(n, shape = 0.5 * (Sig_s0nu + n),
                         rate = Sig_s0nu * diag(Sigmai_draw) + 1 / Sig_A0^2)
    Sig_S0 <- 2 * Sig_s0nu * diag(1 / Sig_a0, n)
    # (2a) collapsed outlier step: scales with Sigma integrated out, then Sigma given them
    if (outlier && ot_collapse) {
      od <- draw_outlier_scales_collapsed(eps, ot_draw, ot_p, Sig_S0, Sig_s0, ot_grid,
                                          sd_prop = if (ot_joint) ar_sd, rows = ot_rows)
      ot_draw <- od$ot; ot_p <- od$ot_p
    }
    S1 <- Sig_S0 + crossprod(if (outlier) eps / ot_draw else eps)
    Sigmai_draw <- matrix(rWishart(1, s1, solve(S1)), n, n)
    Sigma_draw <- solve(Sigmai_draw)

    # (2b) outlier scales and probabilities given Sigma
    if (outlier && !ot_collapse) {
      od <- draw_outlier_scales(eps, ot_draw, ot_p, Sigmai_draw, ot_grid, rows = ot_rows)
      ot_draw <- od$ot; ot_p <- od$ot_p
    }

    # (3) shrinkage prior on the lag block
    lag_ix <- 1:kl
    if (lin_prior == "hs") {
      hs <- get_hs(bdraw = as.numeric(A_draw[lag_ix, ] - A_prior[lag_ix, ]),
                   lam_hs = as.numeric(lam_A), nu_hs = as.numeric(nu_A),
                   tau_hs = tau_A, zeta_hs = zeta_A)
      lam_A <- matrix(hs$lam, kl, n)
      nu_A  <- matrix(hs$nu, kl, n)
      tau_A <- hs$tau; zeta_A <- hs$zeta
      theta_A[lag_ix, ] <- matrix(pmax(hs$psi, 1e-10), kl, n)
    } else {
      B <- A_draw[lag_ix, , drop = FALSE] - A_prior[lag_ix, , drop = FALSE]
      for (nn in 1:n) mh <- mhs_local(mh, B[, nn], nn)
      mh <- mhs_global(mh, B)
      theta_A[lag_ix, ] <- mhs_psi(mh)
    }

    # storage
    if (irep %in% thin_set) {
      savecount <- savecount + 1
      A_store[savecount, , ]     <- A_draw[lag_ix, ]
      if (cons) cons_store[savecount, ] <- A_draw[k, ]
      Sigma_store[savecount, , ] <- Sigma_draw
      if (lin_prior == "mhs") mh_kap_store[savecount, ] <- mh$kap
      if (outlier) {
        ot_store[savecount, , ] <- ot_draw
        ot_p_store[savecount, ] <- ot_p
      }
    }
    if (!quiet) setTxtProgressBar(pb, irep)
  }
  if (!quiet) close(pb)

  out <- list(A_store = A_store, cons_store = cons_store, Sigma_store = Sigma_store,
              n = n, p = p, cons = cons, Ymu = Ymu, Ysd = Ysd,
              prior_metadata = prior_metadata,
              nburn = nburn, nsave = nsave, nthin = nthin)
  if (lin_prior == "mhs") out <- c(out, list(lin_prior = "mhs", ar_sd = ar_sd,
                                             mh_kap_store = mh_kap_store))
  if (outlier) out <- c(out, list(outlier = TRUE, ot_grid = ot_grid,
                                  ot_store = ot_store, ot_p_store = ot_p_store))
  if (ot_collapse) out <- c(out, list(ot_collapse = TRUE, ot_joint = ot_joint))
  if (!is.null(ot_dates)) out <- c(out, list(ot_dates = ot_dates))
  out
}

# ==============================================================================
# BART-VAR sampler with per-saved-draw tree retention
# ==============================================================================

# ------------------------------------------------------------------------------
# internal: construct one per-equation dbarts (>= 1.0-0) sampler driven one
# sweep at a time via run(0L, 1L) (dbarts-embedding pattern: n.samples = 1,
# n.burn = 0, updateState = FALSE, state captured explicitly with storeState()).
# Residual variance is handled OUTSIDE BART: sigma is fixed at 1
# (family = gaussian(sigma = fixed(1))) and the equation-level conditional
# variance S_nn enters through the observation weights 1/S_nn, which dbarts
# reads as precisions. The leaf prior is normal(k = 1.96) on half the range
# of y, calibrated once at construction. split_probs: NULL (uniform) or one
# non-negative weight per column of X. The sampler's own generator is seeded
# from R's stream, so set.seed() upstream fixes the chain. Used both at
# estimation time and to rebuild identical sampler objects for prediction
# (same data + n.cuts => identical cut points, so setState() restores a draw).
bart_sampler_build <- function(y, X, num_trees = 250L, split_probs = NULL) {
  if (utils::packageVersion("dbarts") < "1.0.0") {
    stop("dbarts >= 1.0-0 required (put its library first on R_LIBS); found ",
         format(utils::packageVersion("dbarts")))
  }
  # dbarts() evaluates its prior arguments in its own namespace, so normal()
  # and fixed() appear unqualified with the package attached
  require(dbarts)
  control <- dbartsControl(
    verbose = FALSE, keepTrainingFits = TRUE, keepTrees = FALSE,
    n.samples = 1L, n.burn = 0L, n.chains = 1L, n.threads = 1L, n.thin = 1L,
    printCutoffs = 0L, updateState = FALSE,
    seed = sample.int(.Machine$integer.max, 1L)
  )
  dbarts(y ~ X,
         control = control, n.trees = as.integer(num_trees),
         n.cuts = 100L, useQuantiles = FALSE,
         power = 2, base = 0.95, split.probs = split_probs,
         leaf.prior = normal(k = 1.96),
         family = gaussian(sigma = fixed(1)),
         n.samples = 1L, weights = rep(1, length(y)))
}

# Update only the Gaussian likelihood for one equation. The sampler remains
# constructed on the original response so dbarts' response range, tree prior,
# and original-unit leaf prior stay fixed throughout the Gibbs chain
# (setOffset with updateScale = FALSE does not re-anchor the leaf prior).
# variance: scalar (homoskedastic) or one value per observation (outliers).
bart_equation_likelihood <- function(sampler, offset, variance) {
  if (!is.numeric(offset) || length(offset) != length(sampler$data@y) ||
      any(!is.finite(offset)) || !is.numeric(variance) ||
      !(length(variance) %in% c(1L, length(offset))) ||
      any(!is.finite(variance)) || any(variance <= 0)) {
    stop(structure(
      list(message = "BART likelihood offset and variance must be finite and conformable",
           call = NULL),
      class = c("nsst_bart_likelihood_error", "error", "condition")
    ))
  }
  sampler$setOffset(as.numeric(offset), updateScale = FALSE)
  sampler$setWeights(rep(1 / as.numeric(variance), length.out = length(offset)))
  invisible(NULL)
}

# rebuild fresh sampler objects for an estimation output (fresh R session /
# after the estimation samplers are gone); construction is identical to
# estimation time, so setState() on them reproduces retained draws exactly.
# The attached registry environment enables make_F_bart's restore-skipping
# (see func_nsst-fx.R); it is shared by reference across copies of the list.
rebuild_bart_samplers <- function(est) {
  valid_count <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 &&
      x == floor(x) && x <= .Machine$integer.max
  }
  valid <- is.list(est) &&
    identical(est$state_schema, "nsst-bart-v3") &&
    identical(est$dbarts_version, as.character(utils::packageVersion("dbarts"))) &&
    is.matrix(est$train_y) && is.numeric(est$train_y) &&
    is.matrix(est$train_X) && is.numeric(est$train_X) &&
    nrow(est$train_y) > 0L && ncol(est$train_y) > 0L &&
    nrow(est$train_X) > 0L && ncol(est$train_X) > 0L &&
    all(is.finite(est$train_y)) && all(is.finite(est$train_X)) &&
    valid_count(est$n) && valid_count(est$num_trees) &&
    ncol(est$train_y) == est$n && nrow(est$train_y) == nrow(est$train_X)
  if (!valid) {
    stop(structure(
      list(message = "unsupported or malformed retained BART state schema",
           call = NULL),
      class = c("nsst_state_schema_error", "error", "condition")
    ))
  }
  # with the linear block the samplers are built on the dummy responses
  build_y <- if (isTRUE(est$lin_block)) est$ydum else est$train_y
  sl <- lapply(seq_len(as.integer(est$n)), function(nn)
    bart_sampler_build(build_y[, nn], est$train_X,
                       as.integer(est$num_trees)))
  attr(sl, "nsst_registry") <- new.env(parent = emptyenv())
  sl
}

# ------------------------------------------------------------------------------
# ThetaDraw constructors: map retained draw j of an
# estimation output to theta = list(F_batch, H, Hinv)
theta_lin_draw <- function(est, j) {
  hh <- chol_impact(est$Sigma_store[j, , ])
  A_j <- est$A_store[j, , ]
  c_j <- if (est$cons) est$cons_store[j, ] else rep(0, est$n)
  # A ((n*p) x n) and cons are carried alongside F_batch: the linear
  # comparators (APRR closed form, precision sampler) need the coefficients
  list(F_batch = make_F_linear(A_j, c_j), H = hh$H, Hinv = hh$Hinv,
       A = A_j, cons = c_j)
}
# with the linear block: F_batch = intercept + linear lags + forest
theta_bart_draw <- function(est, j, sampler_list) {
  hh <- chol_impact(est$Sigma_store[j, , ])
  G <- make_F_bart(est$state_store[[j]], sampler_list)
  if (!isTRUE(est$lin_block)) return(list(F_batch = G, H = hh$H, Hinv = hh$Hinv))
  A_j <- est$A_store[j, , ]; c_j <- est$cons_store[j, ]
  list(F_batch = function(Smat) G(Smat) + sweep(Smat %*% A_j, 2, c_j, "+"),
       H = hh$H, Hinv = hh$Hinv, A = A_j, cons = c_j)
}

# ------------------------------------------------------------------------------
# Estimation cache split by draws. The tree states dominate the size of a BART
# fit (several MB per retained draw), so they are saved in chunk files next to
# the cache and a task loads only the draws it evaluates.
#   save_est_cache(est, meta, file, chunk): <file> holds est without
#     state_store (plus est$state_chunks: file names and draws per chunk) and
#     meta; <stem>_sKK.rda holds the states of chunk KK. Fits without tree
#     states are saved whole.
#   load_est_states(est, file, draws): est with state_store filled at draws
#     and NULL elsewhere (unchanged for fits saved whole).
save_est_cache <- function(est, meta, file, chunk = 25L) {
  put <- function(env, f) {
    tmp <- paste0(f, ".tmp")
    save(list = ls(env), envir = env, file = tmp)
    stopifnot(file.rename(tmp, f))
  }
  if (!is.null(est$state_store)) {
    stopifnot(length(est$state_store) == est$nsave)
    groups <- unname(split(seq_len(est$nsave), ceiling(seq_len(est$nsave) / chunk)))
    files <- sprintf("%s_s%02d.rda", sub("\\.rda$", "", basename(file)), seq_along(groups))
    for (k in seq_along(groups)) {
      e <- new.env()
      e$draws <- groups[[k]]; e$states <- est$state_store[groups[[k]]]
      put(e, file.path(dirname(file), files[k]))
    }
    est$state_store <- NULL
    est$state_chunks <- list(files = files, draws = groups)
  }
  e <- new.env(); e$est <- est; e$meta <- meta
  put(e, file)
  invisible(file)
}

load_est_states <- function(est, file, draws) {
  if (is.null(est$state_chunks)) return(est)
  draws <- sort(unique(as.integer(draws)))
  stopifnot(length(draws) >= 1L, all(draws %in% seq_len(est$nsave)))
  est$state_store <- vector("list", est$nsave)
  for (k in seq_along(est$state_chunks$files)) {
    keep <- intersect(est$state_chunks$draws[[k]], draws)
    if (!length(keep)) next
    e <- new.env()
    load(file.path(dirname(file), est$state_chunks$files[k]), envir = e)
    stopifnot(identical(e$draws, est$state_chunks$draws[[k]]))
    est$state_store[keep] <- e$states[match(keep, e$draws)]
  }
  est
}

# ------------------------------------------------------------------------------
# Independent chains pooled into one fit.
#   pool_est_chains(ests): the outputs of est_var_lin or est_bart_var from
#     several seeds on the same data and settings, pooled in the order given:
#     every *_store is bound along its draw dimension (lists concatenated),
#     nsave is the total, and est$chain holds the chain of each draw. Every
#     other field has to be identical across the chains.
#   chain_rhat(fn, chain): rank-normalised split R-hat and bulk effective
#     sample size (posterior package) per column of fn (draws x functionals)
#     over chains of equal length; NULL without the package or with one chain.
pool_est_chains <- function(ests) {
  stopifnot(is.list(ests), length(ests) >= 1L)
  ns <- vapply(ests, function(e) as.integer(e$nsave), integer(1))
  out <- ests[[1]]
  for (nm in setdiff(names(out), "nsave")) {
    xs <- lapply(ests, `[[`, nm)
    if (!grepl("_store$", nm)) {
      if (!all(vapply(xs, identical, logical(1), xs[[1]]))) stop("chains differ in ", nm)
      next
    }
    if (is.null(xs[[1]])) next
    if (is.list(xs[[1]])) {
      stopifnot(vapply(xs, length, integer(1)) == ns)
      out[[nm]] <- do.call(c, xs)
    } else {
      d <- dim(xs[[1]])
      stopifnot(!is.null(d), vapply(xs, function(x) identical(dim(x)[-1], d[-1]), logical(1)),
                vapply(xs, function(x) dim(x)[1], integer(1)) == ns)
      m <- do.call(rbind, lapply(xs, function(x) matrix(x, dim(x)[1])))
      out[[nm]] <- array(m, c(nrow(m), d[-1]))
      if (!is.null(dimnames(xs[[1]]))) dimnames(out[[nm]]) <- c(list(NULL), dimnames(xs[[1]])[-1])
    }
  }
  out$nsave <- sum(ns)
  out$chain <- rep(seq_along(ests), ns)
  out
}

chain_rhat <- function(fn, chain) {
  K <- length(unique(chain)); len <- table(chain)
  if (K < 2L || !requireNamespace("posterior", quietly = TRUE)) return(NULL)
  stopifnot(is.matrix(fn), nrow(fn) == length(chain), all(len == len[1]), all(is.finite(fn)))
  a <- array(NA_real_, c(len[1], K, ncol(fn)))
  for (k in seq_len(K)) a[, k, ] <- fn[chain == sort(unique(chain))[k], ]
  cm <- apply(a, c(2, 3), mean)
  data.frame(functional = colnames(fn), rhat = apply(a, 3, posterior::rhat),
             ess = apply(a, 3, posterior::ess_bulk),
             chain_mean_range_in_sd = apply(cm, 2, function(x) diff(range(x))) / apply(fn, 2, sd),
             row.names = NULL)
}

# ------------------------------------------------------------------------------
# est_bart_var — Bayesian BART-VAR, equation-wise Gibbs sampler with tree
# retention per saved draw (A7: pathwise-evaluable F draws).
#
# Model: y_t = F(x_t) + eps_t, eps_t ~ N(0, Sigma), F fitted by independent
# per-equation BART ensembles (no intercept: BART absorbs the mean, as in the
# cond_mean == "bart" branch of npcf_VAR). Homoskedastic Sigma
# or, with outlier = TRUE, per-variable outliers in estimation;
# same hierarchical Huang-Wand IW prior as est_var_lin.
#
# Adapted from func_npcf-VAR.R (equation-wise BART step with conditional
# moments m_nn, S_nn given the other equations) + the bart-store retention
# pattern (storeState() + serialize/unserialize deep copy per saved draw).
#
# Per retained draw j, the evaluator seam is
#   make_F_bart(est$state_store[[j]], sampler_list)
# with sampler_list either the returned live `sampler_list` or
# rebuild_bart_samplers(est).
#
# minnesota: NULL (uniform split probabilities) or c(lambda1, lambda2) for a
# Minnesota-type prior on the split probabilities s_n of equation n,
#   s_n ~ Dirichlet(phi_n),  phi_n = lambda1 / l^2 for lag l of variable n,
#                                    lambda2 / l^2 for lag l of any other variable
# (the lag structure of Lima, Carvalho, Lopes and Herren, 2025, without their
# residual-variance ratio: a split is invariant to the scale of its
# predictor). After each tree update of equation n, s_n is drawn from
# Dirichlet(phi_n + split counts of the forest) and installed as the tree
# prior. The draw treats the tree prior as multinomial in the split counts,
# which holds approximately for trees deeper than one split. Retained draws
# of s_n are returned in split_store.
#
# lin_block = TRUE: a sampled linear VAR(p) block plus one forest per equation,
#   y_nt = c_n + x_t' a_n + g_n(x_t) + e_nt,
# with the mhs prior (mhs_init) on a_n, N(0, 10^2) on c_n, and per equation
# the linear block drawn first, then its local mhs scales, then one forest
# sweep on the partial residual; the global mhs scales after all equations.
# Leaf prior of g_n: centred at zero, prior SD of the function leaf_c * sig_n,
# sig_n from robust_ar_sd. dbarts centres and scales the leaf prior on the
# response a sampler is built on, so each sampler is built on the dummy
# response ydum_n = (-1, 1, 0, ..., 0) * 1.96 * leaf_c * sig_n (midrange 0,
# half-range 1.96 leaf_c sig_n, k = 1.96) and the working response enters
# through the offset: the likelihood mean is g_n + offset with
# offset = ydum_n - (y_n - linear part - conditional mean of e_n), so the
# forest fits the partial residual, and predict() returns the forest alone.
# Start: the linear block at its posterior mean alone with unit error variance
# and the initial prior variances, the forest at zero. Not combined with
# minnesota. Adds A_store, cons_store, LF_store (linear part of the fit),
# mh_kap_store, leaf_c, leaf_sig and ydum to the output; FX_store is the whole
# conditional mean, and theta_bart_draw / rebuild_bart_samplers handle both.
#
# ot_collapse, ot_joint, ot_init, ot_dates (outlier = TRUE only): as in
# est_var_lin, with the proposal SDs of the joint move from robust_ar_sd.
est_bart_var <- function(Yraw, p = 1,
                         nburn = 1000, nsave = 500, nthin = 2,
                         num_trees = 250L, standardize = FALSE,
                         seed = NULL, quiet = TRUE,
                         outlier = FALSE, ot_grid = OT_GRID_R1,
                         minnesota = NULL,
                         lin_block = FALSE, leaf_c = 1,
                         ot_collapse = FALSE, ot_joint = ot_collapse,
                         ot_init = NULL, ot_dates = NULL) {
  if (!requireNamespace("dbarts", quietly = TRUE)) stop("dbarts required")
  if (lin_block && !is.null(minnesota)) stop("lin_block is not combined with minnesota")
  if ((ot_collapse || ot_joint || !is.null(ot_init) || !is.null(ot_dates)) && !outlier)
    stop("ot_collapse, ot_joint, ot_init and ot_dates need outlier = TRUE")
  if (ot_joint && !ot_collapse) stop("ot_joint needs ot_collapse = TRUE")
  if (!is.null(seed)) set.seed(seed)
  Yraw <- as.matrix(Yraw)
  n <- ncol(Yraw)

  if (standardize) {
    Ymu <- colMeans(Yraw); Ysd <- apply(Yraw, 2, sd)
    Yraw <- scale(Yraw, center = Ymu, scale = Ysd)
  } else {
    Ymu <- rep(0, n); Ysd <- rep(1, n)
  }

  # design matrices (same embed()/lag-window convention as est_var_lin;
  # no intercept column — BART absorbs the level)
  Ylags <- embed(Yraw, p + 1)
  Y <- Ylags[, 1:n, drop = FALSE]
  X <- Ylags[, -(1:n), drop = FALSE]
  T_ <- nrow(Y)

  # Minnesota weights: columns of X are lag 1 of variables 1..n, then lag 2, ...
  if (!is.null(minnesota)) {
    if (!is.numeric(minnesota) || length(minnesota) != 2L ||
        !all(is.finite(minnesota)) || any(minnesota <= 0)) {
      stop("minnesota must be NULL or c(lambda1, lambda2), both positive")
    }
    lag_of <- rep(seq_len(p), each = n); var_of <- rep(seq_len(n), times = p)
    split_phi <- t(vapply(seq_len(n), function(nn)
      ifelse(var_of == nn, minnesota[1], minnesota[2]) / lag_of^2, numeric(n * p)))
    split_cur <- split_phi / rowSums(split_phi)
  }

  # per-equation samplers (manual Gibbs; settings above); with the linear
  # block built on the dummy responses that set the leaf prior
  leaf_sig <- if (lin_block || ot_joint) robust_ar_sd(Y, X, p) else NULL
  if (lin_block) {
    ydum <- vapply(seq_len(n), function(nn)
      c(-1, 1, rep(0, T_ - 2)) * 1.96 * leaf_c * leaf_sig[nn], numeric(T_))
    sampler_list <- lapply(seq_len(n), function(nn) bart_sampler_build(ydum[, nn], X, num_trees))
  } else {
    sampler_list <- lapply(seq_len(n), function(nn)
      bart_sampler_build(Y[, nn], X, num_trees,
                         split_probs = if (is.null(minnesota)) NULL else split_cur[nn, ]))
  }

  # linear block: design (intercept first, then the lags), prior variances
  # (one column per equation), start; Lf stays zero without the block
  Lf <- matrix(0, T_, n)
  if (lin_block) {
    kl <- n * p
    Z <- cbind(1, X)
    ZZ <- crossprod(Z)
    mh <- mhs_init(leaf_sig, n, p)
    pv <- rbind(100, mhs_psi(mh))
    a <- vapply(seq_len(n), function(nn)
      as.numeric(solve(ZZ + diag(1 / pv[, nn]), crossprod(Z, Y[, nn]))), numeric(kl + 1))
    Lf <- Z %*% a
  }

  # covariance prior: identical calibration to est_var_lin (see there); the
  # "OLS" residuals here come from a ridge fit, only used to set the scale
  k <- ncol(X)
  A_ridge <- solve(crossprod(X) + diag(k), crossprod(X, Y))
  sig2_OLS <- diag(crossprod(Y - X %*% A_ridge) / max(T_ - k, 1))
  Sig_s0nu <- 2
  Sig_s0 <- Sig_s0nu + n - 1
  prior_metadata <- calibrate_half_t(sig2_OLS)
  Sig_A0 <- prior_metadata$used
  Sig_a0 <- (1 / Sig_A0^2) / (1 / 2 + 1)

  # initialization
  FX <- Y * 0
  offset_cur <- matrix(0, T_, n)
  s1 <- Sig_s0 + T_
  Sig_S0 <- 2 * Sig_s0nu * diag(1 / Sig_a0, n)
  Sigmai_draw <- matrix(rWishart(1, s1, solve(Sig_S0 + crossprod(Y - Lf))), n, n)
  Sigma_draw <- solve(Sigmai_draw)

  # storage
  ntot <- nburn + nsave * nthin
  thin_set <- seq(nburn + 1, ntot, by = nthin)
  FX_store    <- array(NA_real_, dim = c(nsave, T_, n))
  Sigma_store <- array(NA_real_, dim = c(nsave, n, n))
  state_store <- vector("list", nsave)
  split_store <- if (is.null(minnesota)) NULL else array(NA_real_, dim = c(nsave, n, n * p))
  if (lin_block) {
    LF_store     <- array(NA_real_, dim = c(nsave, T_, n))
    A_store      <- array(NA_real_, dim = c(nsave, kl, n))
    cons_store   <- matrix(NA_real_, nsave, n)
    mh_kap_store <- matrix(NA_real_, nsave, 2)
  }
  savecount <- 0

  # outlier state (estimation only; see draw_outlier_scales)
  ot_draw <- matrix(1, T_, n)
  ot_rows <- if (is.null(ot_dates)) NULL else ot_date_rows(Yraw, p, ot_dates)
  ot_p <- rep(if (is.null(ot_rows)) 1e-4 else 0.5, n)
  if (outlier) {
    ot_store   <- array(NA_real_, dim = c(nsave, T_, n))
    ot_p_store <- matrix(NA_real_, nsave, n)
  }
  if (!is.null(ot_init)) {
    stopifnot(identical(dim(ot_init), c(T_, n)), all(ot_init %in% ot_grid),
              is.null(ot_rows) || all(ot_init[-ot_rows, ] == 1))
    ot_draw <- ot_init
    Sigmai_draw <- matrix(rWishart(1, s1, solve(Sig_S0 + crossprod((Y - Lf) / ot_draw))), n, n)
    Sigma_draw <- solve(Sigmai_draw)
  }

  if (!quiet) pb <- txtProgressBar(min = 0, max = ntot, style = 3)
  for (irep in 1:ntot) {
    # (1) equation-wise BART step, conditional on Sigma: fit F_nn to
    # Y[,nn] minus the conditional adjustment from the other equations'
    # current residuals; S_nn enters through the weights (sigma pinned at 1).
    # Under the outlier model the moments are per period (precision form).
    # With the linear block, the linear block, its local scales and then the
    # forest given the linear block.
    for (nn in 1:n) {
      if (outlier) {
        cm <- outlier_cond_moments(Y - Lf - FX, ot_draw, Sigmai_draw, nn)
        m_nn <- cm$m; S_nn <- cm$S
      } else {
        Sn0 <- Sigma_draw[nn, -nn, drop = FALSE] %*% solve(Sigma_draw[-nn, -nn, drop = FALSE])
        m_nn <- t(tcrossprod(Sn0, (Y - Lf - FX)[, -nn, drop = FALSE]))
        S_nn <- as.numeric(Sigma_draw[nn, nn] - Sn0 %*% Sigma_draw[-nn, nn, drop = FALSE])
      }

      if (lin_block) {
        r_nn <- Y[, nn] - FX[, nn] - as.numeric(m_nn)
        if (outlier) {
          V <- solve(crossprod(Z / sqrt(S_nn)) + diag(1 / pv[, nn]))
          a[, nn] <- as.numeric(V %*% crossprod(Z, r_nn / S_nn) + t(chol(V)) %*% rnorm(kl + 1))
        } else {
          V <- solve(ZZ / S_nn + diag(1 / pv[, nn]))
          a[, nn] <- as.numeric(V %*% crossprod(Z, r_nn) / S_nn + t(chol(V)) %*% rnorm(kl + 1))
        }
        Lf[, nn] <- as.numeric(Z %*% a[, nn])
        mh <- mhs_local(mh, a[-1, nn], nn)
        pv[-1, nn] <- mhs_psi(mh)[, nn]
        offset_cur[, nn] <- ydum[, nn] - (Y[, nn] - Lf[, nn] - as.numeric(m_nn))
      } else {
        offset_cur[, nn] <- as.numeric(m_nn)
      }
      bart_equation_likelihood(sampler_list[[nn]], offset_cur[, nn], S_nn)
      rep_nn <- sampler_list[[nn]]$run(0L, 1L)     # one BART Gibbs update
      FX[, nn] <- as.numeric(rep_nn$train) - offset_cur[, nn]

      # split probabilities given the forest (floored: dbarts needs them positive)
      if (!is.null(minnesota)) {
        g <- rgamma(n * p, split_phi[nn, ] +
                      as.numeric(sampler_list[[nn]]$getForestVariableCounts()))
        g <- pmax(g / sum(g), 1e-300)
        split_cur[nn, ] <- g / sum(g)
        sampler_list[[nn]]$setTreePrior(split.probs = split_cur[nn, ])
      }
    }
    eps <- Y - Lf - FX

    # (1d) global mhs scales of the linear block
    if (lin_block) {
      mh <- mhs_global(mh, a[-1, , drop = FALSE])
      pv[-1, ] <- mhs_psi(mh)
    }

    # (2) covariance matrix: Huang-Wand hierarchical IW (dimension-n shape)
    Sig_a0 <- 1 / rgamma(n, shape = 0.5 * (Sig_s0nu + n),
                         rate = Sig_s0nu * diag(Sigmai_draw) + 1 / Sig_A0^2)
    Sig_S0 <- 2 * Sig_s0nu * diag(1 / Sig_a0, n)
    # (2a) collapsed outlier step: scales with Sigma integrated out, then Sigma given them
    if (outlier && ot_collapse) {
      od <- draw_outlier_scales_collapsed(eps, ot_draw, ot_p, Sig_S0, Sig_s0, ot_grid,
                                          sd_prop = if (ot_joint) leaf_sig, rows = ot_rows)
      ot_draw <- od$ot; ot_p <- od$ot_p
    }
    S1 <- Sig_S0 + crossprod(if (outlier) eps / ot_draw else eps)
    Sigmai_draw <- matrix(rWishart(1, s1, solve(S1)), n, n)
    Sigma_draw <- solve(Sigmai_draw)

    # (2b) outlier scales and probabilities given Sigma
    if (outlier && !ot_collapse) {
      od <- draw_outlier_scales(eps, ot_draw, ot_p, Sigmai_draw, ot_grid, rows = ot_rows)
      ot_draw <- od$ot; ot_p <- od$ot_p
    }

    # storage: tree retention per saved draw (bart-store pattern —
    # storeState() then serialize/unserialize to realize the C++ objects
    # as a deep R copy, decoupled from the live sampler). ALSO store the
    # original response/construction data and likelihood offset needed to
    # restore the state without changing the fixed response/prior scale.
    if (irep %in% thin_set) {
      savecount <- savecount + 1
      FX_store[savecount, , ]    <- Lf + FX
      Sigma_store[savecount, , ] <- Sigma_draw
      if (lin_block) {
        LF_store[savecount, , ]   <- Lf
        A_store[savecount, , ]    <- a[-1, , drop = FALSE]
        cons_store[savecount, ]   <- a[1, ]
        mh_kap_store[savecount, ] <- mh$kap
      }
      states_nn <- vector("list", n)
      for (nn in 1:n) {
        sampler_list[[nn]]$storeState()
        states_nn[[nn]] <- list(
          schema = "nsst-bart-v3",
          state = unserialize(serialize(sampler_list[[nn]]$state, NULL)),
          original_y = as.numeric(if (lin_block) ydum[, nn] else Y[, nn]),
          offset = as.numeric(offset_cur[, nn]),
          construction = list(X = X, num_trees = num_trees,
                              dbarts_version = as.character(utils::packageVersion("dbarts")))
        )
      }
      state_store[[savecount]] <- states_nn
      if (!is.null(minnesota)) split_store[savecount, , ] <- split_cur
      if (outlier) {
        ot_store[savecount, , ] <- ot_draw
        ot_p_store[savecount, ] <- ot_p
      }
    }
    if (!quiet) setTxtProgressBar(pb, irep)
  }
  if (!quiet) close(pb)

  out <- list(FX_store = FX_store, Sigma_store = Sigma_store,
       state_store = state_store, sampler_list = sampler_list,
       train_y = Y, train_X = X, num_trees = num_trees,
       state_schema = "nsst-bart-v3",
       dbarts_version = as.character(utils::packageVersion("dbarts")),
       n = n, p = p, Ymu = Ymu, Ysd = Ysd,
       minnesota = minnesota, split_store = split_store,
       prior_metadata = prior_metadata,
       nburn = nburn, nsave = nsave, nthin = nthin)
  if (lin_block) out <- c(out, list(lin_block = TRUE, lin_prior = "mhs",
                                    LF_store = LF_store, A_store = A_store,
                                    cons_store = cons_store, mh_kap_store = mh_kap_store,
                                    leaf_c = leaf_c, leaf_sig = leaf_sig, ydum = ydum))
  if (outlier) out <- c(out, list(outlier = TRUE, ot_grid = ot_grid,
                                  ot_store = ot_store, ot_p_store = ot_p_store))
  if (ot_collapse) out <- c(out, list(ot_collapse = TRUE, ot_joint = ot_joint,
                                      ot_sd = leaf_sig))
  if (!is.null(ot_dates)) out <- c(out, list(ot_dates = ot_dates))
  out
}
