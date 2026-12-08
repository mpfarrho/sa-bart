# Appendix figure: comparison of the closed-form solution (Appendix A.1) with
# Algorithms 1 and 2 in a four-variable linear VAR(1) over H = 8 horizons.
#
# A synthetic sample of length T = 200 is drawn from a stationary linear VAR(1)
# with intercept, and S_post posterior draws of the VAR parameters are sampled
# from a conjugate Normal-Inverse-Wishart posterior. Two observable
# soft-restriction scenarios are evaluated:
#   (1) multi-horizon: variable 1 restricted at horizons h = 1, ..., 8;
#   (2) late-horizon:  variable 1 restricted at horizons h = 6, 7, 8.
#
# For each scenario we compare:
#   - the posterior predictive scenario forecast (exact Gaussian mixture across
#     parameter draws vs. Algorithm 1, ten paths per parameter draw pooled),
#   - the dynamic effect relative to the unconditional forecast (exact per-draw
#     mean difference vs. Algorithm 2 with J paths per parameter draw), and
#   - the posterior-averaged KL divergence (exact vs. Algorithm 1 estimate).
#
# Writes the data of the figure (example_linear.csv: quantiles by scenario, quantity, method, variable and
# horizon, with the exact unconditional forecast and the restricted values) and the KL divergences
# (example_linear_kl.csv); the figure is drawn from the first file by the output script.
# Run from the folder of this script:
#   Rscript fig_linear_check.R [output directory, default outputs/source]
suppressPackageStartupMessages(library(parallel))

source("func_nsst-core.R")
source("func_nsst-fx.R")
source("func_nsst-est.R")
source("func_nsst-diag.R")
source("func_nsst-girf.R")
source("func_nsst-aux.R")

a <- commandArgs(trailingOnly = TRUE)
out <- if (length(a) > 0) a[1] else "outputs/source"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Synthetic 4-variable VAR(1) and conjugate NIW posterior --------------
set.seed(20261205)
n <- 4L; p <- 1L; H <- 8L; T_obs <- 200L
S_post <- 400L
V_part <- 256L; L_rep <- 25L; J_girf <- 200L; J0_girf <- 4000L
cores <- min(6L, max(1L, detectCores() - 1L))

A_true <- matrix(c(
   0.65, -0.15,  0.10,  0.00,
   0.25,  0.55, -0.10,  0.10,
  -0.20,  0.15,  0.50, -0.10,
   0.15, -0.10,  0.15,  0.45
), n, n, byrow = TRUE)
Sig_true <- matrix(c(
   1.00,  0.40, -0.35,  0.25,
   0.40,  1.00, -0.20,  0.30,
  -0.35, -0.20,  1.00, -0.25,
   0.25,  0.30, -0.25,  1.00
), n, n, byrow = TRUE)
L_true <- t(chol(Sig_true))

Y_sim <- matrix(0, T_obs + 50L, n)
for (t in 2:(T_obs + 50L)) {
  Y_sim[t, ] <- as.numeric(A_true %*% Y_sim[t - 1L, ] + L_true %*% rnorm(n))
}
Y_dat <- Y_sim[51:(T_obs + 50L), , drop = FALSE]

# Flat-prior conjugate NIW posterior for Y_t = c + A Y_{t-1} + e_t
Y_lhs <- Y_dat[2:T_obs, , drop = FALSE]
X_rhs <- cbind(Y_dat[1:(T_obs - 1L), , drop = FALSE], 1) # [y_{t-1}', 1]
k_reg <- ncol(X_rhs)
T_eff <- nrow(Y_lhs)
XtX_inv <- solve(crossprod(X_rhs))
B_hat <- XtX_inv %*% crossprod(X_rhs, Y_lhs)              # (n + 1) x n
E_hat <- Y_lhs - X_rhs %*% B_hat
S_sse <- crossprod(E_hat)
df_post <- T_eff - k_reg                                  # Wishart df for Sigma^{-1}

# Draw S_post parameters (Sigma ~ IW(S_sse, df_post), vec(B)|Sigma ~ N(vec(B_hat), Sigma kron XtX_inv))
chol_XtX_inv <- chol(XtX_inv)
chol_S_inv <- chol(solve(S_sse))
thetas <- vector("list", S_post)
for (s in seq_len(S_post)) {
  Z_w <- matrix(rnorm(df_post * n), df_post, n) %*% chol_S_inv
  Sig_inv <- crossprod(Z_w)
  Sig_s <- solve(Sig_inv)
  Sig_s <- 0.5 * (Sig_s + t(Sig_s))
  chol_Sig <- chol(Sig_s)
  B_s <- B_hat + t(chol_XtX_inv) %*% matrix(rnorm(k_reg * n), k_reg, n) %*% chol_Sig
  A_s <- B_s[1:n, , drop = FALSE]                         # (n*p) x n for make_F_linear
  c_s <- as.numeric(B_s[n + 1L, ])
  imp_s <- chol_impact(Sig_s)
  thetas[[s]] <- c(list(F_batch = make_F_linear(A_s, c_s), A = A_s, c = c_s, Sigma = Sig_s), imp_s)
}

s0 <- rep(0, n)                                           # forecast origin at steady state

# ---- 2. Scenarios (observable soft restrictions on variable 1) ---------------
Ry1 <- matrix(c(1, 0, 0, 0), 1, n)
r_val <- 2.0
om_val <- matrix(0.25, 1, 1)

make_spec <- function(horizons) {
  sp <- list(S = H, perh = vector("list", H), cross = list())
  for (h in horizons) sp$perh[[h]] <- list(Ry = Ry1, ry = r_val, Oy = om_val)
  sp
}
specs <- list(
  multi = make_spec(1:H),
  late  = make_spec(6:H)
)
spec_unc <- list(S = H, perh = vector("list", H), cross = list())

# ---- 3. Exact closed form (Appendix A.1) -------------------------------------
blk <- function(h) ((h - 1L) * n + 1L):(h * n)

closed_form_draw <- function(th, spec) {
  # y_h = c + A' y_{h-1} + Hinv u_h  (note make_F_linear uses x %*% A + c)
  At <- t(th$A)
  b <- numeric(n * H)
  M <- matrix(0, n * H, n * H)
  y_prev <- s0
  for (h in seq_len(H)) {
    yh <- th$c + as.numeric(At %*% y_prev)
    b[blk(h)] <- yh
    y_prev <- yh
    P_pow <- th$Hinv
    for (j in h:1L) {
      M[blk(h), blk(j)] <- P_pow
      if (j > 1L) P_pow <- At %*% P_pow
    }
  }
  K <- matrix(0, 0, n * H); k0 <- r <- numeric(0); Om <- matrix(0, 0, 0)
  addO <- function(O, B) {
    q0 <- nrow(O); q1 <- nrow(B); X <- matrix(0, q0 + q1, q0 + q1)
    if (q0) X[1:q0, 1:q0] <- O; if (q1) X[q0 + 1:q1, q0 + 1:q1] <- B; X
  }
  for (h in seq_len(H)) {
    ph <- spec$perh[[h]]
    if (!is.null(ph$Ry)) {
      K <- rbind(K, ph$Ry %*% M[blk(h), , drop = FALSE])
      k0 <- c(k0, as.numeric(ph$Ry %*% b[blk(h)]))
      r <- c(r, ph$ry)
      Om <- addO(Om, as.matrix(ph$Oy))
    }
  }
  KK <- K %*% t(K)
  P <- t(K) %*% solve(KK)
  Eu <- as.numeric(P %*% (r - k0))
  Cu <- diag(n * H) - P %*% K + P %*% Om %*% t(P)
  Ey <- b + as.numeric(M %*% Eu)
  Cy <- M %*% Cu %*% t(M)
  KL <- 0.5 * (sum(diag(solve(KK, Om))) + sum((r - k0) * solve(KK, r - k0)) -
               length(r) + as.numeric(determinant(KK)$modulus) - as.numeric(determinant(Om)$modulus))
  list(
    Ey = matrix(Ey, H, n, byrow = TRUE),
    Sy = matrix(sqrt(pmax(diag(Cy), 0)), H, n, byrow = TRUE),
    b  = matrix(b, H, n, byrow = TRUE),
    girf = matrix(Ey - b, H, n, byrow = TRUE),
    KL = KL
  )
}

mix_quantile <- function(mu, sd, probs) {
  lo <- min(mu - 6 * sd); hi <- max(mu + 6 * sd)
  vapply(probs, function(pr) {
    uniroot(function(x) mean(pnorm(x, mu, sd)) - pr, c(lo, hi), tol = 1e-8)$root
  }, numeric(1))
}

# ---- 4. Run closed form and Algorithms 1 & 2 ---------------------------------
probs <- c(0.16, 0.25, 0.50, 0.75, 0.84)
qnames <- c("q16", "q25", "q50", "q75", "q84")
rows_df <- list(); kl_rows <- list()

t_start <- Sys.time()
for (nm in names(specs)) {
  sp <- specs[[nm]]
  cat(sprintf("Running scenario '%s' (S_post = %d, V = %d, L = %d, J_girf = %d)...\n",
              nm, S_post, V_part, L_rep, J_girf))

  # Closed form across posterior draws
  cf_list <- lapply(thetas, closed_form_draw, spec = sp)
  Ey_cf   <- array(unlist(lapply(cf_list, `[[`, "Ey")),   c(H, n, S_post))
  Sy_cf   <- array(unlist(lapply(cf_list, `[[`, "Sy")),   c(H, n, S_post))
  girf_cf <- array(unlist(lapply(cf_list, `[[`, "girf")), c(H, n, S_post))
  KL_cf   <- mean(vapply(cf_list, `[[`, numeric(1), "KL"))

  # Algorithm 1 (1 path per posterior draw) and Algorithm 2 (J_girf paths per draw)
  # Run in parallel across posterior draws
  alg_res <- mclapply(seq_len(S_post), function(s) {
    set.seed(10000L * match(nm, names(specs)) + s)
    th <- thetas[[s]]
    pre <- PRECOMPUTE(th, sp)
    o <- SF_PGAS(th, pre, s0, N = V_part, M = L_rep, J = J_girf)
    # First path = single draw from Algorithm 1 for scenario forecast & KL
    y1 <- o$Y[1, , ]
    z1 <- o$Z[1, , drop = FALSE]
    lz1 <- o$logZ[1]
    # Also retain 10 paths per draw for pooled scenario-forecast check
    y_pool <- o$Y[seq_len(min(10L, J_girf)), , , drop = FALSE]
    # Unconditional baseline paths for Algorithm 2 (J0_girf paths, fast forward simulation)
    pre0 <- PRECOMPUTE(th, spec_unc)
    o0 <- SF_PGAS(th, pre0, s0, N = V_part, M = L_rep, J = J0_girf)
    g_mean <- apply(o$Y, c(2, 3), mean) - apply(o0$Y, c(2, 3), mean)
    list(y1 = y1, y_pool = y_pool, z1 = z1, lz1 = lz1, g_mean = g_mean, nu = pre$nu)
  }, mc.cores = cores)
  for (x in alg_res) if (inherits(x, "try-error")) stop(x)

  Y_alg    <- array(unlist(lapply(alg_res, `[[`, "y1")),     c(H, n, S_post))
  Y_pool   <- do.call(rbind, lapply(alg_res, function(x) matrix(aperm(x$y_pool, c(1, 2, 3)), dim(x$y_pool)[1], H * n)))
  girf_alg <- array(unlist(lapply(alg_res, `[[`, "g_mean")), c(H, n, S_post))
  Z_alg    <- do.call(rbind, lapply(alg_res, `[[`, "z1"))
  logZ_alg <- vapply(alg_res, `[[`, numeric(1), "lz1")
  KL_obj   <- KL_PLAUSIBILITY(Z_alg, logZ_alg, alg_res[[1]]$nu)
  KL_alg   <- KL_obj$KL

  cat(sprintf("  KL divergence (%s): closed form = %.3f, Algorithm 1 = %.3f (SE %.3f)\n",
              nm, KL_cf, KL_alg, KL_obj$se))
  kl_rows[[nm]] <- data.frame(scenario = nm, closed = KL_cf, alg = KL_alg, alg_se = KL_obj$se)

  # Collect quantiles for forecast and dynamic effect
  for (v in seq_len(n)) {
    for (h in seq_len(H)) {
      # Forecast: closed form (exact Gaussian mixture) vs Algorithm 1 (10 paths/draw pooled)
      q_fc_cf   <- mix_quantile(Ey_cf[h, v, ], Sy_cf[h, v, ], probs)
      q_fc_alg  <- as.numeric(quantile(Y_pool[, (v - 1L) * H + h], probs, names = FALSE))
      q_fc_alg1 <- as.numeric(quantile(Y_alg[h, v, ], probs, names = FALSE))
      # Dynamic effect: closed form vs Algorithm 2
      q_g_cf   <- as.numeric(quantile(girf_cf[h, v, ], probs, names = FALSE))
      q_g_alg  <- as.numeric(quantile(girf_alg[h, v, ], probs, names = FALSE))

      add_row <- function(kind, method, qv) {
        d <- data.frame(scenario = nm, kind = kind, method = method, var = v, h = h)
        for (k in seq_along(qnames)) d[[qnames[k]]] <- qv[k]
        d
      }
      rows_df[[length(rows_df) + 1L]] <- add_row("forecast", "closed", q_fc_cf)
      rows_df[[length(rows_df) + 1L]] <- add_row("forecast", "alg",    q_fc_alg)
      rows_df[[length(rows_df) + 1L]] <- add_row("forecast", "alg1",   q_fc_alg1)
      rows_df[[length(rows_df) + 1L]] <- add_row("girf",     "closed", q_g_cf)
      rows_df[[length(rows_df) + 1L]] <- add_row("girf",     "alg",    q_g_alg)
    }
  }
}
cat(sprintf("Done in %.1f sec.\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))

df <- do.call(rbind, rows_df)
df <- df[df$method != "alg1", ]

# largest absolute differences between the closed form and the algorithms
for (nm in names(specs)) for (kd in c("forecast", "girf")) {
  cf <- df[df$scenario == nm & df$kind == kd & df$method == "closed", ]; al <- df[df$scenario == nm & df$kind == kd & df$method == "alg", ]
  cat(sprintf("Max |diff| (%s, %s): median = %.3f, 68%% edges = %.3f\n", nm, kd,
              max(abs(cf$q50 - al$q50)), max(abs(c(cf$q16 - al$q16, cf$q84 - al$q84)))))
}

# ---- 5. Exact unconditional (baseline) forecast quantiles --------------------
unc_list <- lapply(thetas, function(th) {
  At <- t(th$A); b <- numeric(n * H); M <- matrix(0, n * H, n * H); y_prev <- s0
  for (h in seq_len(H)) {
    yh <- th$c + as.numeric(At %*% y_prev); b[blk(h)] <- yh; y_prev <- yh
    P_pow <- th$Hinv
    for (j in h:1L) { M[blk(h), blk(j)] <- P_pow; if (j > 1L) P_pow <- At %*% P_pow }
  }
  Cy <- M %*% t(M)
  list(Ey = matrix(b, H, n, byrow = TRUE), Sy = matrix(sqrt(pmax(diag(Cy), 0)), H, n, byrow = TRUE))
})
Ey_unc <- array(unlist(lapply(unc_list, `[[`, "Ey")), c(H, n, S_post))
Sy_unc <- array(unlist(lapply(unc_list, `[[`, "Sy")), c(H, n, S_post))
unc_df <- do.call(rbind, lapply(names(specs), function(nm) do.call(rbind, lapply(seq_len(n), function(v)
  do.call(rbind, lapply(seq_len(H), function(h) { qu <- mix_quantile(Ey_unc[h, v, ], Sy_unc[h, v, ], probs)
    data.frame(scenario = nm, kind = "forecast", method = "unconditional", var = v, h = h,
               q16 = qu[1], q25 = qu[2], q50 = qu[3], q75 = qu[4], q84 = qu[5]) }))))))

# restricted values of variable 1 at the restricted horizons
restr <- do.call(rbind, lapply(names(specs), function(nm)
  data.frame(scenario = nm, kind = "forecast", method = "restriction", var = 1L, h = which(lengths(specs[[nm]]$perh) > 0),
             q16 = NA, q25 = NA, q50 = r_val, q75 = NA, q84 = NA)))

write.csv(rbind(df, unc_df, restr), file.path(out, "example_linear.csv"), row.names = FALSE)
write.csv(do.call(rbind, kl_rows), file.path(out, "example_linear_kl.csv"), row.names = FALSE)
message("Saved ", file.path(out, "example_linear.csv"))
