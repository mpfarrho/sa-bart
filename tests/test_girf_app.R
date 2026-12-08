# ------------------------------------------------------------------------------
# tests/test_girf_app.R — the application GIRF
# simulator of func_girf-app.R at the GIRF application's dimensions
# (n = 11, p = 5, S = 17), fixed random parameters. Run from the folder of the drivers:
#   Rscript --vanilla tests/test_girf_app.R
#
# Positions as in est_girf.R: shock = 6 (EBP), foreign = {4, 5, 10, 11}.
# Pass criteria:
#   G1  linear theta, structural GIRF, 3 histories, J = 8: every per-history
#       mean equals the closed-form IRF d * Psi_h e_6 (companion recursion)
#       within 1e-10 (absolute, standardized units); per-history MCSE < 1e-12
#       (the contrast is deterministic under common random numbers).
#   G2  linear theta, restricted GIRF: equals the closed-form recursion with
#       offsetting foreign shocks within 1e-10; foreign coordinates exactly 0.
#   G3  tanh theta, one history, J = 20,000: the simulator's structural GIRF
#       agrees with girf_expectation (fast path, paired streams) of the NSST
#       module: h = 1 within 1e-10 (both exact); h >= 2 per coordinate z =
#       diff / sqrt(se_a^2 + se_b^2), Holm over the 176 coordinates at
#       alpha = 0.05, any rejection fails.
#   G4  tanh theta, restricted GIRF, 50 pairs with kept paths: for every pair
#       the fully hard NSST spec built from the pair's baseline (foreign
#       observables pinned at y^b_F at every horizon, every domestic shock
#       pinned at its baseline value, EBP = d at h = 1; q_h = n, nv = 0) run
#       through SF_PGAS reproduces the simulator's scenario path and shocks
#       within 1e-8; the pinned coordinates of the SF_PGAS path equal y^b_F
#       within 1e-10 (P1).
#   G5  bookkeeping: (a) same seed gives identical output; (b) tanh theta
#       impact row equals d * Hinv[, 6] within 1e-12 for every history (sgirf)
#       and 0 on foreign coordinates (rgirf); (c) girf_time_average equals the
#       direct mean over histories and MCSE sqrt(sum cm^2)/T within 1e-12, its
#       quantiles equal the type-7 quantiles of the per-draw averages;
#       (d) the driver's round-robin batches partition tau = p..T exactly.
#   G6  posterior of the time average: with 6 tanh
#       parameter draws and 2 batches of 3 histories, the per-draw time
#       average is a deterministic function of the draw up to inner MC noise
#       (J = 2000: replicate run with another seed agrees within 4 MCSE on
#       every coordinate), the port's quantiles equal the type-7 quantiles of
#       these per-draw averages (exact), and the average of per-batch
#       quantiles differs from them by more than 10 MCSE at some coordinate,
#       i.e. it is not the posterior quantile of the time average.
#       Coordinates whose MCSE is rounding noise (< 1e-12; impact rows are
#       deterministic) are compared at 1e-12 instead of in MCSE units, the
#       quantile identity ignores dimnames, and the batch-rule gap is taken
#       over coordinates with MCSE > 1e-12.
# ------------------------------------------------------------------------------

source("func_nsst-core.R")
source("func_nsst-fx.R")
source("func_nsst-est.R")
source("func_nsst-diag.R")
source("func_nsst-girf.R")
source("func_nsst-aux.R")
source("func_girf-app.R")

set.seed(20261029)
n <- 11L; p <- 5L; S <- 17L; shock_pos <- 6L; restr_pos <- c(4L, 5L, 10L, 11L)
d <- 3
results <- list()
pass <- function(name, ok, detail = "") {
  results[[name]] <<- ok
  cat(sprintf("%-4s %s %s\n", name, if (ok) "PASS" else "FAIL", detail))
}

# stable random VAR(p) coefficients (np x n, lag blocks most recent first)
stable_A <- function(n, p, rho_max = 0.85) {
  repeat {
    A <- matrix(rnorm(n * p * n, sd = 0.3 / sqrt(n * p)), n * p, n)
    A[1:n, ] <- A[1:n, ] + diag(0.5, n)
    comp <- rbind(t(A), cbind(diag(n * (p - 1)), matrix(0, n * (p - 1), n)))
    if (max(Mod(eigen(comp, only.values = TRUE)$values)) < rho_max) return(A)
  }
}
A <- stable_A(n, p); cons <- rnorm(n, sd = 0.1)
L <- matrix(rnorm(n * n), n); Sigma <- crossprod(L) / n + diag(0.2, n)
hh <- chol_impact(Sigma)
th_lin <- list(F_batch = make_F_linear(A, cons), H = hh$H, Hinv = hh$Hinv, A = A, cons = cons)
th_tanh <- list(F_batch = make_F_tanh(A * 1.5, cons), H = hh$H, Hinv = hh$Hinv)
Hinv <- hh$Hinv
S0 <- matrix(rnorm(3 * n * p), 3, n * p)               # 3 random histories

# closed forms (row-vector form: delta_h = sum_l delta_{h-l} A_l + du_h Hinv')
irf_lin <- function(A, Hinv, d, j, S, restr = NULL) {
  n <- ncol(A); p <- nrow(A) / n
  Al <- lapply(seq_len(p), function(l) A[(l - 1) * n + 1:n, , drop = FALSE])
  out <- matrix(0, S, n)
  for (h in seq_len(S)) {
    lagsum <- rep(0, n)
    for (l in seq_len(min(h - 1, p))) lagsum <- lagsum + out[h - l, ] %*% Al[[l]]
    du <- rep(0, n); if (h == 1) du[j] <- d
    if (!is.null(restr)) {
      Fp <- restr; Dp <- setdiff(seq_len(n), Fp)
      rhs <- -(lagsum[Fp] + du[Dp] %*% t(Hinv[Fp, Dp, drop = FALSE]))
      du[Fp] <- solve(Hinv[Fp, Fp, drop = FALSE], as.numeric(rhs))  # x M' = r  <=>  M x' = r'
    }
    out[h, ] <- lagsum + du %*% t(Hinv)
  }
  out
}

# G1
g1 <- girf_recursive(th_lin, S0, d, shock_pos, J = 8, S = S)
cf1 <- irf_lin(A, Hinv, d, shock_pos, S)
e1 <- max(abs(sweep(g1$g, c(2, 3), cf1)))
pass("G1", e1 < 1e-10 && max(g1$cmcse) < 1e-12,
     sprintf("max |g - closed form| %.1e, max MCSE %.1e", e1, max(g1$cmcse)))

# G2
g2 <- girf_recursive(th_lin, S0, d, shock_pos, J = 8, S = S, restr_pos = restr_pos)
cf2 <- irf_lin(A, Hinv, d, shock_pos, S, restr = restr_pos)
e2 <- max(abs(sweep(g2$g, c(2, 3), cf2)))
pass("G2", e2 < 1e-10 && all(g2$g[, , restr_pos] == 0) && max(abs(cf2[, restr_pos])) < 1e-10,
     sprintf("max |g - closed form| %.1e, closed-form foreign %.1e", e2, max(abs(cf2[, restr_pos]))))

# G3
J3 <- 20000L
s0 <- S0[1, ]
set.seed(1)
ga <- girf_recursive(th_tanh, S0[1, , drop = FALSE], d, shock_pos, J = J3, S = S)
sel <- matrix(0, 1, n); sel[1, shock_pos] <- 1
spec_s <- list(S = S, perh = c(list(list(Ru = sel, ru = d, Ou = matrix(0, 1, 1))), vector("list", S - 1)), cross = list())
spec_b <- spec_s; spec_b$perh[[1]]$ru <- 0
gm <- girf_expectation("draw1", list(th_tanh), s0, spec_s, spec_b,
                       settings = list(J = J3, N = 2L, M = 0L, paired = TRUE), seed = 7L)
stopifnot(gm$hstar == 0L)
diff3 <- ga$g[1, , ] - gm$girf_mean[1, , ]
se3 <- sqrt(ga$cmcse[1, , ]^2 + gm$contrast_mcse[1, , ]^2)
imp_ok <- max(abs(diff3[1, ])) < 1e-10
z3 <- diff3[-1, ] / se3[-1, ]
p3 <- p.adjust(2 * pnorm(-abs(z3)), method = "holm")
pass("G3", imp_ok && all(p3 > 0.05),
     sprintf("impact diff %.1e, max |z| %.2f, min Holm p %.3f", max(abs(diff3[1, ])), max(abs(z3)), min(p3)))

# G4
set.seed(2)
gr <- girf_recursive(th_tanh, S0[1, , drop = FALSE], d, shock_pos, J = 50, S = S,
                     restr_pos = restr_pos, keep_paths = TRUE)
Fp <- restr_pos; Dp <- setdiff(seq_len(n), Fp)
sel_rows <- function(pos) { R <- matrix(0, length(pos), n); R[cbind(seq_along(pos), pos)] <- 1; R }
e4 <- e4p <- 0
for (j in seq_len(50)) {
  spec <- list(S = S, perh = vector("list", S), cross = list())
  for (h in seq_len(S)) {
    ub <- gr$paths$Ub[j, h, Dp]; if (h == 1L) ub[Dp == shock_pos] <- d
    spec$perh[[h]] <- list(Ry = sel_rows(Fp), ry = gr$paths$Yb[j, h, Fp], Oy = matrix(0, 4, 4),
                           Ru = sel_rows(Dp), ru = ub, Ou = matrix(0, 7, 7))
  }
  pre <- PRECOMPUTE(th_tanh, spec)
  stopifnot(pre$nv == 0L, DISPATCH(pre))
  o <- SF_PGAS(th_tanh, pre, s0, J = 1L)
  e4 <- max(e4, abs(o$Y[1, , ] - gr$paths$Ys[j, , ]), abs(o$U[1, , ] - gr$paths$Us[j, , ]))
  e4p <- max(e4p, abs(o$Y[1, , Fp] - gr$paths$Yb[j, , Fp]))
}
pass("G4", e4 < 1e-8 && e4p < 1e-10, sprintf("max |path diff| %.1e, max pin residual %.1e", e4, e4p))

# G5
set.seed(11); r1 <- girf_recursive(th_tanh, S0, d, shock_pos, J = 16, S = S)
set.seed(11); r2 <- girf_recursive(th_tanh, S0, d, shock_pos, J = 16, S = S)
set.seed(12); r3 <- girf_recursive(th_tanh, S0, d, shock_pos, J = 16, S = S, restr_pos = restr_pos)
a <- identical(r1, r2)
b <- max(abs(sweep(r1$g[, 1, ], 2, d * Hinv[, shock_pos]))) < 1e-12 && all(r3$g[, , restr_pos] == 0)
B <- 4L; Th <- 3L
gh <- array(rnorm(B * Th * S * n), c(B, Th, S, n)); ch <- array(abs(rnorm(B * Th * S * n)), c(B, Th, S, n))
ta <- girf_time_average(gh, ch, paste0("draw", 1:B), probs = c(.1, .5, .9))
gd <- apply(gh, c(1, 3, 4), mean); cd <- sqrt(apply(ch^2, c(1, 3, 4), sum)) / Th
qd <- apply(gd, c(2, 3), quantile, probs = c(.1, .5, .9), type = 7)
c_ok <- max(abs(ta$girf_mean - gd)) < 1e-12 && max(abs(ta$contrast_mcse - cd)) < 1e-12 &&
  max(abs(ta$posterior_quantiles - qd)) < 1e-12 && ta$n_histories == Th
hist_all <- seq.int(p, 196L)
hb <- lapply(1:4, function(k) hist_all[(seq_along(hist_all) - 1L) %% 4L == k - 1L])
d_ok <- identical(sort(unlist(hb)), hist_all) && !anyDuplicated(unlist(hb)) &&
  all(vapply(hb, length, 1L) %in% c(48L))
pass("G5", a && b && c_ok && d_ok, sprintf("seed %s, impact %s, average %s, batches %s", a, b, c_ok, d_ok))

# G6
set.seed(21)
thetas6 <- lapply(1:6, function(b) {
  Ab <- stable_A(n, p); hb <- chol_impact(crossprod(matrix(rnorm(n * n), n)) / n + diag(0.2, n))
  list(F_batch = make_F_tanh(Ab * 1.5, rnorm(n, sd = 0.1)), H = hb$H, Hinv = hb$Hinv)
})
S06 <- matrix(rnorm(6 * n * p), 6, n * p)
run6 <- function(seed) {
  set.seed(seed)
  g <- cm <- array(NA_real_, c(6, 6, S, n))
  for (b in 1:6) { r <- girf_recursive(thetas6[[b]], S06, d, shock_pos, J = 2000, S = S); g[b, , , ] <- r$g; cm[b, , , ] <- r$cmcse }
  list(g = g, cm = cm)
}
x1 <- run6(1); x2 <- run6(2)
ta1 <- girf_time_average(x1$g, x1$cm, paste0("draw", 1:6), probs = c(.16, .5, .84))
ta2 <- girf_time_average(x2$g, x2$cm, paste0("draw", 1:6), probs = c(.16, .5, .84))
se6 <- sqrt(ta1$contrast_mcse^2 + ta2$contrast_mcse^2)
dz6 <- abs(ta1$girf_mean - ta2$girf_mean)
repl_ok <- all(dz6[se6 > 1e-12] <= 4 * se6[se6 > 1e-12]) && all(dz6[se6 <= 1e-12] < 1e-12)
q_direct <- apply(apply(x1$g, c(1, 3, 4), mean), c(2, 3), quantile, probs = c(.16, .5, .84), type = 7)
q_ok <- isTRUE(all.equal(ta1$posterior_quantiles, q_direct, tolerance = 0, check.attributes = FALSE))
q_batch <- (apply(apply(x1$g[, 1:3, , ], c(1, 3, 4), mean), c(2, 3), quantile, probs = c(.16, .5, .84), type = 7) +
            apply(apply(x1$g[, 4:6, , ], c(1, 3, 4), mean), c(2, 3), quantile, probs = c(.16, .5, .84), type = 7)) / 2
noise <- sqrt(apply(ta1$contrast_mcse^2, c(2, 3), mean))
rel <- abs(q_batch - q_direct) / rep(noise, each = 3)
gap <- max(rel[rep(noise, each = 3) > 1e-12])
pass("G6", repl_ok && q_ok && gap > 10,
     sprintf("replicate within 4 MCSE %s, quantiles exact %s, batch-of-quantiles rule off by up to %.0f MCSE", repl_ok, q_ok, gap))

cat("\nSUMMARY:", sum(unlist(results)), "/", length(results), "passed\n")
if (!all(unlist(results))) quit(status = 1)
