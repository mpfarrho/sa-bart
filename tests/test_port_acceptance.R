# ------------------------------------------------------------------------------
# tests/test_port_acceptance.R — fixed-theta acceptance of
# est_cf.R's scenario machinery at the DFA/NFCI application's dimensions
# (n = 23, p = 5, S = 12) with the production sampler settings (N = 256,
# M = 25). Synthetic theta only (random linear, and tanh with the same
# coefficients); nothing is estimated on the application data. Run from
# the folder of the drivers:
#   Rscript --vanilla tests/test_port_acceptance.R
#
# The GIRF application (n = 11, p = 5, S = 17) is covered by
# tests/test_girf_app.R G1-G4 (linear closed forms, agreement with
# girf_expectation, P1 on the hard restricted construction).
#
# Reference: an independent linear closed form, sharing only F_batch and Hinv
# with the NSST core. With u = (u_1, ..., u_S) ~ N(0, I) the path is
# y = b + M u (b and M by forward recursion through F_batch, any p); the
# restrictions in canonical order are z = K u + k0 (observable rows R_h y_h,
# shock rows R_h u_h). The tilt replaces the law of z by nu = N(r, Omega) and
# keeps u | z, so with P = K'(KK')^-1:
#   E u = P (r - k0),  Cov u = I - P K + P Omega P',  y = b + M u,
# the model's own law of z is N(k0, KK') (exact log p_z, exact KL(nu || p_z)).
#
# Scenarios as est_cf.R builds them (ordering macro | EBP | FEDFUNDS |
# financial; shock rows Ru with Ou = I for held groups): DFA adverse pattern
# from scen_mat (CPI, UNRATE, GS10 over 12 quarters), stand-in values
# N(0, 1) in standardized units, Omega = 0.6 I (stand-in for the AR(5)
# variances); NFCI pin NFCI_1 = 1.7 hard (Omega = 0), rf and st (macro and
# policy shocks held).
#
# Rule: per coordinate |z| against Monte Carlo error,
# Holm at familywise alpha = 0.05 within each item; any Holm rejection fails.
# Coordinates whose closed-form variance is below 1e-12 are deterministic and
# compared exactly instead. Pass criteria:
#   A1  linear theta, DFA narratives rf, mac, nopol, nocred (SMC route; the
#       dispatcher must not choose the fast path), J = 1500 each: means and
#       variances of every y_h,i and u_h,i against the closed form,
#       z_mean = (mean - mu) / (sd / sqrt(J)),
#       z_var  = (var - sigma^2) / (sigma^2 sqrt(2 / (J - 1))),
#       one Holm family over all coordinates of the four narratives.
#   A2  linear theta, NFCI rf and st (fast path), J = 4000 each:
#       (a) P1: NFCI_1 equals 1.7 on every draw within 1e-12;
#       (b) means and variances of y and u against the closed form (Holm, one
#           family over both scenarios);
#       (c) girf_expectation (J = 4000, paired, as est_cf.R calls it) against
#           the closed-form expected response (tilted minus unconditional
#           mean): z = (g - cf) / contrast_mcse, Holm; exact coordinates
#           (pinned, or contrast_mcse < 1e-12: deterministic given z under
#           the Rao-Blackwellised estimator) within 1e-10;
#       (d) fast-path logZ equals the closed-form log p_z(z) within 1e-8 on
#           every draw (validates the reference used in A4).
#   A3  tanh theta, NFCI rf and st: fast path (J = 4000) = forced SMC route
#       (use_dispatch = FALSE, J = 1500): two-sample z on the means of every
#       non-pinned y_h,i and u_h,i, one Holm family; NFCI_1 = 1.7 within
#       1e-12 on every draw of both routes.
#   A4  descriptive, no pass criterion (KL bias under SMC):
#       per DFA narrative from the A1 draws, d = log Zhat - log p_z(z):
#       mean, variance, predicted KL bias var/2, and KL_PLAUSIBILITY against
#       the exact KL. At synthetic theta only; the application value needs
#       the fitted draws.
#       The canonical-order precondition compares unnamed values (identical).
# ------------------------------------------------------------------------------

source("func_nsst-core.R")
source("func_nsst-fx.R")
source("func_nsst-est.R")
source("func_nsst-diag.R")
source("func_nsst-girf.R")
source("func_nsst-aux.R")

source("func_data.R"); invisible(list2env(data_cf(), environment()))   # variable names, scen_mat
var_orig <- colnames(Yraw)
FIN_BLOCK <- c("MR", "GS1", "GS10", "EBP", "NFCI", "EXUSUKx", "SP500")
groups <- list(macro = setdiff(var_orig, c(FIN_BLOCK, "FEDFUNDS")), credit = "EBP",
               policy = "FEDFUNDS", financial = setdiff(intersect(var_orig, FIN_BLOCK), "EBP"))
var_ord <- unlist(groups, use.names = FALSE)           # est_cf.R order
G <- lapply(groups, match, table = var_ord)
n <- length(var_ord); p <- 5L; S <- 12L; N <- 256L; M <- 25L
CORES <- 4L
blk <- function(h) ((h - 1) * n + 1):(h * n)

set.seed(20261030)
A <- matrix(rnorm(n * p * n, sd = 0.03), n * p, n)
cvec <- rnorm(n, sd = 0.1)
L <- matrix(rnorm(n * n, sd = 0.3), n)
imp <- chol_impact(crossprod(L) + diag(n))
th_lin <- c(list(F_batch = make_F_linear(A, cvec)), imp)
th_tanh <- c(list(F_batch = make_F_tanh(A, cvec)), imp)
s0 <- rnorm(n * p)
target <- 1.7; iN <- match("NFCI", var_ord)
adv <- scen_mat["adverse", 1:S, ]
r_dfa <- matrix(rnorm(S * ncol(adv)), S, dimnames = list(NULL, colnames(adv)))

unit_rows <- function(pos) { R <- matrix(0, length(pos), n); R[cbind(seq_along(pos), pos)] <- 1; R }
held_rows <- function(pos) list(Ru = unit_rows(pos), ru = rep(0, length(pos)), Ou = diag(length(pos)))
spec_dfa <- function(held) {
  sp <- list(S = S, perh = vector("list", S), cross = list())
  for (h in 1:S) {
    v <- colnames(adv)[!is.na(adv[h, ])]
    sp$perh[[h]] <- c(if (length(held)) held_rows(sort(held)) else list(),
                      list(Ry = unit_rows(match(v, var_ord)), ry = r_dfa[h, v],
                           Oy = diag(0.6, length(v))))
  }
  sp
}
spec_nfci <- function(structural) {
  sp <- list(S = S, perh = vector("list", S), cross = list())
  sp$perh[[1]] <- list(Ry = unit_rows(iN), ry = target, Oy = matrix(0, 1, 1))
  if (structural) sp$perh[[1]] <- c(sp$perh[[1]], held_rows(c(G$macro, G$policy)))
  sp
}
spec_unc <- list(S = S, perh = vector("list", S), cross = list())
narr <- list(rf = integer(0), mac = unlist(G[c("credit", "policy", "financial")]),
             nopol = G$policy, nocred = G$credit)

# ---- independent closed form --------------------------------------------------
ypath <- function(theta, U) {                          # U: S x n shocks -> stacked y
  st <- s0; y <- numeric(n * S)
  for (h in 1:S) {
    yh <- as.numeric(theta$F_batch(matrix(st, 1))) + as.numeric(theta$Hinv %*% U[h, ])
    y[blk(h)] <- yh
    st <- c(yh, st)[seq_len(n * p)]
  }
  y
}
b_lin <- ypath(th_lin, matrix(0, S, n))
M_lin <- vapply(seq_len(n * S), function(j) {
  e <- numeric(n * S); e[j] <- 1
  ypath(th_lin, matrix(e, S, n, byrow = TRUE)) - b_lin
}, numeric(n * S))
closed_form <- function(spec) {
  K <- matrix(0, 0, n * S); k0 <- r <- numeric(0); Om <- matrix(0, 0, 0)
  addO <- function(O, B) { q0 <- nrow(O); q1 <- nrow(B); X <- matrix(0, q0 + q1, q0 + q1)
    if (q0) X[1:q0, 1:q0] <- O; if (q1) X[q0 + 1:q1, q0 + 1:q1] <- B; X }
  for (h in 1:S) {                                     # canonical: per horizon obs, then shock rows
    ph <- spec$perh[[h]]
    if (!is.null(ph$Ry)) { K <- rbind(K, ph$Ry %*% M_lin[blk(h), ]); k0 <- c(k0, ph$Ry %*% b_lin[blk(h)])
      r <- c(r, ph$ry); Om <- addO(Om, as.matrix(ph$Oy)) }
    if (!is.null(ph$Ru)) { Ku <- matrix(0, nrow(ph$Ru), n * S); Ku[, blk(h)] <- ph$Ru
      K <- rbind(K, Ku); k0 <- c(k0, rep(0, nrow(ph$Ru))); r <- c(r, ph$ru); Om <- addO(Om, as.matrix(ph$Ou)) }
  }
  if (!nrow(K)) return(list(Ey = b_lin, Cy = M_lin %*% t(M_lin), Eu = numeric(n * S), Cu = diag(n * S)))
  KK <- K %*% t(K); P <- t(K) %*% solve(KK)
  Eu <- as.numeric(P %*% (r - k0)); Cu <- diag(n * S) - P %*% K + P %*% Om %*% t(P)
  logpz <- function(Z) { ch <- chol(KK); W <- backsolve(ch, t(sweep(Z, 2, k0)), transpose = TRUE)
    -0.5 * colSums(W^2) - sum(log(diag(ch))) - 0.5 * length(k0) * log(2 * pi) }
  KL <- if (all(diag(Om) > 0)) 0.5 * (sum(diag(solve(KK, Om))) + sum((r - k0) * solve(KK, r - k0)) -
          length(r) + as.numeric(determinant(KK)$modulus) - as.numeric(determinant(Om)$modulus)) else NA
  list(Ey = b_lin + as.numeric(M_lin %*% Eu), Cy = M_lin %*% Cu %*% t(M_lin), Eu = Eu, Cu = Cu,
       r = r, logpz = logpz, KL = KL)
}
stack <- function(Y) matrix(aperm(Y, c(1, 3, 2)), dim(Y)[1])   # J x S x n -> J x (n*S), h-major
holm_fail <- function(z) p.adjust(2 * pnorm(-abs(z)), "holm") < 0.05
moments_z <- function(X, mu, sig2, var_test = TRUE) {  # X: J x k draws
  J <- nrow(X); det <- sig2 < 1e-12 * max(sig2)
  zm <- (colMeans(X) - mu) / (apply(X, 2, sd) / sqrt(J))
  zv <- (apply(X, 2, var) - sig2) / (sig2 * sqrt(2 / (J - 1)))
  list(z = c(zm[!det], if (var_test) zv[!det]),
       det_err = if (any(det)) max(abs(sweep(X[, det, drop = FALSE], 2, mu[det]))) else 0)
}
ok <- logical(0)
say <- function(id, pass, txt) cat(sprintf("%-3s %s  %s\n", id, txt, if (pass) "PASS" else "FAIL"))
zsum <- function(z) sprintf("%d coords, max |z| %.2f, sd(z) %.3f, Holm rejections %d",
                            length(z), max(abs(z)), sd(z), sum(holm_fail(z)))

# ---- A1: DFA narratives, SMC route vs closed form ------------------------------
t0 <- Sys.time()
a1 <- parallel::mclapply(seq_along(narr), function(k) {
  set.seed(1000 + k)
  sp <- spec_dfa(narr[[k]]); pre <- PRECOMPUTE(th_lin, sp); cf <- closed_form(sp)
  stopifnot(identical(unname(cf$r), pre$nu$r))       # canonical order matches
  o <- SF_PGAS(th_lin, pre, s0, N = N, M = M, J = 1500L)
  list(fast = o$fast, zy = moments_z(stack(o$Y), cf$Ey, diag(cf$Cy)),
       zu = moments_z(stack(o$U), cf$Eu, diag(cf$Cu)),
       d = o$logZ - cf$logpz(o$Z), KLhat = KL_PLAUSIBILITY(o$Z, o$logZ, pre$nu),
       KL = cf$KL, q = pre$q)
}, mc.cores = CORES)
for (x in a1) if (inherits(x, "try-error")) stop(x)
names(a1) <- names(narr)
z1 <- unlist(lapply(a1, function(x) c(x$zy$z, x$zu$z)))
ok["A1"] <- !any(vapply(a1, `[[`, logical(1), "fast")) && !any(holm_fail(z1))
say("A1", ok["A1"], sprintf("DFA SMC vs closed form (%s): %s", paste(names(narr), collapse = "/"), zsum(z1)))
cat(sprintf("    (%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- A2: NFCI pin, fast path, linear --------------------------------------------
a2 <- lapply(c(rf = FALSE, st = TRUE), function(structural) {
  set.seed(2000 + structural)
  sp <- spec_nfci(structural); pre <- PRECOMPUTE(th_lin, sp); cf <- closed_form(sp)
  o <- SF_PGAS(th_lin, pre, s0, N = N, M = M, J = 4000L)
  g <- girf_expectation("d1", list(th_lin), s0, sp, spec_unc,
                        settings = list(J = 4000L, N = N, M = M, paired = TRUE),
                        seed = 3000L + structural)
  cf0 <- closed_form(spec_unc)
  gcf <- matrix(cf$Ey - cf0$Ey, S, n, byrow = TRUE)
  gm <- g$girf_mean[1, , ]; se <- g$contrast_mcse[1, , ]
  ex <- g$exact | se < 1e-12                           # pinned, or deterministic given z (RB at h = 1)
  list(fast = o$fast, p1 = max(abs(o$Y[, 1, iN] - target)),
       zy = moments_z(stack(o$Y), cf$Ey, diag(cf$Cy)), zu = moments_z(stack(o$U), cf$Eu, diag(cf$Cu)),
       zg = ((gm - gcf) / se)[!ex], gex = if (any(ex)) max(abs(gm - gcf)[ex]) else 0,
       lz = max(abs(o$logZ - cf$logpz(o$Z))))
})
p1 <- max(sapply(a2, `[[`, "p1")); z2b <- unlist(lapply(a2, function(x) c(x$zy$z, x$zu$z)))
z2c <- unlist(lapply(a2, `[[`, "zg")); gex <- max(sapply(a2, `[[`, "gex")); lz <- max(sapply(a2, `[[`, "lz"))
det2 <- max(sapply(a2, function(x) max(x$zy$det_err, x$zu$det_err)))
ok["A2a"] <- all(sapply(a2, `[[`, "fast")) && p1 <= 1e-12
say("A2a", ok["A2a"], sprintf("NFCI pin exact (P1), fast path: max |NFCI_1 - 1.7| %.1e", p1))
ok["A2b"] <- !any(holm_fail(z2b)) && det2 <= 1e-10
say("A2b", ok["A2b"], sprintf("NFCI rf/st vs closed form: %s; deterministic coords %.1e", zsum(z2b), det2))
ok["A2c"] <- !any(holm_fail(z2c)) && gex <= 1e-10
say("A2c", ok["A2c"], sprintf("girf_expectation vs closed-form response: %s; exact coords %.1e", zsum(z2c), gex))
ok["A2d"] <- lz <= 1e-8
say("A2d", ok["A2d"], sprintf("fast-path logZ = closed-form log p_z: max diff %.1e", lz))

# ---- A3: fast path = SMC, tanh ---------------------------------------------------
t0 <- Sys.time()
a3 <- parallel::mclapply(list(c(FALSE, FALSE), c(FALSE, TRUE), c(TRUE, FALSE), c(TRUE, TRUE)), function(a) {
  structural <- a[1]; smc <- a[2]
  set.seed(4000 + 2 * structural + smc)
  pre <- PRECOMPUTE(th_tanh, spec_nfci(structural))
  o <- SF_PGAS(th_tanh, pre, s0, N = N, M = M, J = if (smc) 1500L else 4000L, use_dispatch = !smc)
  list(fast = o$fast, X = cbind(stack(o$Y), stack(o$U)), p1 = max(abs(o$Y[, 1, iN] - target)))
}, mc.cores = CORES)
for (x in a3) if (inherits(x, "try-error")) stop(x)
two_z <- function(a, b) {
  va <- apply(a$X, 2, var) / nrow(a$X); vb <- apply(b$X, 2, var) / nrow(b$X)
  keep <- (va + vb) > 1e-24
  ((colMeans(a$X) - colMeans(b$X)) / sqrt(va + vb))[keep]
}
z3 <- c(two_z(a3[[1]], a3[[2]]), two_z(a3[[3]], a3[[4]]))
p13 <- max(sapply(a3, `[[`, "p1"))
routes <- sapply(a3, `[[`, "fast")
ok["A3"] <- identical(routes, c(TRUE, FALSE, TRUE, FALSE)) && !any(holm_fail(z3)) && p13 <= 1e-12
say("A3", ok["A3"], sprintf("tanh NFCI rf/st fast path vs SMC: %s; pin %.1e", zsum(z3), p13))
cat(sprintf("    (%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- A4: log Zhat error and KL bias (descriptive) --------------------------------
cat("A4  descriptive: d = log Zhat - log p_z(z) on the SMC route (A1 draws, N = 256, M = 25)\n")
cat(sprintf("    %-7s %4s %9s %9s %10s %9s %9s %8s\n", "narr", "q", "mean(d)", "var(d)",
            "var(d)/2", "KL exact", "KL hat", "se"))
for (k in names(a1)) with(a1[[k]], cat(sprintf("    %-7s %4d %9.4f %9.4f %10.4f %9.4f %9.4f %8.4f\n",
  k, q, mean(d), var(d), var(d) / 2, KL, KLhat$KL, KLhat$se)))

if (all(ok)) cat("ALL PORT ACCEPTANCE TESTS PASSED\n") else {
  cat("FAILED:", names(ok)[!ok], "\n"); quit(status = 1)
}
