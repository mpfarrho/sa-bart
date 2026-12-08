# ------------------------------------------------------------------------------
# tests/test_cf_dfa_girf.R — the DFA expected-response estimators of est_cf.R
# at the application's dimensions (n = 23, p = 5, S = 12), synthetic theta
# only. Run from the folder of the drivers:
#   Rscript --vanilla tests/test_cf_dfa_girf.R
#
# Setup as tests/test_port_acceptance.R (random linear theta, tanh theta with
# the same coefficients, DFA adverse pattern with stand-in values, Omega = 0.6 I,
# held shock groups per narrative).
#
#   D1  linear theta, narratives rf, mac, nopol, nocred: girf_linear_mean
#       (tilted minus unconditional) against the unpaired contrast of SF_PGAS
#       paths (J = 1000 per side, production N and M), per coordinate
#       z = (g_sim - g_cf) / contrast_mcse, one Holm family (alpha = 0.05)
#       over all coordinates; any rejection fails. The unconditional closed
#       form also equals the noise-free forward recursion (max abs <= 1e-12).
#   D2  girf_unequal with Jb = Js on the moments of the same paths reproduces
#       girf_summarize(paired = FALSE): girf_mean, point estimate and posterior
#       quantiles identical (max abs <= 1e-12).
#   D3  tanh theta, mac narrative: R = 120 independent replications of the
#       estimator with Js = 4 tilted and Jb = 80 baseline paths (N = 64,
#       M = 5; the variance formula does not depend on N or M). Per coordinate
#       the empirical variance of g across replications against the mean
#       stated contrast_mcse^2: (R - 1) var / stated ~ chi2(R - 1) under
#       normality; two-sided p-values, Holm over coordinates; any rejection
#       fails. Also reported: the median ratio empirical / stated.
#   D4  linear theta, narratives rf and mac: the closed-form KL of linear_tilt
#       against KL_PLAUSIBILITY on 300 z ~ nu with log Zhat at N = 4096,
#       |difference| <= 4 SE.
#   D5  linear theta, rf and mac narratives and no restrictions: the path
#       covariance of linear_tilt(cov = TRUE) against SF_PGAS paths (J = 1000).
#       Per variable, the variance of the average over horizons 1-4 and 1-8:
#       (J - 1) s^2 / sigma^2 ~ chi2(J - 1), two-sided p-values, one Holm
#       family; any rejection fails. The mean returned with cov = TRUE equals
#       the one without (max abs = 0).
# ------------------------------------------------------------------------------

source("func_nsst-core.R")
source("func_nsst-fx.R")
source("func_nsst-est.R")
source("func_nsst-diag.R")
source("func_nsst-girf.R")
source("func_nsst-aux.R")
source("func_girf-app.R")

source("func_data.R"); invisible(list2env(data_cf(), environment()))
var_orig <- colnames(Yraw)
FIN_BLOCK <- c("MR", "GS1", "GS10", "EBP", "NFCI", "EXUSUKx", "SP500")
groups <- list(macro = setdiff(var_orig, c(FIN_BLOCK, "FEDFUNDS")), credit = "EBP",
               policy = "FEDFUNDS", financial = setdiff(intersect(var_orig, FIN_BLOCK), "EBP"))
var_ord <- unlist(groups, use.names = FALSE)
G <- lapply(groups, match, table = var_ord)
n <- length(var_ord); p <- 5L; S <- 12L; N <- 256L; M <- 25L

set.seed(20261109)
A <- matrix(rnorm(n * p * n, sd = 0.03), n * p, n)
cvec <- rnorm(n, sd = 0.1)
L <- matrix(rnorm(n * n, sd = 0.3), n)
imp <- chol_impact(crossprod(L) + diag(n))
th_lin <- c(list(F_batch = make_F_linear(A, cvec)), imp)
th_tanh <- c(list(F_batch = make_F_tanh(A, cvec)), imp)
s0 <- rnorm(n * p)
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
spec_unc <- list(S = S, perh = vector("list", S), cross = list())
narr <- list(rf = integer(0), mac = unlist(G[c("credit", "policy", "financial")]),
             nopol = G$policy, nocred = G$credit)
say <- function(id, pass, txt) cat(sprintf("%-3s %s  %s\n", id, txt, if (pass) "PASS" else "FAIL"))
holm_rej <- function(pv) sum(p.adjust(pv, "holm") < 0.05)
ok <- c()

# ---- D1 ------------------------------------------------------------------------
J1 <- 1000L
mb_cf <- girf_linear_mean(th_lin, spec_unc, s0)
st <- s0; rec <- matrix(NA_real_, S, n)
for (h in 1:S) { rec[h, ] <- as.numeric(th_lin$F_batch(matrix(st, 1))); st <- c(rec[h, ], st)[seq_len(n * p)] }
d_unc <- max(abs(mb_cf - rec))
pu <- PRECOMPUTE(th_lin, spec_unc)
z1 <- c(); t1 <- Sys.time()
for (k in names(narr)) {
  sp <- spec_dfa(narr[[k]]); ps <- PRECOMPUTE(th_lin, sp)
  stopifnot(!DISPATCH(ps))
  g_cf <- girf_linear_mean(th_lin, sp, s0) - mb_cf
  Ys <- SF_PGAS(th_lin, ps, s0, N = N, M = M, J = J1)$Y
  Yb <- SF_PGAS(th_lin, pu, s0, N = N, M = M, J = J1)$Y
  gs <- girf_summarize(array(Ys, c(1, dim(Ys))), array(Yb, c(1, dim(Yb))), "d1", paired = FALSE)
  z1 <- c(z1, (gs$girf_mean[1, , ] - g_cf) / gs$contrast_mcse[1, , ])
}
ok["D1"] <- holm_rej(2 * pnorm(-abs(z1))) == 0 && d_unc <= 1e-12
say("D1", ok["D1"], sprintf("closed-form linear GIRF vs SF_PGAS (rf/mac/nopol/nocred): %d coords, max |z| %.2f, sd(z) %.3f, Holm rejections %d; unconditional vs recursion %.1e (%.0f s)",
                            length(z1), max(abs(z1)), sd(z1), holm_rej(2 * pnorm(-abs(z1))), d_unc,
                            as.numeric(difftime(Sys.time(), t1, units = "secs"))))

# ---- D2 ------------------------------------------------------------------------
B2 <- 3L; J2 <- 6L; sp <- spec_dfa(narr$mac)
Ys <- Yb <- array(NA_real_, c(B2, J2, S, n))
for (b in 1:B2) {
  Ys[b, , , ] <- SF_PGAS(th_tanh, PRECOMPUTE(th_tanh, sp), s0, N = 64L, M = 5L, J = J2)$Y
  Yb[b, , , ] <- SF_PGAS(th_tanh, pu, s0, N = 64L, M = 5L, J = J2)$Y
}
ids <- paste0("d", 1:B2); probs <- c(.05, .16, .5, .84, .95)
ref <- girf_summarize(Ys, Yb, ids, probs = probs, paired = FALSE)
mom <- function(Y, f) array(apply(Y, c(1, 3, 4), f), c(B2, S, n))
new <- girf_unequal(mom(Ys, mean), mom(Ys, var), J2, mom(Yb, mean), mom(Yb, var), J2, ids,
                    probs, exact = matrix(FALSE, S, n))
d2 <- max(abs(c(new$girf_mean - ref$girf_mean, new$point_estimate - ref$point_estimate,
                new$posterior_quantiles - ref$posterior_quantiles)))
ok["D2"] <- d2 <= 1e-12
say("D2", ok["D2"], sprintf("girf_unequal (Jb = Js) vs girf_summarize: max abs diff %.1e", d2))

# ---- D3 ------------------------------------------------------------------------
R3 <- 120L; Js <- 4L; Jb <- 80L; t3 <- Sys.time()
ps <- PRECOMPUTE(th_tanh, sp); pu_t <- PRECOMPUTE(th_tanh, spec_unc)
stopifnot(DISPATCH(pu_t), !DISPATCH(ps))
g3 <- stated <- array(NA_real_, c(R3, S, n))
for (r in 1:R3) {
  Ys <- SF_PGAS(th_tanh, ps, s0, N = 64L, M = 5L, J = Js)$Y
  Yb <- SF_PGAS(th_tanh, pu_t, s0, N = 64L, M = 5L, J = Jb)$Y
  m1 <- function(Y, f) array(apply(Y, c(2, 3), f), c(1, S, n))
  gu <- girf_unequal(m1(Ys, mean), m1(Ys, var), Js, m1(Yb, mean), m1(Yb, var), Jb, "d3",
                     probs, exact = matrix(FALSE, S, n))
  g3[r, , ] <- gu$girf_mean[1, , ]; stated[r, , ] <- gu$contrast_mcse[1, , ]^2
}
emp <- apply(g3, c(2, 3), var); st_m <- apply(stated, c(2, 3), mean)
stat <- (R3 - 1) * emp / st_m
pv3 <- 2 * pmin(pchisq(stat, R3 - 1), pchisq(stat, R3 - 1, lower.tail = FALSE))
ok["D3"] <- holm_rej(pv3) == 0
say("D3", ok["D3"], sprintf("unequal-J noise (Js = %d, Jb = %d, R = %d): %d coords, median empirical/stated %.3f, range %.2f-%.2f, Holm rejections %d (%.0f s)",
                            Js, Jb, R3, length(pv3), median(emp / st_m), min(emp / st_m), max(emp / st_m),
                            holm_rej(pv3), as.numeric(difftime(Sys.time(), t3, units = "secs"))))

# ---- D4 ------------------------------------------------------------------------
# linear_tilt KL against KL_PLAUSIBILITY on z ~ nu with log Zhat from SMC_PASS
# at N = 4096 (the log Zhat variance is small for linear theta, so its bias is
# negligible against the Monte Carlo SE over z): |difference| <= 4 SE per
# narrative (rf, mac)
J4 <- 300L; t4 <- Sys.time(); z4 <- c()
for (k in c("rf", "mac")) {
  sp <- spec_dfa(narr[[k]]); ps <- PRECOMPUTE(th_lin, sp)
  Z <- t(replicate(J4, DRAW_SCENARIO(ps$nu)))
  lz <- vapply(seq_len(J4), function(j) SMC_PASS(th_lin, ps, Z[j, ], 4096L, s0)$logZ, numeric(1))
  mc <- KL_PLAUSIBILITY(Z, lz, ps$nu); ex <- linear_tilt(th_lin, sp, s0)
  stopifnot(ex$q == length(ps$nu$r))
  z4[k] <- (mc$KL - ex$KL) / mc$se
  cat(sprintf("    %-4s KL closed form %.3f, SMC %.3f (SE %.3f)\n", k, ex$KL, mc$KL, mc$se))
}
ok["D4"] <- all(abs(z4) <= 4)
say("D4", ok["D4"], sprintf("closed-form linear KL vs SMC (N = 4096, %d z per narrative): z = %s (%.0f s)",
                            J4, paste(sprintf("%.2f", z4), collapse = ", "),
                            as.numeric(difftime(Sys.time(), t4, units = "secs"))))

# ---- D5 ------------------------------------------------------------------------
J5 <- 1000L; t5 <- Sys.time(); pv5 <- c(); r5 <- c(); d5 <- 0
wins <- list(1:4, 1:8)
for (k in c("rf", "mac", "unc")) {
  sp <- if (k == "unc") spec_unc else spec_dfa(narr[[k]])
  lt <- linear_tilt(th_lin, sp, s0, cov = TRUE)
  d5 <- max(d5, abs(lt$mean - linear_tilt(th_lin, sp, s0)$mean))
  Y <- SF_PGAS(th_lin, PRECOMPUTE(th_lin, sp), s0, N = N, M = M, J = J5)$Y
  for (H in wins) for (i in 1:n) {
    a <- numeric(n * S); a[(H - 1L) * n + i] <- 1 / length(H)
    v_cf <- sum(a * (lt$cov %*% a)); v_s <- var(rowMeans(Y[, H, i, drop = FALSE]))
    st5 <- (J5 - 1) * v_s / v_cf
    pv5 <- c(pv5, 2 * min(pchisq(st5, J5 - 1), pchisq(st5, J5 - 1, lower.tail = FALSE)))
    r5 <- c(r5, v_s / v_cf)
  }
}
ok["D5"] <- holm_rej(pv5) == 0 && d5 == 0
say("D5", ok["D5"], sprintf("closed-form window variances vs SF_PGAS (rf/mac/unrestricted, J = %d): %d coords, variance ratio median %.3f, range %.2f-%.2f, Holm rejections %d; mean unchanged %.1e (%.0f s)",
                            J5, length(pv5), median(r5), min(r5), max(r5), holm_rej(pv5), d5,
                            as.numeric(difftime(Sys.time(), t5, units = "secs"))))

cat(if (all(ok)) "ALL PASS\n" else "FAILURES\n")
