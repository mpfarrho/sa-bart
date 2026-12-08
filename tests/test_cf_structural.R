# ------------------------------------------------------------------------------
# tests/test_cf_structural.R — identification,
# shock analysis and plausibility of est_cf.R at the application's dimension
# (n = 23, p = 5), fixed random linear theta. Run from the folder of the drivers:
#   Rscript --vanilla tests/test_cf_structural.R
#
# Scenarios restricted at h = 1 only use the fast path, so the tilted
# law of u_1 is Gaussian with closed-form moments from PRECOMPUTE:
#   E[u] = Gpinv (E z - m),  Cov[u] = Gpinv Omega Gpinv' + Gker' Gker,
#   y_1 = F(s0) + Hinv u,
# and the KL of a soft scenario is the Gaussian KL(nu || p_z).
#
# Ordering macro | EBP | FEDFUNDS | financial, soft DFA restrictions.
#
# Pass criteria:
#   S1  structural NFCI scenario: macro and policy shocks keep N(0, I):
#       |E[u_held]| and |Cov[u_held] - I| < 1e-10; NFCI_1 equals the target
#       exactly in law (mean error and variance < 1e-10).
#   S2  the reduced-form scenario moves the held shocks (max |E| > 1e-3).
#   S3  invariance of the structural scenario's y_1 law (mean and covariance,
#       in variable labels) to a random reordering within the macro group and,
#       separately, within the financial group: max abs difference < 1e-10.
#   S4  SF_PGAS draws (J = 20,000) agree with the closed form: every
#       coordinate of E[u_1] within 4.5 MC SE, held shocks' sample variances
#       within 4.5 SE of 1 (SE sqrt(2/J)).
#   S5  shock groups macro | credit | policy | financial under the DFA
#       adverse rows at h = 1 (soft, AR-type variances 0.6): group energy
#       E||u_g||^2 / dim(g) and contributions Hinv[, g] E[u_g] invariant to
#       reordering within macro and within financial, < 1e-10; contributions
#       sum to E[y_1] - F(s0) within 1e-10.
#   S6  KL plausibility at h = 1 for the DFA adverse rows, narratives rf and
#       mac: KL_PLAUSIBILITY on SF_PGAS output (J = 20,000; logZ exact on
#       the fast path) within 4.5 SE of the closed-form KL; closed form
#       KL(mac) >= KL(rf).
#   S7  feasibility over 12 horizons with the actual DFA adverse rows:
#       PRECOMPUTE succeeds for rf, mac, nopol, nocred; "financial shocks
#       only" (macro and policy held) raises the A3 rank error.
# ------------------------------------------------------------------------------

source("func_nsst-core.R")
source("func_nsst-fx.R")
source("func_nsst-est.R")
source("func_nsst-diag.R")

set.seed(20261029)
source("func_data.R"); invisible(list2env(data_cf(), environment()))   # variable names, scen_mat
var_orig <- colnames(Yraw)
FIN_BLOCK <- c("MR", "GS1", "GS10", "EBP", "NFCI", "EXUSUKx", "SP500")
n <- length(var_orig); p <- 5L
macro <- setdiff(var_orig, c(FIN_BLOCK, "FEDFUNDS"))
fin <- setdiff(intersect(var_orig, FIN_BLOCK), "EBP")
grp_ord <- function(mo = macro, fo = fin) c(mo, "EBP", "FEDFUNDS", fo)  # est_cf.R order
groups_of <- function(ord) list(macro = match(macro, ord), credit = match("EBP", ord),
                                policy = match("FEDFUNDS", ord), financial = match(fin, ord))

# random linear theta in ORIGINAL labels
A <- matrix(rnorm(n * p * n, sd = 0.03), n * p, n)
cvec <- rnorm(n, sd = 0.1)
L <- matrix(rnorm(n * n, sd = 0.3), n); Sigma <- crossprod(L) + diag(n)
s0 <- rnorm(n * p)
target <- 1.7                                          # NFCI_1, standardized units
dfa_adv <- scen_mat["adverse", 1:12, ]
dfa_v <- colnames(dfa_adv)[!is.na(dfa_adv[1, ])]
dfa_r1 <- c(0.8, -1.1, 0.5); omega <- 0.6               # standardized-unit stand-ins

unit_rows <- function(pos) { R <- matrix(0, length(pos), n); R[cbind(seq_along(pos), pos)] <- 1; R }
held_rows <- function(pos) list(Ru = unit_rows(pos), ru = rep(0, length(pos)), Ou = diag(length(pos)))
# theta for an ordering, and specs as est_cf.R builds them
theta_for <- function(ord) {
  P <- match(ord, var_orig); Pl <- as.vector(outer(P, (0:(p - 1)) * n, "+"))
  list(theta = c(list(F_batch = make_F_linear(A[Pl, P], cvec[P])), chol_impact(Sigma[P, P])),
       ord = ord, s0 = s0[Pl])
}
spec_nfci <- function(ord, structural, S = 8L) {
  g <- groups_of(ord)
  sp <- list(S = S, perh = vector("list", S), cross = list())
  sp$perh[[1]] <- list(Ry = unit_rows(match("NFCI", ord)), ry = target, Oy = matrix(0, 1, 1))
  if (structural) sp$perh[[1]] <- c(sp$perh[[1]], held_rows(c(g$macro, g$policy)))
  sp
}
spec_dfa <- function(ord, held, horizons = 1L, S = 8L) {
  sp <- list(S = S, perh = vector("list", S), cross = list())
  for (h in horizons) {
    v <- colnames(dfa_adv)[!is.na(dfa_adv[h, ])]
    sp$perh[[h]] <- c(if (length(held)) held_rows(sort(held)) else list(),
                      list(Ry = unit_rows(match(v, ord)),
                           ry = if (h == 1L) dfa_r1 else rnorm(length(v)),
                           Oy = diag(omega, length(v))))
  }
  sp
}
# closed-form law of u_1 and y_1 (y_1 in ORIGINAL labels), and of z
law1 <- function(b, spec) {
  pre <- PRECOMPUTE(b$theta, spec); pat <- pre$pat[[1]]
  stopifnot(DISPATCH(pre), pre$q == pat$q)
  Fx <- as.numeric(b$theta$F_batch(matrix(b$s0, 1)))
  m <- c(as.numeric(pat$Aobs %*% Fx), rep(0, pat$qu))  # obs rows: m = A F; shock rows: 0
  Ez <- pre$nu$r[pat$sel]; Oz <- pre$nu$Omega[pat$sel, pat$sel, drop = FALSE]
  Eu <- as.numeric(pat$Gpinv %*% (Ez - m))
  Cu <- pat$Gpinv %*% Oz %*% t(pat$Gpinv) + crossprod(pat$Gker)
  Ey <- Fx + as.numeric(b$theta$Hinv %*% Eu)
  Cy <- b$theta$Hinv %*% Cu %*% t(b$theta$Hinv)
  back <- match(var_orig, b$ord)
  # model law of z = (Aobs y_1, Ru u_1) in canonical order: mean m, loading G
  KL <- if (all(diag(Oz) > 0)) {
    V <- pat$G %*% t(pat$G); d <- Ez - m
    0.5 * (sum(diag(solve(V, Oz))) + sum(d * solve(V, d)) - length(d) +
             as.numeric(determinant(V)$modulus) - as.numeric(determinant(Oz)$modulus))
  } else NA_real_
  list(Eu = Eu, Cu = Cu, Ey = Ey[back], Cy = Cy[back, back], pre = pre, KL = KL)
}

ok <- logical(0)
b0 <- theta_for(grp_ord()); g0 <- groups_of(b0$ord)
held <- c(g0$macro, g0$policy)
st <- law1(b0, spec_nfci(b0$ord, TRUE)); rf <- law1(b0, spec_nfci(b0$ord, FALSE))
iN <- match("NFCI", var_orig)

e1 <- max(abs(st$Eu[held]), abs(st$Cu[held, held] - diag(length(held))))
e1y <- max(abs(st$Ey[iN] - target), st$Cy[iN, iN])
ok["S1"] <- e1 < 1e-10 && e1y < 1e-10
cat(sprintf("S1 macro + policy shocks N(0,I): max err %.2e; NFCI pin mean/var err %.2e  %s\n",
            e1, e1y, if (ok["S1"]) "PASS" else "FAIL"))
e2 <- max(abs(rf$Eu[held]))
ok["S2"] <- e2 > 1e-3
cat(sprintf("S2 reduced form moves the held shocks: max |E u| = %.3f  %s\n",
            e2, if (ok["S2"]) "PASS" else "FAIL"))

e3 <- sapply(list(macro = grp_ord(sample(macro), fin), fin = grp_ord(macro, sample(fin))),
             function(o) {
               b <- theta_for(o); l <- law1(b, spec_nfci(o, TRUE))
               max(abs(l$Ey - st$Ey), abs(l$Cy - st$Cy))
             })
ok["S3"] <- all(e3 < 1e-10)
cat(sprintf("S3 invariance of y_1 law: within macro %.2e, within financial %.2e  %s\n",
            e3["macro"], e3["fin"], if (ok["S3"]) "PASS" else "FAIL"))

J <- 20000L
out <- SF_PGAS(b0$theta, st$pre, b0$s0, J = J)
U1 <- out$U[, 1, ]
zs <- (colMeans(U1) - st$Eu) / sqrt(pmax(diag(st$Cu), 1e-300) / J)
zs[diag(st$Cu) < 1e-20] <- 0                           # degenerate (pinned) directions
zv <- (apply(U1[, held], 2, var) - 1) / sqrt(2 / J)
ok["S4"] <- out$fast && max(abs(zs)) < 4.5 && max(abs(zv)) < 4.5
cat(sprintf("S4 SF_PGAS vs closed form: max |z| mean %.2f, held variance %.2f (fast path %s)  %s\n",
            max(abs(zs)), max(abs(zv)), out$fast, if (ok["S4"]) "PASS" else "FAIL"))

group_law <- function(ord) {
  b <- theta_for(ord); l <- law1(b, spec_dfa(ord, integer(0)))
  back <- match(var_orig, ord); en <- ct <- NULL
  for (gi in groups_of(ord)) {
    en <- c(en, (sum(l$Eu[gi]^2) + sum(diag(l$Cu)[gi])) / length(gi))
    ct <- cbind(ct, as.numeric(b$theta$Hinv[, gi, drop = FALSE] %*% l$Eu[gi])[back])
  }
  Fx <- as.numeric(b$theta$F_batch(matrix(b$s0, 1)))[back]
  list(en = en, ct = ct, sum_err = max(abs(rowSums(ct) - (l$Ey - Fx))))
}
G0 <- group_law(grp_ord()); G1 <- group_law(grp_ord(sample(macro), fin))
G2 <- group_law(grp_ord(macro, sample(fin)))
e5 <- max(abs(G1$en - G0$en), abs(G1$ct - G0$ct), abs(G2$en - G0$en), abs(G2$ct - G0$ct))
ok["S5"] <- e5 < 1e-10 && G0$sum_err < 1e-10
cat(sprintf("S5 shock groups (DFA adverse, h = 1): invariance %.2e, contributions sum %.2e; energy %s  %s\n",
            e5, G0$sum_err, paste(sprintf("%.2f", G0$en), collapse = "/"),
            if (ok["S5"]) "PASS" else "FAIL"))

held_mac <- unlist(g0[c("credit", "policy", "financial")])
kl_check <- function(held) {
  l <- law1(b0, spec_dfa(b0$ord, held))
  o <- SF_PGAS(b0$theta, l$pre, b0$s0, J = J)
  k <- KL_PLAUSIBILITY(o$Z, o$logZ, l$pre$nu)
  c(exact = l$KL, est = k$KL, se = k$se, z = (k$KL - l$KL) / k$se)
}
k_rf <- kl_check(integer(0)); k_mac <- kl_check(held_mac)
ok["S6"] <- abs(k_rf["z"]) < 4.5 && abs(k_mac["z"]) < 4.5 && k_mac["exact"] >= k_rf["exact"]
cat(sprintf("S6 KL at h = 1: rf exact %.4f est %.4f (z %.2f); mac exact %.4f est %.4f (z %.2f)  %s\n",
            k_rf["exact"], k_rf["est"], k_rf["z"], k_mac["exact"], k_mac["est"], k_mac["z"],
            if (ok["S6"]) "PASS" else "FAIL"))

feas <- sapply(list(rf = integer(0), mac = held_mac, nopol = g0$policy, nocred = g0$credit),
               function(hd) !inherits(try(PRECOMPUTE(b0$theta, spec_dfa(b0$ord, hd, 1:12, 12L)),
                                          silent = TRUE), "try-error"))
fin_only <- tryCatch({ PRECOMPUTE(b0$theta, spec_dfa(b0$ord, c(g0$macro, g0$policy), 1:12, 12L)); "feasible" },
                     error = function(e) conditionMessage(e))
ok["S7"] <- all(feas) && grepl("rank-deficient", fin_only)
cat(sprintf("S7 feasibility (12 horizons): %s; financial only: %s  %s\n",
            paste(names(feas), ifelse(feas, "ok", "FAIL"), collapse = ", "),
            if (grepl("rank-deficient", fin_only)) "rank error (as expected)" else fin_only,
            if (ok["S7"]) "PASS" else "FAIL"))

if (all(ok)) cat("ALL STRUCTURAL-SCENARIO TESTS PASSED\n") else {
  cat("FAILED:", names(ok)[!ok], "\n"); quit(status = 1)
}
