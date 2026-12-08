# ------------------------------------------------------------------------------
# tests/test_ot_collapse.R — exact check of draw_outlier_scales_collapsed on an
# enumerable toy case: T = 3, n = 2, grid (1, 3, 10), inclusion probability
# pinned near 0.3 by a tight beta prior. Target p(O | eps) with
# Sigma ~ IW(df0, S0) integrated out, by enumeration of all 3^6
# configurations; compared with the frequencies of (i) the collapsed step,
# (ii) the collapsed step with the joint move per date (proposal SDs 1, so
# date 2 has both series above 3) and (iii) the conditional Gibbs
# (Sigma | O, O | Sigma). Run from the folder of the drivers:
#   Rscript --vanilla tests/test_ot_collapse.R
#
# Pass criterion: the total variation distance of (i) and (ii) from the exact
# target is at most 3 times that of an iid sample of the same size R. The
# conditional Gibbs targets the same distribution and is reported only. The
# same check is repeated with the scales free at two of the three dates.
# ------------------------------------------------------------------------------
source("func_nsst-est.R")
set.seed(1)
T_ <- 3; n <- 2; grid <- c(1, 3, 10); G <- length(grid)
eps <- rbind(c(0.5, -0.3), c(-6, 5.5), c(1.2, 0.4))   # date 2: joint shock
S0 <- diag(c(1, 0.5)); df0 <- 3
pfix <- 0.3; Ba <- 3e6; Bb <- 7e6                      # p_n ~ 0.3, sd ~ 1.4e-4

configs <- as.matrix(expand.grid(rep(list(seq_len(G)), T_ * n)))
key <- function(O) sum((match(O, grid) - 1) * G^(0:(T_ * n - 1)))   # column-major
lp <- apply(configs, 1, function(k) {
  O <- matrix(grid[k], T_, n); E <- eps / O
  sum(ifelse(O == 1, log(1 - pfix), log(pfix / (G - 1)))) - sum(log(O)) -
    (df0 + T_) / 2 * as.numeric(determinant(S0 + crossprod(E))$modulus)
})
ptrue <- exp(lp - max(lp)); ptrue <- ptrue / sum(ptrue)
kk <- apply(configs, 1, function(k) sum((k - 1) * G^(0:(T_ * n - 1))))
ptrue <- ptrue[order(kk)]

R <- 60000
run <- function(collapsed, sd_prop = NULL) {
  O <- matrix(1, T_, n); p <- rep(pfix, n); cnt <- numeric(G^(T_ * n))
  for (r in 1:R) {
    if (collapsed) {
      od <- draw_outlier_scales_collapsed(eps, O, p, S0, df0, grid, Ba, Bb, sd_prop)
    } else {
      Si <- matrix(rWishart(1, df0 + T_, solve(S0 + crossprod(eps / O))), n, n)
      od <- draw_outlier_scales(eps, O, p, Si, grid, Ba, Bb)
    }
    O <- od$ot; p <- od$ot_p
    cnt[key(O) + 1] <- cnt[key(O) + 1] + 1
  }
  cnt / R
}
pc <- run(TRUE); pj <- run(TRUE, c(1, 1)); pg <- run(FALSE)
tv <- function(a, b) 0.5 * sum(abs(a - b))
marg <- function(pv) {                                   # P(o_tn != 1)
  cf <- configs[order(kk), ]
  matrix(colSums(pv * (cf != 1)), T_, n)
}
tv_iid <- tv(tabulate(sample.int(length(ptrue), R, TRUE, ptrue), length(ptrue)) / R, ptrue)
cat("TV collapsed vs exact:", round(tv(pc, ptrue), 4), "| joint:", round(tv(pj, ptrue), 4),
    "| conditional vs exact:", round(tv(pg, ptrue), 4), "| iid sample of size R:", round(tv_iid, 4), "\n")
cat("P(o != 1) exact:\n"); print(round(marg(ptrue), 3))
cat("collapsed:\n"); print(round(marg(pc), 3))
cat("joint:\n"); print(round(marg(pj), 3))
cat("conditional:\n"); print(round(marg(pg), 3))

pass <- tv(pc, ptrue) <= 3 * tv_iid && tv(pj, ptrue) <= 3 * tv_iid
cat(if (pass) "PASS" else "FAIL", "collapsed and joint within 3 x the iid TV of the exact target\n")

# Scales free at dates 2 and 3 only (rows), inclusion probability held at
# pfix: the target is the exact one restricted to o = 1 at date 1. Collapsed
# step, with and without the joint move, and the conditional Gibbs.
rows <- 2:3
cf <- configs[order(kk), ]
free <- rowSums(cf[, (seq_len(n) - 1) * T_ + 1, drop = FALSE] != 1) == 0   # date 1 at o = 1
ptrue_r <- ptrue * free; ptrue_r <- ptrue_r / sum(ptrue_r)
run_rows <- function(collapsed, sd_prop = NULL) {
  O <- matrix(1, T_, n); p <- rep(pfix, n); cnt <- numeric(G^(T_ * n))
  for (r in 1:R) {
    if (collapsed) {
      od <- draw_outlier_scales_collapsed(eps, O, p, S0, df0, grid, sd_prop = sd_prop, rows = rows)
    } else {
      Si <- matrix(rWishart(1, df0 + T_, solve(S0 + crossprod(eps / O))), n, n)
      od <- draw_outlier_scales(eps, O, p, Si, grid, rows = rows)
    }
    stopifnot(identical(od$ot_p, p), all(od$ot[-rows, ] == 1))
    O <- od$ot
    cnt[key(O) + 1] <- cnt[key(O) + 1] + 1
  }
  cnt / R
}
pcr <- run_rows(TRUE); pjr <- run_rows(TRUE, c(1, 1)); pgr <- run_rows(FALSE)
tv_iid_r <- tv(tabulate(sample.int(length(ptrue_r), R, TRUE, ptrue_r), length(ptrue_r)) / R, ptrue_r)
cat("rows = 2:3 | TV collapsed vs exact:", round(tv(pcr, ptrue_r), 4), "| joint:", round(tv(pjr, ptrue_r), 4),
    "| conditional vs exact:", round(tv(pgr, ptrue_r), 4), "| iid sample of size R:", round(tv_iid_r, 4), "\n")
pass_r <- tv(pcr, ptrue_r) <= 3 * tv_iid_r && tv(pjr, ptrue_r) <= 3 * tv_iid_r
cat(if (pass_r) "PASS" else "FAIL", "restricted dates: collapsed and joint within 3 x the iid TV of the exact target\n")
quit(status = as.integer(!(pass && pass_r)))
