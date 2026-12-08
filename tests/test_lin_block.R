# ------------------------------------------------------------------------------
# tests/test_lin_block.R — options lin_block, leaf_c, lin_prior = "mhs",
# ot_collapse and ot_joint of est_bart_var and est_var_lin. Needs dbarts >=
# 1.0-0. Run from the folder of the drivers:
#   Rscript --vanilla tests/test_lin_block.R
#
# Pass criteria:
#   T1  with the options at their defaults, both estimators reproduce the
#       reference commit REF (the last one without the options) bit for bit:
#       est_var_lin hom and outlier, est_bart_var hom, outlier and with the
#       Minnesota prior; every field of the reference output is identical.
#       Skipped where the git history does not hold REF.
#   T2  est_bart_var with lin_block (hom, outlier, collapsed with the joint
#       move): the evaluator rebuilt from the retained states by
#       rebuild_bart_samplers and theta_bart_draw reproduces FX_store at the
#       training inputs (max abs error < 1e-10); FX_store = LF_store + forest
#       with LF_store = intercept + lags x A_store; the same seed reproduces
#       all stores.
#   T3  est_var_lin with lin_prior = "mhs" on a simulated VAR(2) (n = 3,
#       T = 400, sparse coefficients): every posterior mean within 3 posterior
#       SDs of the true coefficient (shrinkage of the lag-2 cross coefficients
#       makes a fixed absolute tolerance unsuitable), and the mean absolute
#       error on the zero coefficients no larger than under "hs".
#   T4  a date with a joint shock in all series (8, -7 and 6 error SDs at
#       error correlations of 0.8): with ot_collapse and ot_joint, both
#       estimators flag all three series at that date with posterior
#       probability > 0.9; the conditional step is reported alongside.
#   T5  invalid combinations stop: lin_block with minnesota, ot_collapse or ot_init
#       without outlier, ot_joint without ot_collapse.
#   T6  ot_init_dates flags every series at a date with a joint shock and no
#       other date; est_var_lin started there keeps the date flagged.
# The exact check of draw_outlier_scales_collapsed against enumeration is
# tests/test_ot_collapse.R.
# ------------------------------------------------------------------------------
suppressPackageStartupMessages(library(dbarts))
source("func_nsst-core.R"); source("func_nsst-fx.R"); source("func_nsst-est.R")
stopifnot(packageVersion("dbarts") >= "1.0.0")

fails <- 0
ok <- function(cond, msg) {
  cat(if (isTRUE(cond)) "PASS" else { fails <<- fails + 1; "FAIL" }, msg, "\n")
}

REF <- "7e58c9e"
src_old <- suppressWarnings(system2("git", c("show", paste0(REF, ":./func_nsst-est.R")),
                                    stdout = TRUE, stderr = FALSE))
HAVE_REF <- is.null(attr(src_old, "status")) && length(src_old) > 0
OLD <- new.env()
if (HAVE_REF) eval(parse(text = src_old), envir = OLD)

# data: VAR(2) with a mild nonlinearity, a joint shock and a single-series shock
sim_data <- function(T0, seed) {
  set.seed(seed)
  n <- 3
  L <- t(chol(matrix(c(1, 0.8, 0.8, 0.8, 1, 0.8, 0.8, 0.8, 1), 3)))
  Y <- matrix(0, T0, n)
  for (t in 3:T0) Y[t, ] <- 0.5 * Y[t - 1, ] + 0.2 * tanh(Y[t - 2, c(2, 3, 1)]) + L %*% rnorm(n)
  Y
}
Ys <- sim_data(80, 7)
Ys[40, ] <- Ys[40, ] + c(8, -7, 6)
Ys[60, 2] <- Ys[60, 2] + 9

# T1 ---------------------------------------------------------------------------
same_fields <- function(a, b) {
  f <- setdiff(names(b), "sampler_list")
  all(vapply(f, function(x) identical(a[[x]], b[[x]]), logical(1)))
}
if (HAVE_REF) {
  for (cfg in list(list(lab = "hom", outlier = FALSE), list(lab = "outlier", outlier = TRUE))) {
    a <- est_var_lin(Ys, p = 2, nburn = 50, nsave = 50, seed = 3, outlier = cfg$outlier)
    b <- OLD$est_var_lin(Ys, p = 2, nburn = 50, nsave = 50, seed = 3, outlier = cfg$outlier)
    ok(same_fields(a, b), sprintf("T1 est_var_lin %s identical to %s", cfg$lab, REF))
  }
  for (cfg in list(list(lab = "hom", outlier = FALSE, minnesota = NULL),
                   list(lab = "outlier", outlier = TRUE, minnesota = NULL),
                   list(lab = "minnesota", outlier = FALSE, minnesota = c(1, 0.1)))) {
    args <- list(Yraw = Ys, p = 2, nburn = 20, nsave = 10, nthin = 2, num_trees = 20L, seed = 5,
                 outlier = cfg$outlier, minnesota = cfg$minnesota)
    a <- do.call(est_bart_var, args)
    b <- do.call(OLD$est_bart_var, args)
    ok(same_fields(a, b), sprintf("T1 est_bart_var %s identical to %s", cfg$lab, REF))
  }
} else {
  cat("SKIP T1: reference commit", REF, "is not in this repository\n")
}

# T2 ---------------------------------------------------------------------------
for (cfg in list(list(lab = "hom", outlier = FALSE, ot_collapse = FALSE),
                 list(lab = "outlier", outlier = TRUE, ot_collapse = FALSE),
                 list(lab = "collapsed+joint", outlier = TRUE, ot_collapse = TRUE))) {
  args <- list(Yraw = Ys, p = 2, nburn = 20, nsave = 10, nthin = 2, num_trees = 20L, seed = 9,
               outlier = cfg$outlier, lin_block = TRUE, ot_collapse = cfg$ot_collapse)
  a <- do.call(est_bart_var, args)
  a2 <- do.call(est_bart_var, args)
  sl <- rebuild_bart_samplers(a)
  err <- max(vapply(seq_len(a$nsave), function(j)
    max(abs(theta_bart_draw(a, j, sl)$F_batch(a$train_X) - a$FX_store[j, , ])), numeric(1)))
  lin_err <- max(vapply(seq_len(a$nsave), function(j)
    max(abs(a$LF_store[j, , ] - sweep(a$train_X %*% a$A_store[j, , ], 2, a$cons_store[j, ], "+"))),
    numeric(1)))
  ok(err < 1e-10, sprintf("T2 %s rebuilt evaluator reproduces FX_store (max error %.1e)", cfg$lab, err))
  ok(lin_err < 1e-10, sprintf("T2 %s LF_store = intercept + lags x A_store (max error %.1e)", cfg$lab, lin_err))
  ok(same_fields(a, a2), sprintf("T2 %s same seed reproduces all stores", cfg$lab))
}

# T3 ---------------------------------------------------------------------------
set.seed(21)
n <- 3; p <- 2; T0 <- 402
A1 <- matrix(c(0.6, 0, 0, 0.3, 0.5, 0, 0, 0, 0.4), n, byrow = TRUE)   # y_t = A1 y_{t-1} + A2 y_{t-2} + e
A2 <- matrix(c(0, 0, 0, 0, 0, 0.2, 0, 0, 0), n, byrow = TRUE)
Yl <- matrix(0, T0, n)
for (t in 3:T0) Yl[t, ] <- A1 %*% Yl[t - 1, ] + A2 %*% Yl[t - 2, ] + rnorm(n, sd = 0.5)
A_true <- rbind(t(A1), t(A2))                                         # (n p) x n, embed() order
fm <- est_var_lin(Yl, p = p, nburn = 1000, nsave = 1000, seed = 1, lin_prior = "mhs")
fh <- est_var_lin(Yl, p = p, nburn = 1000, nsave = 1000, seed = 1)
Am <- apply(fm$A_store, c(2, 3), mean); Ah <- apply(fh$A_store, c(2, 3), mean)
Sm <- apply(fm$A_store, c(2, 3), sd)
zero <- A_true == 0
zmax <- max(abs(Am - A_true) / Sm)
cat(sprintf("     mhs max error %.3f, max |error| / posterior SD %.2f, mean |a| on zeros mhs %.4f, hs %.4f; kappa means %.3f %.4f\n",
            max(abs(Am - A_true)), zmax, mean(abs(Am[zero])), mean(abs(Ah[zero])),
            mean(fm$mh_kap_store[, 1]), mean(fm$mh_kap_store[, 2])))
ok(zmax < 3, "T3 mhs posterior means within 3 posterior SDs of the true coefficients")
ok(mean(abs(Am[zero])) <= mean(abs(Ah[zero])) + 0.005,
   "T3 mhs shrinks the zero coefficients at least as much as hs (tolerance 0.005)")

# T4 ---------------------------------------------------------------------------
flag40 <- function(est) colMeans(est$ot_store[, 40 - 2, ] != 1)       # row of date 40 after p = 2 lags
lc <- est_var_lin(Ys, p = 2, nburn = 1000, nsave = 1000, seed = 4, outlier = TRUE)
lj <- est_var_lin(Ys, p = 2, nburn = 1000, nsave = 1000, seed = 4, outlier = TRUE,
                  ot_collapse = TRUE)
bj <- est_bart_var(Ys, p = 2, nburn = 500, nsave = 200, nthin = 2, num_trees = 50L, seed = 4,
                   outlier = TRUE, lin_block = TRUE, ot_collapse = TRUE)
cat(sprintf("     P(o != 1) at the joint-shock date: est_var_lin conditional %s | collapsed+joint %s | est_bart_var lin_block collapsed+joint %s\n",
            paste(round(flag40(lc), 2), collapse = " "), paste(round(flag40(lj), 2), collapse = " "),
            paste(round(flag40(bj), 2), collapse = " ")))
ok(all(flag40(lj) > 0.9), "T4 est_var_lin collapsed+joint flags the joint shock in all series")
ok(all(flag40(bj) > 0.9), "T4 est_bart_var lin_block collapsed+joint flags the joint shock in all series")

# T5 ---------------------------------------------------------------------------
stops <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
ok(stops(est_bart_var(Ys, p = 2, nburn = 1, nsave = 1, lin_block = TRUE, minnesota = c(1, 0.1))),
   "T5 lin_block with minnesota stops")
ok(stops(est_var_lin(Ys, p = 2, nburn = 1, nsave = 1, ot_collapse = TRUE)),
   "T5 ot_collapse without outlier stops")
ok(stops(est_bart_var(Ys, p = 2, nburn = 1, nsave = 1, outlier = TRUE, ot_joint = TRUE)),
   "T5 ot_joint without ot_collapse stops")
ok(stops(est_var_lin(Ys, p = 2, nburn = 1, nsave = 1, ot_init = matrix(1, nrow(Ys) - 2, 3))),
   "T5 ot_init without outlier stops")

# T6 ---------------------------------------------------------------------------
# ot_init_dates flags the joint-shock date; a chain started there keeps it flagged
Yd <- Ys; rownames(Yd) <- as.character(seq(as.Date("2000-01-01"), by = "quarter", length.out = nrow(Yd)))
oi <- ot_init_dates(Yd, p = 2, flag_dates = rownames(Yd)[40])
ok(all(oi[38, ] > 1) && all(oi[-38, ] == 1), "T6 ot_init_dates flags all series at the given date only")
li <- est_var_lin(Yd, p = 2, nburn = 0, nsave = 5, seed = 4, outlier = TRUE, ot_collapse = TRUE, ot_init = oi)
ok(all(li$ot_store[1, 38, ] > 1), "T6 est_var_lin started at ot_init keeps the date flagged")

cat(if (fails == 0) "\nALL LIN-BLOCK TESTS PASSED\n" else sprintf("\n%d TEST(S) FAILED\n", fails))
quit(status = as.integer(fails > 0))
