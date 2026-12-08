# ------------------------------------------------------------------------------
# est_cf.R — conditional forecasts and NFCI scenarios on the NSST tilt.
#
# Usage: Rscript est_cf.R <row> [<part>]   (no argument or a bad row prints the grid)
#        Rscript est_cf.R tasks            (task list of the scenario rows: "<row> <part>";
#                                           with NSST_PILOT=1 that of the pilot)
#        Rscript est_cf.R tasks_est        (task list of the estimation rows)
# part: "all" (default) runs a row whole. Scenario rows: DFA BART and gfc BART
# rows run in blocks of draws, part = 1..K writes <out>/blocks/<spec>_bKK.rda
# and part = "merge" combines the K blocks into <out>/<spec>.rda. Estimation
# rows: part = 1..n_chains runs one chain into results_cf/est/chains/,
# part = "merge" pools the chains into the cache, and part = "shocks" computes
# the in-sample structural shocks of every retained draw from the cache
# (results_cf/est/<spec>_shocks.rda).
# NSST_CF_OUTDIR=<dir> writes the outputs of scenario rows to <dir> instead of
# results_cf/ (the estimation cache is read from results_cf/est/ as usual).
#
# Two kinds of rows, one grid:
#   scen == "est"  estimate the model once per sample x mean, as
#                  n_chains independent chains pooled in chain order, and cache
#                  the retained draws in results_cf/est/ (BART: tree states
#                  in chunk files <spec>_sKK.rda, loaded per draw; samplers
#                  rebuilt on load);
#   other rows     load that cache (stop if missing: run the "est" row first)
#                  and run the tilt for one scenario.
# Every scenario row of a model shares the same posterior draws, so the
# unconditional baseline is identical across its scenarios.
#
# Identification: recursive Cholesky with the ordering
#   macro | EBP | FEDFUNDS | other financial (MR, GS1, GS10, NFCI, EXUSUKx, SP500),
# as in the GIRF application (slow-moving variables, then EBP, then the fast
# ones): shock groups macro | credit (EBP) | policy (FEDFUNDS) | financial.
# Results are invariant to the ordering within the macro and within the
# financial group.
#
# Scenarios:
#   dfa_<path>_<narr>   DFA baseline / adverse paths for CPI inflation,
#                       unemployment and the 10-year yield over 12 quarters
#                       (path base, adv); the paths base5 and adv5 restrict
#                       house prices and equity prices as well (rf only).
#                       SOFT with fixed Omega: per variable
#                       the model's one-step-ahead forecast error variance
#                       (posterior median of the diagonal of Sigma over
#                       the retained draws), the same at every horizon and
#                       for every draw (nu fixed ex ante).
#                       Narratives (which shocks may deliver the paths; the
#                       others keep their own law N(0, 1) at every horizon, as
#                       shock-unit rows Ru, Ou = I):
#                         rf     reduced form, no shock rows
#                         mac    macro shocks only (credit, policy, financial
#                                held at N(0, 1))
#                         nopol  policy shock held at N(0, 1) (the Fed follows
#                                its usual reaction)
#                         nocred credit shock held at N(0, 1)
#                       "Financial shocks only" is infeasible in this scheme:
#                       CPI and unemployment load only on macro shocks within
#                       the quarter, so G_h is rank deficient at every h.
#   gfc_rf<k>           (a) reduced form: NFCI at h = 1 pinned (hard) at its
#                       2018Q1 value + k, forecasting from 2017Q4.
#   gfc_st<k>           (b) structural: the same NFCI pin delivered by
#                       financial shocks (credit + financial groups); macro and
#                       policy shocks at h = 1 keep N(0, 1).
# Plausibility: KL (with coin bias) for the soft DFA
# scenarios, pooled and per draw; adding shock rows can only raise it, and the
# excess over the rf narrative is the cost of holding those shocks at their
# own law. The modesty statistic per draw for the hard NFCI pin (KL is
# infinite for hard rows).
# Shock analysis: every scenario row reports which shocks deliver the paths,
# linear vs BART (per-draw shock means, group shock energy and innovation
# contributions; shock_summary below).
# Outputs per scenario row: tilted predictive paths (yf) and unconditional
# paths (yf0) from the same draws (J_paths per draw stored), for DFA rows the
# averages of every variable over the windows WIN (win: BART rows hold the
# value of every tilted path and per-draw quantiles, tail means, mean and SD
# of the baseline sample; linear rows the exact per-draw mean and SD of both
# Gaussian laws), and the expected response scenario minus unconditional:
#   gfc  girf_expectation (paired streams, Rao-Blackwellised).
#        The restrictions sit at h = 1 only, so h* = 0, the fast path
#        applies and the unconditional baseline has the same pattern;
#   dfa  contrast of the tilted and unconditional predictive means (unpaired).
#        The restrictions run through h = 12 (h* = 12), so the same-pattern
#        check of girf_expectation does not hold against an unconditional
#        baseline. Linear draws: both means in closed form per draw
#        (girf_linear_mean), so the GIRF carries no inner noise. BART draws:
#        tilted means from J SF_PGAS paths per draw, the baseline from a
#        separate fast-path sample of base_ratio x J paths per draw
#        (girf_unequal). With equal noise variances on both sides and a cost
#        ratio of about 400, sqrt(400) = 20 baseline paths per tilted path
#        minimise cost at a given inner noise.
# KL: linear rows exact per draw (linear_tilt). BART rows from the SF_PGAS
# warm-start log Zhat at N, which biases the KL upward; the bias relative to
# N_kl_bias is estimated on the first path of n_kl_bias draws (kl_bias).
# Outliers (het): per-variable outlier scales in estimation only, free at the
# dates est_opts$ot_dates (2020Q1-Q4) and fixed at 1 elsewhere; ThetaDraw
# carries the regular-regime Sigma (o = 1), so scenarios and baselines use it.
# The gfc sample ends in 2017Q4, so its het rows are estimated without outliers.
#
# Units: data are standardized at the driver level;
# restrictions are mapped into standardized units, paths and GIRFs mapped back.
# GIRF diagnostics (inflation, MCSE) stay in standardized units, the units of
# the simulation's inflation <= 0.02 criterion.
#
# Estimation: n_chains chains, each with burn-in nburn and n_theta / n_chains
# draws thinned by nthin_bart (BART) or nthin_lin (linear); the pooled n_theta
# draws enter every scenario row. The thinning makes the stored draws close to
# independent, since the scenario rows cost the same per stored draw. The
# pooled cache carries R-hat and the effective sample size across the chains
# for the conditional mean at the forecast origin and the log error variances
# (meta$chain_diag). BART-VAR
# with a linear VAR(p) block (mhs prior) and one forest per equation with
# uniform split probabilities (est_opts$lin_block); linear VAR with the mhs
# prior. Het rows: collapsed outlier step with the joint move, outlier scales
# started flagged at est_opts$ot_init_dates.
# Sampler values N, M of the simulation study (simulation/sim_nsst_config.R,
# prod-v3). Production counts J per draw: SD inflation below 0.02 (units of
# the series' sample SD) at the charted coordinates (rf narrative; GDP,
# employment, PCE prices, fed funds), maximum inflation reported for every
# row. The inflation depends on J per draw, not on the number of draws; the
# sampling error of a band edge depends on the effective number of draws. DFA
# BART: J = 800 for the rf rows (the largest count the rule of the pilot
# summary assigns), J_paths for the other narratives (charted as
# medians, which need no more); gfc J_girf = 7500. The counts are fixed
# before the production rows run; a row whose reported inflation exceeds 0.02
# at a charted coordinate is rerun with more paths. The pilot below is
# optional.
# DFA BART rows are split into blocks of draws of about block_hours each at
# sec_path per tilted path, gfc BART rows at sec_girf_pair per GIRF pair and
# draw.
#
# Pilot (NSST_PILOT=1): scenario rows only, on evenly spaced draws from the
# same estimation cache, in blocks like the production rows; outputs in
# <save.dir>/pilot/, seeds from "<spec>_pilot". The rf DFA BART rows, whose
# bands are charted, run pilot_rf["draws"] draws at pilot_rf["J"] tilted paths
# each, so that the inner noise does not swamp the variance across draws from
# which the pilot summary derives the J needed; every other row runs
# n_theta_pilot draws at J = 10 (timing and KL) and J_girf = 2560. DFA BART
# pilot rows also re-estimate log Z on the stored z of the first n_kl_paths
# paths of n_kl evenly spaced draws at N_kl particles.
# ------------------------------------------------------------------------------

source("func_nsst-core.R")
source("func_nsst-fx.R")
source("func_nsst-est.R")
source("func_nsst-diag.R")
source("func_nsst-girf.R")
source("func_girf-app.R")

args <- commandArgs(trailingOnly = TRUE)
list_tasks <- identical(args[1], "tasks")
list_est <- identical(args[1], "tasks_est")
run <- suppressWarnings(as.integer(args[1]))
part_arg <- if (length(args) >= 2) args[2] else "all"  # "all", a block number, or "merge"
smoke <- identical(Sys.getenv("NSST_CF_SMOKE"), "1")  # synthetic data, tiny settings
pilot <- identical(Sys.getenv("NSST_PILOT"), "1")      # pilot (see header)

# ------------------------------------------------------------------------------
# grid
grid.mean <- c("lin", "bart")
grid.var <- "het"                                      # outliers in estimation (see header)
grid.est <- expand.grid("sample" = c("gfc", "dfa"), "scen" = "est",
                        "mean" = grid.mean, "var" = grid.var,
                        stringsAsFactors = FALSE)
grid.scen <- rbind(
  expand.grid("sample" = "dfa",
              "scen" = as.vector(outer(c("base", "adv"), c("rf", "mac", "nopol", "nocred"),
                                       paste, sep = "_")),
              "mean" = grid.mean, "var" = grid.var, stringsAsFactors = FALSE),
  expand.grid("sample" = "gfc", "scen" = c("rf1", "rf3", "rf6", "st1", "st3", "st6"),
              "mean" = grid.mean, "var" = grid.var, stringsAsFactors = FALSE),
  expand.grid("sample" = "dfa", "scen" = c("base5_rf", "adv5_rf"),
              "mean" = grid.mean, "var" = grid.var, stringsAsFactors = FALSE)
)
grid.all <- rbind(grid.est, grid.scen)
rownames(grid.all) <- NULL
if (!list_tasks && !list_est && (is.na(run) || run < 1 || run > nrow(grid.all))) {
  print(cbind(row = seq_len(nrow(grid.all)), grid.all))
  stop("row out of bounds")
}

run.sl <- grid.all[if (list_tasks || list_est) 1L else run, ]
est.spec <- paste(run.sl$sample, run.sl$mean, run.sl$var, sep = "_")
run.spec <- paste(run.sl$sample, run.sl$scen, run.sl$mean, run.sl$var, sep = "_")

# seeds are tied to the specification string, not the grid row
spec_seed <- function(s) {                             # polynomial hash, exact in doubles
  h <- 0
  for (ch in utf8ToInt(s)) h <- (h * 131 + ch) %% 2147483587
  as.integer(h)
}
all_specs <- with(grid.all, c(paste(sample, mean, var, sep = "_"),
                              paste(sample, scen, mean, var, sep = "_")))
all_specs <- c(all_specs, paste0(with(grid.scen, paste(sample, scen, mean, var, sep = "_")), "_pilot"))
stopifnot(!anyDuplicated(vapply(unique(all_specs), spec_seed, integer(1))))
run.tag <- if (pilot) paste0(run.spec, "_pilot") else run.spec  # seed string

# settings (see header: production counts from the pilot)
SET <- list(p = 5L, nburn = 10000L, nthin_lin = 50L, nthin_bart = 50L,
            num_trees = 250L, n_theta = 1000L, n_chains = 4L, N = 256L, M = 25L,
            est_opts = list(lin_block = TRUE, lin_prior = "mhs", ot_collapse = TRUE,
                            ot_dates = c("2020-01-01", "2020-04-01", "2020-07-01", "2020-10-01"),
                            ot_init_dates = c("2020-04-01", "2020-07-01", "2020-10-01")),
            state_chunk = 25L,                         # BART tree states per cache chunk file
            n_theta_pilot = 200L,                      # pilot: evenly spaced subset of the draws
            pilot_rf = c(draws = 100L, J = 120L),      # pilot of the rf DFA BART rows
            sec_girf_pair = 0.033,                     # gfc BART: cost per GIRF pair and draw (s)
            J_paths = 50L,                             # stored paths per draw (fans, shocks; linear DFA paths)
            J_dfa_bart = c(rf_adv = 800L, rf_base = 800L, adv = 50L, base = 50L),
            base_ratio = 20L,                          # DFA BART: baseline paths per tilted path
            J_girf = 7500L, J0_modesty = 5000L,
            sec_path = 4.41, block_hours = 6,          # DFA BART: cost per tilted path, hours per block
            probs = c(.05, .16, .5, .84, .95),
            n_kl_bias = 200L, N_kl_bias = c(8192L, 32768L),  # DFA BART: log Z bias pass
            n_kl = 20L, n_kl_paths = 10L, N_kl = c(2048L, 8192L))  # pilot KL check only
if (pilot) SET <- modifyList(SET, list(J_paths = 10L, J_girf = 2560L,
                                       J_dfa_bart = c(rf_adv = SET$pilot_rf[["J"]], rf_base = SET$pilot_rf[["J"]],
                                                      adv = 10L, base = 10L)))
if (smoke) SET <- modifyList(SET, list(nburn = 20L, nthin_lin = 1L, nthin_bart = 1L,
                                       num_trees = 10L, n_theta = 4L, n_chains = 2L, J_paths = 2L,
                                       state_chunk = 2L, n_theta_pilot = 2L, pilot_rf = c(draws = 2L, J = 4L),
                                       J_dfa_bart = c(rf_adv = 4L, rf_base = 4L, adv = 4L, base = 4L),
                                       N = 16L, M = 2L, J_girf = 4L, J0_modesty = 200L,
                                       n_kl_bias = 2L, N_kl_bias = c(32L, 64L),
                                       n_kl = 2L, n_kl_paths = 2L, N_kl = c(32L, 64L)))
stopifnot(SET$n_theta %% SET$n_chains == 0L)
# DFA rows: horizons averaged per variable (res$win), and the quantile levels and
# lower-tail levels stored per draw for the baseline sample of the BART rows
WIN <- list(h1_4 = 1:4, h1_8 = 1:8)
WIN_PROBS <- c(.01, .05, .10, .16, .25, .5, .75, .84, .90, .95, .99)
WIN_TAILS <- c(.01, .05, .10)

# retained draws, tilted paths per draw and number of blocks of draws for a
# scenario row: DFA BART and gfc BART rows are split so that one block runs
# about block_hours; smoke runs use two blocks to exercise the split and the
# merge. Estimation rows: one part per chain.
row_plan <- function(sl) {
  if (sl$scen == "est") return(list(B = SET$n_theta, J = NA_integer_, blocks = SET$n_chains))
  narr <- sub("^.*_", "", sl$scen)
  B <- if (!pilot) SET$n_theta else
    min(SET$n_theta, if (sl$sample == "dfa" && sl$mean == "bart" && narr == "rf") SET$pilot_rf[["draws"]] else SET$n_theta_pilot)
  n_blocks <- function(hours) min(B, if (smoke) 2L else max(1L, as.integer(ceiling(hours / SET$block_hours))))
  if (sl$sample == "dfa" && sl$mean == "bart") {
    path <- sub("5$", "", sub("_.*$", "", sl$scen))
    J <- unname(SET$J_dfa_bart[if (narr == "rf") paste0("rf_", path) else path])
    return(list(B = B, J = J, blocks = n_blocks(J * B * SET$sec_path / 3600)))
  }
  if (sl$sample == "gfc" && sl$mean == "bart")         # cost is the GIRF pairs of all draws
    return(list(B = B, J = SET$J_paths, blocks = n_blocks(SET$J_girf * B * SET$sec_girf_pair / 3600)))
  list(B = B, J = SET$J_paths, blocks = 1L)
}
if (list_tasks || list_est) {                          # task list for an array: "<row> <part>", merges last
  rows <- which(if (list_est) grid.all$scen == "est" else grid.all$scen != "est")
  K <- vapply(rows, function(r) row_plan(grid.all[r, ])$blocks, integer(1))
  for (i in seq_along(rows)) if (K[i] == 1L) cat(rows[i], "all\n") else for (k in seq_len(K[i])) cat(rows[i], k, "\n")
  for (i in seq_along(rows)) if (K[i] > 1L) cat(rows[i], "merge\n")
  quit(save = "no")
}
plan <- row_plan(run.sl)
part <- if (part_arg %in% c("all", "merge", "shocks")) part_arg else suppressWarnings(as.integer(part_arg))
is_est <- run.sl$scen == "est"
if (!(is.character(part) || (is.integer(part) && !is.na(part))))
  stop("part: 'all', a number, 'merge' or 'shocks'")
if (identical(part, "shocks") && !is_est) stop("part 'shocks' applies to estimation rows")
if (plan$blocks == 1L && !identical(part, "all")) stop("row ", run, " runs whole (part 'all')")
if (is.integer(part) && (part < 1L || part > plan$blocks))
  stop("row ", run, " runs in ", plan$blocks, " parts: 1..", plan$blocks, " or 'merge'")
if (!is_est && plan$blocks > 1L && identical(part, "all"))
  stop("row ", run, " runs in ", plan$blocks, " blocks: part 1..", plan$blocks, " or 'merge'")

save.dir <- if (smoke) Sys.getenv("NSST_CF_OUT") else "results_cf"
if (!nzchar(save.dir)) stop("smoke mode needs NSST_CF_OUT")
dir.create(file.path(save.dir, "est"), recursive = TRUE, showWarnings = FALSE)
est.file <- file.path(save.dir, "est", paste0(est.spec, ".rda"))
if (pilot && run.sl$scen == "est") stop("pilot mode runs scenario rows only")
out.env <- Sys.getenv("NSST_CF_OUTDIR")
if (nzchar(out.env) && pilot) stop("NSST_CF_OUTDIR does not apply to the pilot")
out.dir <- if (pilot) file.path(save.dir, "pilot") else if (nzchar(out.env)) out.env else save.dir
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
shocks.file <- file.path(save.dir, "est", paste0(est.spec, "_shocks.rda"))
file.dir <- if (identical(part, "shocks")) shocks.file else if (run.sl$scen == "est") est.file else
  file.path(out.dir, paste0(run.spec, ".rda"))
blk.dir <- file.path(out.dir, "blocks")
part_file <- function(k) file.path(blk.dir, sprintf("%s_b%02d.rda", run.spec, k))
chain_file <- function(k) file.path(save.dir, "est", "chains", sprintf("%s_c%02d.rda", est.spec, k))
if (is_est && is.integer(part)) {
  dir.create(dirname(chain_file(part)), showWarnings = FALSE)
  if (file.exists(chain_file(part))) stop("File already exists.")
} else if (is.integer(part)) {
  dir.create(blk.dir, showWarnings = FALSE)
  if (file.exists(part_file(part))) stop("File already exists.")
} else if (file.exists(file.dir)) stop("File already exists.")

# ------------------------------------------------------------------------------
# data and block ordering
source("func_data.R"); invisible(list2env(data_cf(), environment()))   # Yraw (mts), scen_mat, scen_add
Ydata <- matrix(as.numeric(Yraw), nrow(Yraw),
                dimnames = list(rownames(Yraw), colnames(Yraw)))
var_orig <- colnames(Ydata)
if (smoke) {                                           # stationary VAR(1), same shape
  set.seed(1)
  for (t in 2:nrow(Ydata)) Ydata[t, ] <- 0.5 * Ydata[t - 1, ] + rnorm(ncol(Ydata))
}

FIN_BLOCK <- c("MR", "GS1", "GS10", "EBP", "NFCI", "EXUSUKx", "SP500")
stopifnot(is.matrix(Ydata), all(is.finite(Ydata)), !anyDuplicated(var_orig),
          all(FIN_BLOCK %in% var_orig), !("FEDFUNDS" %in% FIN_BLOCK),
          !anyNA(as.Date(rownames(Ydata))))
# recursive ordering macro | EBP | FEDFUNDS | other financial (see header)
stopifnot("FEDFUNDS" %in% var_orig, "EBP" %in% FIN_BLOCK)
SHOCK_GROUPS <- list(macro = setdiff(var_orig, c(FIN_BLOCK, "FEDFUNDS")),
                     credit = "EBP", policy = "FEDFUNDS",
                     financial = setdiff(intersect(var_orig, FIN_BLOCK), "EBP"))
var_ord <- unlist(SHOCK_GROUPS, use.names = FALSE)
stopifnot(setequal(var_ord, var_orig), !anyDuplicated(var_ord))
SHOCK_GROUPS <- lapply(SHOCK_GROUPS, match, table = var_ord)  # shock positions
Ydata <- Ydata[, var_ord]
n <- ncol(Ydata)
dates <- as.Date(rownames(Ydata))
stopifnot(all(diff(as.numeric(format(dates, "%Y")) * 4 +
                     (as.numeric(format(dates, "%m")) - 1) / 3) == 1))  # quarterly, no gaps

if (run.sl$sample == "gfc") {
  is_end <- as.Date("2017-10-01"); S <- 8L
} else {
  is_end <- max(dates); S <- 12L
}
oos <- seq(is_end, by = "quarter", length.out = S + 1L)[-1]
Yest_raw <- Ydata[dates <= is_end, , drop = FALSE]
p <- SET$p
stopifnot(nrow(Yest_raw) > 10 * p)

# standardize at the driver level, with outlier-robust moments
rm_est <- robust_moments(Yest_raw); Ymu <- rm_est$mu; Ysd <- rm_est$sd
stopifnot(all(Ysd > 0))
Yest <- scale(Yest_raw, center = Ymu, scale = Ysd)
s0 <- c(t(Yest[nrow(Yest) - 0:(p - 1), , drop = FALSE]))   # embed() lag order

meta <- list(est_spec = est.spec, var_orig = var_orig, var_ord = var_ord,
             fin_block = FIN_BLOCK, shock_groups = SHOCK_GROUPS,
             is_end = is_end,
             Ymu = Ymu, Ysd = Ysd, settings = SET, smoke = smoke)

# ------------------------------------------------------------------------------
# in-sample structural shocks of every retained draw: u_t = H (y_t - F(x_t)) with
# the regular-regime Sigma = Hinv Hinv' of the draw (recursive ordering as in the
# scenarios), standardized data. u: draws x dates x n in shock positions (labels
# meaningful for the single-shock groups only); energy: draws x dates x groups,
# ||u_g,t||^2 / dim(g), 1 in expectation under the regular regime. At dates
# with outlier scales the shocks are in regular-regime units and therefore large.
if (identical(part, "shocks")) {
  if (!file.exists(est.file)) stop("estimation cache missing: run the est row for ", est.spec)
  meta_run <- meta
  load(est.file)                                       # est, meta (as saved)
  stopifnot(identical(meta$var_ord, meta_run$var_ord), identical(meta$is_end, is_end),
            isTRUE(all.equal(meta$Ymu, Ymu, tolerance = 0)), isTRUE(all.equal(meta$Ysd, Ysd, tolerance = 0)),
            est$n == n, est$p == p, est$nsave == SET$n_theta)
  E <- embed(Yest, p + 1L)
  Yt <- E[, 1:n, drop = FALSE]; Xt <- E[, -(1:n), drop = FALSE]
  t_dates <- rownames(Yest)[(p + 1L):nrow(Yest)]
  G <- length(SHOCK_GROUPS)
  u <- array(NA_real_, c(est$nsave, nrow(Yt), n), dimnames = list(paste0("draw", seq_len(est$nsave)), t_dates, var_ord))
  energy <- array(NA_real_, c(est$nsave, nrow(Yt), G), dimnames = list(dimnames(u)[[1]], t_dates, names(SHOCK_GROUPS)))
  shocks_of <- function(th) t(solve(th$Hinv, t(Yt - th$F_batch(Xt))))
  chunks <- if (run.sl$mean == "bart" && !is.null(est$state_chunks)) est$state_chunks$draws else list(seq_len(est$nsave))
  for (dr in chunks) {
    if (run.sl$mean == "lin") ths <- lapply(dr, function(j) theta_lin_draw(est, j)) else {
      est_k <- load_est_states(est, est.file, dr)
      samplers <- rebuild_bart_samplers(est_k)
      ths <- lapply(dr, function(j) theta_bart_draw(est_k, j, samplers))
    }
    for (i in seq_along(dr)) {
      U <- shocks_of(ths[[i]])
      stopifnot(all(is.finite(U)))
      u[dr[i], , ] <- U
      for (k in seq_len(G)) energy[dr[i], , k] <- rowMeans(U[, SHOCK_GROUPS[[k]], drop = FALSE]^2)
    }
  }
  hist_shocks <- list(est_spec = est.spec, u = u, energy = energy,
                      groups = lapply(SHOCK_GROUPS, function(g) var_ord[g]),
                      note = "recursive Cholesky; macro | credit (EBP) | policy (FEDFUNDS) | financial; regular-regime Sigma")
  tmp <- paste0(shocks.file, ".tmp")
  save(hist_shocks, file = tmp)
  stopifnot(file.rename(tmp, shocks.file))
  cat("saved", shocks.file, "|", est$nsave, "draws x", nrow(Yt), "dates\n")
  quit(save = "no")
}

# ------------------------------------------------------------------------------
# stage 1: estimation (cached per sample x mean x var)
if (is_est) {
  eo <- SET$est_opts
  # outlier scales are free at est_opts$ot_dates only; a sample without these
  # dates is estimated without outliers
  in_sample <- eo$ot_dates %in% rownames(Yest)
  stopifnot(all(in_sample) || !any(in_sample))
  outlier <- run.sl$var == "het" && all(in_sample)
  seeds <- vapply(seq_len(SET$n_chains), function(k) spec_seed(paste0(est.spec, "_c", k)), integer(1))
  stopifnot(!anyDuplicated(seeds))
  # outlier scales start flagged at est_opts$ot_init_dates (starting values only)
  ot_init <- if (outlier && all(eo$ot_init_dates %in% rownames(Yest)))
    ot_init_dates(Yest, p, eo$ot_init_dates) else NULL
  ot_collapse <- outlier && eo$ot_collapse
  nsave_chain <- SET$n_theta %/% SET$n_chains
  run_chain <- function(k) {
    if (run.sl$mean == "lin") {
      est <- est_var_lin(Yest, p = p, cons = TRUE, nburn = SET$nburn,
                         nsave = nsave_chain, nthin = SET$nthin_lin, a_prior_mean = 1,
                         seed = seeds[k], outlier = outlier, lin_prior = eo$lin_prior,
                         ot_collapse = ot_collapse, ot_init = ot_init,
                         ot_dates = if (outlier) eo$ot_dates)
    } else {
      est <- est_bart_var(Yest, p = p, nburn = SET$nburn, nsave = nsave_chain,
                          nthin = SET$nthin_bart, num_trees = SET$num_trees,
                          seed = seeds[k], outlier = outlier, lin_block = eo$lin_block,
                          ot_collapse = ot_collapse, ot_init = ot_init,
                          ot_dates = if (outlier) eo$ot_dates)
      est$sampler_list <- NULL                         # external pointers; rebuilt on load
    }
    est
  }
  if (is.integer(part)) {                              # one chain
    est <- run_chain(part); chain_meta <- list(est_spec = est.spec, chain = part, seed = seeds[part], settings = SET)
    tmp <- paste0(chain_file(part), ".tmp")
    save(est, chain_meta, file = tmp)
    stopifnot(file.rename(tmp, chain_file(part)))
    cat("saved", chain_file(part), "\n")
    quit(save = "no")
  }
  keys <- c("p", "nburn", "nthin_lin", "nthin_bart", "num_trees", "n_theta", "n_chains", "est_opts")
  chains <- if (identical(part, "merge")) {
    fs <- vapply(seq_len(SET$n_chains), chain_file, character(1))
    if (!all(file.exists(fs))) stop("missing chains: ", paste(basename(fs[!file.exists(fs)]), collapse = ", "))
    lapply(seq_along(fs), function(k) {
      e <- new.env(); load(fs[k], envir = e)
      stopifnot(identical(e$chain_meta$est_spec, est.spec), e$chain_meta$chain == k,
                e$chain_meta$seed == seeds[k], identical(e$chain_meta$settings[keys], SET[keys]))
      e$est
    })
  } else lapply(seq_len(SET$n_chains), run_chain)
  est <- pool_est_chains(chains); rm(chains)
  stopifnot(est$nsave == SET$n_theta)
  # agreement of the chains: conditional mean at the forecast origin and log
  # error variances per variable
  samplers <- if (run.sl$mean == "bart") rebuild_bart_samplers(est) else NULL
  F0 <- t(vapply(seq_len(est$nsave), function(j) {
    th <- if (run.sl$mean == "lin") theta_lin_draw(est, j) else theta_bart_draw(est, j, samplers)
    c(th$F_batch(matrix(s0, 1)))
  }, numeric(n)))
  fn <- cbind(F0, log(t(apply(est$Sigma_store, 1, diag))))
  colnames(fn) <- c(paste0("F0_", var_ord), paste0("lsig_", var_ord))
  meta$chain_diag <- chain_rhat(fn, est$chain)
  rm(samplers)
  meta$seed <- seeds
  meta$ot_init <- ot_init
  meta$outlier <- outlier
  save_est_cache(est, meta, est.file, chunk = SET$state_chunk)
  cat("saved", est.file, "|", SET$n_chains, "chains x", nsave_chain, "draws\n")
  if (!is.null(meta$chain_diag)) {
    cd <- meta$chain_diag
    cat("R-hat above 1.05:", sum(cd$rhat > 1.05), "of", nrow(cd), "| smallest ESS", round(min(cd$ess)), "\n")
    print(head(cd[order(-cd$rhat), ], 6), row.names = FALSE, digits = 3)
  } else cat("chain diagnostics not computed (posterior package missing or one chain)\n")
  quit(save = "no")
}

# ------------------------------------------------------------------------------
# stage 2: scenario rows
if (!file.exists(est.file)) stop("estimation cache missing: run the est row for ", est.spec)
meta_run <- meta
load(est.file)                                         # est, meta (as saved)
stopifnot(identical(meta$var_ord, meta_run$var_ord), identical(meta$is_end, is_end),
          isTRUE(all.equal(meta$Ymu, Ymu, tolerance = 0)),
          isTRUE(all.equal(meta$Ysd, Ysd, tolerance = 0)),
          identical(meta$smoke, smoke), est$n == n, est$p == p,
          identical(meta$settings[c("p", "nburn", "nthin_lin", "nthin_bart", "num_trees", "n_theta", "n_chains", "est_opts")],
                    SET[c("p", "nburn", "nthin_lin", "nthin_bart", "num_trees", "n_theta", "n_chains", "est_opts")]),
          est$nsave == SET$n_theta)

# retained draws used by this row (the pilot uses an evenly spaced subset)
idx <- seq_len(est$nsave)
if (pilot) idx <- idx[unique(round(seq(1, length(idx), length.out = plan$B)))]
theta_ids <- paste0("draw", idx)
B <- length(idx)
dfa_bart <- run.sl$sample == "dfa" && run.sl$mean == "bart"
n_blk <- plan$blocks
idx_blk <- unname(split(seq_len(B), ceiling(seq_len(B) * n_blk / B)))  # contiguous, near-equal
dsel_kl <- unique(round(seq(1, B, length.out = min(SET$n_kl_bias, B))))  # draws of the KL bias pass
dsel_klp <- unique(round(seq(1, B, length.out = min(SET$n_kl, B))))      # draws of the pilot KL check

# parameter draws: all of them for a whole row; for a BART block only its
# draws, for a merge only those the merge evaluates (BART tree states are
# loaded per draw from the cache chunks)
need <- if (is.integer(part)) idx_blk[[part]] else if (identical(part, "merge"))
  sort(unique(c(1L, if (dfa_bart) (if (pilot) dsel_klp else dsel_kl)))) else seq_len(B)
thetas <- vector("list", B)
if (run.sl$mean == "lin") {
  thetas[need] <- lapply(idx[need], function(j) theta_lin_draw(est, j))
} else {
  est <- load_est_states(est, est.file, idx[need])
  samplers <- rebuild_bart_samplers(est)
  thetas[need] <- lapply(idx[need], function(j) theta_bart_draw(est, j, samplers))
}

# restriction specs (standardized units; Omega = 0 is hard, native)
std <- function(x, v) (x - Ymu[v]) / Ysd[v]
sel_rows <- function(pos) {                            # unit rows at positions pos
  R <- matrix(0, length(pos), n)
  R[cbind(seq_along(pos), pos)] <- 1
  R
}
held_at_own_law <- function(pos)                       # shock rows u_pos ~ N(0, I)
  list(Ru = sel_rows(pos), ru = rep(0, length(pos)), Ou = diag(length(pos)))
spec_unc <- list(S = S, perh = vector("list", S), cross = list())
spec <- spec_unc
if (run.sl$sample == "dfa") {
  path <- sub("_.*$", "", run.sl$scen); narr <- sub("^.*_", "", run.sl$scen)
  scen_key <- c(base = "baseline", adv = "adverse")[[sub("5$", "", path)]]
  r_raw <- scen_mat[scen_key, 1:S, , drop = TRUE]
  stopifnot(identical(as.Date(rownames(r_raw)), oos), all(colnames(r_raw) %in% var_orig))
  if (endsWith(path, "5")) {                           # house prices and equity prices as well
    add <- scen_add[scen_key, 1:S, , drop = TRUE]
    stopifnot(identical(rownames(add), rownames(r_raw)), all(colnames(add) %in% var_orig),
              all(is.na(r_raw[, colnames(add)])), !anyNA(add))
    r_raw[, colnames(add)] <- add
  }
  # Omega: the model's one-step-ahead forecast error variance of the restricted
  # variable, the posterior median over all retained draws of the diagonal of
  # the regular-regime Sigma (standardized units); fixed across horizons and
  # draws, so that the scenario distribution does not change with the draw
  omega_fc <- setNames(apply(est$Sigma_store, 2:3, median)[cbind(1:n, 1:n)], var_ord)
  stopifnot(dim(est$Sigma_store)[1] == est$nsave, all(omega_fc > 0))
  held <- switch(narr, rf = integer(0),
                 mac = unlist(SHOCK_GROUPS[c("credit", "policy", "financial")]),
                 nopol = SHOCK_GROUPS$policy, nocred = SHOCK_GROUPS$credit,
                 stop("unknown narrative ", narr))
  for (h in 1:S) {
    v <- colnames(r_raw)[!is.na(r_raw[h, ])]
    spec$perh[[h]] <- if (length(held)) held_at_own_law(sort(held)) else list()
    if (length(v)) spec$perh[[h]] <- c(spec$perh[[h]], list(
      Ry = sel_rows(match(v, var_ord)), ry = std(r_raw[h, v], v),
      Oy = diag(omega_fc[v], length(v))))
    if (!length(spec$perh[[h]])) spec$perh[h] <- list(NULL)
  }
  scenario <- list(r_raw = r_raw, path = path, narrative = narr,
                   held = var_ord[held], omega_fc = omega_fc)
} else {
  k <- as.numeric(sub("^(rf|st)", "", run.sl$scen))
  stopifnot(is.finite(k), as.character(oos[1]) %in% rownames(Ydata))
  nfci_raw <- Ydata[as.character(oos[1]), "NFCI"] + k  # 2018Q1 value + k
  spec$perh[[1]] <- list(Ry = sel_rows(match("NFCI", var_ord)),
                         ry = std(nfci_raw, "NFCI"), Oy = matrix(0, 1, 1))
  if (startsWith(run.sl$scen, "st"))                   # macro and policy shocks keep N(0, 1)
    spec$perh[[1]] <- c(spec$perh[[1]],
                        held_at_own_law(c(SHOCK_GROUPS$macro, SHOCK_GROUPS$policy)))
  scenario <- list(nfci_raw = nfci_raw, k = k, structural = startsWith(run.sl$scen, "st"))
}

# ------------------------------------------------------------------------------
# the tilt per retained draw (Option 2), in blocks of draws for long rows.
# A part covers the draws idx_blk[[k]]: J tilted paths per draw and J_paths
# unconditional paths per draw (stored: the first J_paths tilted paths per
# draw), shock summaries over all paths, z and log Zhat of every tilted path,
# for DFA BART rows the per-draw moments of the GIRF (tilted paths and a
# fast-path baseline sample of base_ratio x J paths), and for gfc rows the
# GIRF chunk of these draws (girf_expectation with the parameter offset of
# the block, so the streams match a single call over all draws) and the
# modesty statistic per draw.
J_s <- plan$J
stopifnot(J_s >= SET$J_paths)
ord <- match(var_orig, var_ord)

# which shocks deliver the paths, per retained draw (block-recursive Cholesky,
# shock units; the same summaries for the unconditional paths as reference):
#   u_mean   B x S x n   mean structural shock (labels meaningful for the
#                        single-shock groups policy and credit only)
#   energy   B x S x G   mean ||u_g,h||^2 / dim(g): 1 under the model's own law,
#                        invariant to the ordering within a group
#   contrib  B x S x n x G  mean innovation of each variable from group g,
#                        Hinv[, g] u_g, raw units, original variable order. An
#                        innovation decomposition per horizon; with nonlinear
#                        propagation it is not a decomposition of the levels.
shock_summary <- function(out, th) {
  Bk <- length(th); G <- length(SHOCK_GROUPS)
  u_mean <- array(NA_real_, c(Bk, S, n)); energy <- array(NA_real_, c(Bk, S, G))
  contrib <- array(NA_real_, c(Bk, S, n, G))
  for (b in seq_len(Bk)) {
    U <- out$U[out$theta_id == b, , , drop = FALSE]
    stopifnot(dim(U)[1] >= 1L, all(is.finite(U)))
    Hinv <- th[[b]]$Hinv
    u_mean[b, , ] <- apply(U, c(2, 3), mean)
    for (k in seq_len(G)) {
      g <- SHOCK_GROUPS[[k]]
      energy[b, , k] <- apply(U[, , g, drop = FALSE]^2, 2, sum) / (dim(U)[1] * length(g))
      ub <- matrix(u_mean[b, , g], S)                  # S x |g| (linear in u: mean first)
      contrib[b, , , k] <- sweep(ub %*% t(Hinv[, g, drop = FALSE]), 2, Ysd, "*")[, ord]
    }
  }
  list(u_mean = u_mean, energy = energy, contrib = contrib)
}

# averages over the windows WIN: paths x n x windows from paths x S x n
win_avg <- function(Y) vapply(WIN, function(H) colMeans(aperm(Y[, H, , drop = FALSE], c(2, 1, 3))),
                              matrix(0, dim(Y)[1], dim(Y)[3]))
# per variable and window: quantiles at WIN_PROBS, means of the values at or
# below the WIN_TAILS quantiles, mean and SD (n x windows x statistics)
WIN_STATS <- c(paste0("q", WIN_PROBS), paste0("tail", WIN_TAILS), "mean", "sd")
win_stats <- function(A) {
  out <- apply(A, c(2, 3), function(x) {
    qt <- quantile(x, WIN_TAILS, names = FALSE)
    c(quantile(x, WIN_PROBS, names = FALSE), vapply(qt, function(q) mean(x[x <= q]), numeric(1)), mean(x), sd(x))
  })
  aperm(out, c(2, 3, 1))
}

run_part <- function(k) {
  ib <- idx_blk[[k]]; th <- thetas[ib]
  set.seed(spec_seed(if (n_blk == 1L) run.tag else paste0(run.tag, "_blk", k)))
  t0 <- Sys.time()
  out_s <- SF_PGAS_OUTER(th, spec, s0, N = SET$N, M = SET$M, J_per_theta = J_s)
  out_b <- SF_PGAS_OUTER(th, spec_unc, s0, N = SET$N, M = SET$M, J_per_theta = SET$J_paths)
  keep <- unlist(lapply(seq_along(ib), function(j) which(out_s$theta_id == j)[seq_len(SET$J_paths)]))
  pt <- list(k = k, draws = ib, J = J_s,
             Ys = out_s$Y[keep, , , drop = FALSE], Yb = out_b$Y,
             path_draw = ib[out_s$theta_id[keep]], path_draw0 = ib[out_b$theta_id],
             Z = out_s$Z, logZ = out_s$logZ, z_draw = ib[out_s$theta_id],
             shocks_s = shock_summary(out_s, th), shocks_b = shock_summary(out_b, th))
  if (dfa_bart) {
    # GIRF moments: tilted means from all J paths; the unconditional baseline
    # takes the dispatcher's fast path (one forward pass per path, about 1/400
    # of a tilted path), so it gets base_ratio x J paths in a separate pass
    # that keeps per-draw moments only
    J_base <- SET$base_ratio * J_s
    set.seed(spec_seed(paste0(run.tag, "_base", if (n_blk > 1L) k)))
    pt$ms <- pt$vs <- pt$mb <- pt$vb <- array(NA_real_, c(length(ib), S, n))
    pt$win_s <- win_avg(out_s$Y)                       # every tilted path, in the order of Z
    pt$win_b <- array(NA_real_, c(length(ib), n, length(WIN), length(WIN_STATS)))
    for (j in seq_along(ib)) {
      Ys <- out_s$Y[out_s$theta_id == j, , , drop = FALSE]
      pre_b <- PRECOMPUTE(th[[j]], spec_unc)
      stopifnot(DISPATCH(pre_b))
      Yb <- SF_PGAS(th[[j]], pre_b, s0, N = SET$N, M = SET$M, J = J_base)$Y
      pt$ms[j, , ] <- apply(Ys, c(2, 3), mean); pt$vs[j, , ] <- apply(Ys, c(2, 3), var)
      pt$mb[j, , ] <- apply(Yb, c(2, 3), mean); pt$vb[j, , ] <- apply(Yb, c(2, 3), var)
      pt$win_b[j, , , ] <- win_stats(win_avg(Yb))
    }
    pt$J_base <- J_base
  }
  if (run.sl$sample == "gfc") {
    pt$girf <- girf_expectation(theta_ids[ib], th, s0, spec, spec_unc,
                                settings = list(J = SET$J_girf, N = SET$N, M = SET$M,
                                                paired = TRUE, probs = SET$probs),
                                seed = spec_seed(paste0(run.tag, "_girf")),
                                parameter_offset = ib[1] - 1L)
    set.seed(spec_seed(paste0(run.tag, "_modesty", if (n_blk > 1L) k)))
    pt$modesty <- t(vapply(th, function(tj) {
      ms <- MODESTY_STAT(tj, PRECOMPUTE(tj, spec), s0, J0 = SET$J0_modesty)
      c(stat = ms$stat, df = ms$df, pval = ms$pval)
    }, numeric(3)))
  }
  pt$runtime_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  pt
}

if (is.integer(part)) {                                # one block of a split row
  pt <- run_part(part)
  tmp <- paste0(part_file(part), ".tmp")
  save(pt, file = tmp)
  stopifnot(file.rename(tmp, part_file(part)))
  cat("saved", part_file(part), "| draws", min(pt$draws), "-", max(pt$draws),
      "| minutes", round(pt$runtime_min, 1), "\n")
  quit(save = "no")
}

t_merge <- Sys.time()
parts <- if (identical(part, "merge")) {
  fs <- vapply(seq_len(n_blk), part_file, character(1))
  if (!all(file.exists(fs))) stop("missing blocks: ", paste(basename(fs[!file.exists(fs)]), collapse = ", "))
  lapply(fs, function(f) { e <- new.env(); load(f, envir = e); e$pt })
} else lapply(seq_len(n_blk), run_part)
stopifnot(identical(unlist(lapply(parts, `[[`, "draws")), seq_len(B)),
          all(vapply(parts, `[[`, integer(1), "J") == J_s))

bind_first <- function(xs) {                           # bind arrays along the first dimension
  d <- dim(xs[[1]])
  m <- do.call(rbind, lapply(xs, function(x) matrix(x, dim(x)[1])))
  array(m, c(nrow(m), d[-1]))
}
pick <- function(nm) lapply(parts, `[[`, nm)
Ys <- bind_first(pick("Ys")); Yb <- bind_first(pick("Yb"))
path_draw <- unlist(pick("path_draw")); path_draw0 <- unlist(pick("path_draw0"))
stopifnot(identical(path_draw, path_draw0))
Zall <- do.call(rbind, pick("Z")); logZall <- unlist(pick("logZ")); z_draw <- unlist(pick("z_draw"))
shock_bind <- function(side) {
  s <- lapply(parts, `[[`, side)
  list(u_mean = bind_first(lapply(s, `[[`, "u_mean")),
       energy = bind_first(lapply(s, `[[`, "energy")),
       contrib = bind_first(lapply(s, `[[`, "contrib")))
}
name_shocks <- function(x) {
  dimnames(x$u_mean) <- list(theta_ids, as.character(oos), var_ord)
  dimnames(x$energy) <- list(theta_ids, as.character(oos), names(SHOCK_GROUPS))
  dimnames(x$contrib) <- list(theta_ids, as.character(oos), var_orig, names(SHOCK_GROUPS))
  x
}
shocks <- list(scenario = name_shocks(shock_bind("shocks_s")),
               unconditional = name_shocks(shock_bind("shocks_b")),
               groups = lapply(SHOCK_GROUPS, function(g) var_ord[g]),
               note = "recursive Cholesky; macro | credit (EBP) | policy (FEDFUNDS) | financial")

# expected response, scenario minus unconditional
lin_tilt <- NULL
if (run.sl$sample == "gfc") {
  girf <- girf_bind_chunks(pick("girf"))
  stopifnot(identical(girf$parameter_ids, theta_ids))
} else if (run.sl$mean == "lin") {
  # linear-Gaussian draws: both predictive means (and the KL) in closed form
  # the path covariance of each draw gives the exact mean and SD of the window
  # averages under both laws; only these are kept
  win_lin <- function(lt) {                            # n x windows x (mean, sd)
    out <- array(NA_real_, c(n, length(WIN), 2))
    for (w in seq_along(WIN)) for (i in 1:n) {
      a <- numeric(n * S); a[(WIN[[w]] - 1L) * n + i] <- 1 / length(WIN[[w]])
      out[i, w, ] <- c(mean(lt$mean[WIN[[w]], i]), sqrt(sum(a * (lt$cov %*% a))))
    }
    out
  }
  zero <- array(0, c(B, S, n)); ms <- mb <- zero
  lin_tilt <- vector("list", B)
  win_ls <- win_lb <- array(NA_real_, c(B, n, length(WIN), 2))
  for (b in seq_len(B)) {
    lt <- linear_tilt(thetas[[b]], spec, s0, cov = TRUE)
    lb <- linear_tilt(thetas[[b]], spec_unc, s0, cov = TRUE)
    ms[b, , ] <- lt$mean; mb[b, , ] <- lb$mean
    win_ls[b, , , ] <- win_lin(lt); win_lb[b, , , ] <- win_lin(lb)
    lin_tilt[[b]] <- lt[c("mean", "KL", "q")]
  }
  girf <- girf_unequal(ms, zero, 2L, mb, zero, 2L, theta_ids, SET$probs, exact = matrix(FALSE, S, n))
  girf$J <- NULL
  girf$sampling <- "closed form per draw (no simulation)"
  girf$estimator <- "contrast of tilted and unconditional predictive means, exact per draw (linear-Gaussian closed form)"
} else {
  girf <- girf_unequal(bind_first(pick("ms")), bind_first(pick("vs")), J_s,
                       bind_first(pick("mb")), bind_first(pick("vb")), parts[[1]]$J_base,
                       theta_ids, SET$probs, exact = matrix(FALSE, S, n))
  girf$sampling <- "independent scenario (SF_PGAS) and baseline (fast path) samples, J_base = base_ratio x J"
  girf$estimator <- "contrast of tilted and unconditional predictive means (unpaired)"
}

# plausibility: KL for soft scenarios, pooled over all
# (draw, path) pairs and per draw; modesty per draw for hard rows. nu does not
# depend on theta (Lt and Omega are built from the spec alone). Linear rows:
# exact KL per draw (linear_tilt); the pooled KL is their mean.
nu <- PRECOMPUTE(thetas[[1]], spec)$nu
kl_bias <- NULL
if (all(diag(nu$Omega) > 0) && !is.null(lin_tilt)) {
  klb <- vapply(lin_tilt, `[[`, numeric(1), "KL"); q <- lin_tilt[[1]]$q
  stopifnot(all(is.finite(klb)), q == length(nu$r))
  plausibility <- list(type = "KL", method = "closed form per draw", KL = mean(klb),
                       KL_per_q = mean(klb) / q, coin_bias = COIN_BIAS(mean(klb) / q), se = 0, q = q,
                       per_draw = cbind(KL = klb, se = 0))
} else if (all(diag(nu$Omega) > 0)) {
  kl <- KL_PLAUSIBILITY(Zall, logZall, nu)
  kl_draw <- t(vapply(seq_len(B), function(b) {
    k <- KL_PLAUSIBILITY(Zall[z_draw == b, , drop = FALSE], logZall[z_draw == b], nu)
    c(KL = k$KL, se = k$se)
  }, numeric(2)))
  plausibility <- list(type = "KL", method = "SF_PGAS warm-start log Zhat at N (biased upward)",
                       KL = kl$KL, KL_per_q = kl$KL_per_q,
                       coin_bias = kl$coin_bias, se = kl$se, q = kl$q,
                       summands = kl$summands, per_draw = kl_draw)
  # bias of the pooled KL from log Zhat at N: on the first path of n_kl_bias
  # evenly spaced draws, log Zhat at each N_kl_bias on the stored z; the KL
  # from the warm start minus the KL at the largest N on the same z is the
  # estimated bias at N, so KL - bias is a tighter (still upward-biased) value
  if (!pilot) {
    set.seed(spec_seed(paste0(run.tag, "_klbias")))
    dsel <- dsel_kl
    rows <- vapply(dsel, function(b) which(z_draw == b)[1], integer(1))
    lz <- matrix(NA_real_, length(rows), length(SET$N_kl_bias),
                 dimnames = list(NULL, paste0("N", SET$N_kl_bias)))
    for (i in seq_along(rows)) {
      pre_b <- PRECOMPUTE(thetas[[dsel[i]]], spec)
      for (k in seq_along(SET$N_kl_bias))
        lz[i, k] <- SMC_PASS(thetas[[dsel[i]]], pre_b, Zall[rows[i], ], SET$N_kl_bias[k], s0)$logZ
    }
    lz <- cbind(warm_start = logZall[rows], lz)
    kl_sub <- t(vapply(colnames(lz), function(k) {
      x <- KL_PLAUSIBILITY(Zall[rows, , drop = FALSE], lz[, k], nu)
      c(KL = x$KL, se = x$se)
    }, numeric(2)))
    d <- lz[, ncol(lz)] - lz[, 1]                     # log Zhat at N_ref minus at N, per path
    bias <- mean(d); bias_se <- sd(d) / sqrt(length(d))  # upward bias of the KL at N
    kl_bias <- list(draws = dsel, rows = rows, logZ = lz, KL_subsample = kl_sub,
                    bias = bias, bias_se = bias_se, N_ref = max(SET$N_kl_bias),
                    KL_adjusted = kl$KL - bias,
                    note = "KL_adjusted = pooled KL minus the estimated bias of log Zhat at N relative to N_ref; still an upper bound in expectation")
  }
} else {
  stopifnot(run.sl$sample == "gfc")                    # modesty per draw, computed in the parts
  plausibility <- list(type = "modesty", per_draw = do.call(rbind, pick("modesty")))
  stopifnot(nrow(plausibility$per_draw) == B)
}

# pilot KL check (DFA): log Zhat on the stored z of n_kl evenly spaced draws,
# the first n_kl_paths paths each, from fresh SMC passes at N (a second replicate besides
# the SF_PGAS warm start) and at each N_kl; KL from each column on the same z
kl_check <- NULL
if (pilot && run.sl$sample == "dfa" && is.null(lin_tilt)) {
  set.seed(spec_seed(paste0(run.tag, "_kl")))
  Ns <- c(SET$N, SET$N_kl)
  sub <- unlist(lapply(dsel_klp, function(b) head(which(z_draw == b), SET$n_kl_paths)))
  lz <- matrix(NA_real_, length(sub), length(Ns), dimnames = list(NULL, paste0("N", Ns)))
  secs <- setNames(numeric(length(Ns)), colnames(lz))
  for (b in unique(z_draw[sub])) {
    pre_b <- PRECOMPUTE(thetas[[b]], spec)
    for (i in which(z_draw[sub] == b)) for (k in seq_along(Ns)) {
      tk <- Sys.time()
      lz[i, k] <- SMC_PASS(thetas[[b]], pre_b, Zall[sub[i], ], Ns[k], s0)$logZ
      secs[k] <- secs[k] + as.numeric(difftime(Sys.time(), tk, units = "secs"))
    }
  }
  lz <- cbind(warm_start = logZall[sub], lz)
  kl_N <- t(vapply(colnames(lz), function(k) {
    x <- KL_PLAUSIBILITY(Zall[sub, , drop = FALSE], lz[, k], nu)
    c(KL = x$KL, se = x$se, KL_per_q = x$KL_per_q)
  }, numeric(3)))
  kl_check <- list(rows = sub, theta_id = z_draw[sub], logZ = lz, KL = kl_N,
                   var_logZ_N = var(lz[, 1] - lz[, 2]) / 2,  # two independent passes at N
                   secs_per_pass = secs / length(sub))
}

# ------------------------------------------------------------------------------
# back to raw units and the original variable order
to_raw <- function(Y) {
  stopifnot(all(is.finite(Y)))
  for (i in 1:n) Y[, , i] <- Y[, , i] * Ysd[i] + Ymu[i]
  Y <- Y[, , ord, drop = FALSE]
  dimnames(Y) <- list(NULL, as.character(oos), var_orig)
  Y
}
scale_g <- function(G, lead) {                         # last two dims S x n, scale only
  d <- dim(G); G <- array(G, c(prod(d[-c(length(d) - 1, length(d))]), S, n))
  for (i in 1:n) G[, , i] <- G[, , i] * Ysd[i]
  G <- G[, , ord, drop = FALSE]
  array(G, d, dimnames = c(lead, list(as.character(oos), var_orig)))
}
girf_raw <- list(
  girf_mean = scale_g(girf$girf_mean, list(theta_ids)),
  point_estimate = scale_g(array(girf$point_estimate, c(1, S, n)), list(NULL))[1, , ],
  posterior_quantiles = scale_g(girf$posterior_quantiles, list(paste0("q", SET$probs)))
)

# window averages (DFA rows), raw units and original variable order
win <- NULL
if (run.sl$sample == "dfa") {
  win_raw <- function(A, loc, scl) {                   # variables in the second dimension
    A <- A[, ord, , , drop = FALSE]; d <- dim(A)
    mu <- Ymu[ord]; sdv <- Ysd[ord]
    for (i in 1:n) {
      A[, i, , scl] <- A[, i, , scl] * sdv[i]
      A[, i, , loc] <- A[, i, , loc] * sdv[i] + mu[i]
    }
    A
  }
  if (run.sl$mean == "lin") {
    dn <- list(theta_ids, var_orig, names(WIN), c("mean", "sd"))
    ws <- win_raw(win_ls, 1L, 2L); wb <- win_raw(win_lb, 1L, 2L)
    dimnames(ws) <- dimnames(wb) <- dn
    win <- list(windows = WIN, scenario = ws, unconditional = wb,
                note = "exact per-draw mean and SD of the window averages (Gaussian given the draw)")
  } else {
    wsp <- do.call(rbind, lapply(pick("win_s"), function(x) matrix(x, dim(x)[1])))
    wsp <- array(wsp, c(nrow(wsp), n, length(WIN), 1L))
    ws <- win_raw(wsp, 1L, integer(0))[, , , 1L, drop = TRUE]
    dimnames(ws) <- list(NULL, var_orig, names(WIN))
    loc <- which(WIN_STATS != "sd"); scl <- which(WIN_STATS == "sd")
    wb <- win_raw(bind_first(pick("win_b")), loc, scl)
    dimnames(wb) <- list(theta_ids, var_orig, names(WIN), WIN_STATS)
    stopifnot(nrow(ws) == length(z_draw))
    win <- list(windows = WIN, scenario = ws, draw = z_draw, unconditional = wb,
                note = "scenario: window averages of every tilted path (draw = parameter draw of the path); unconditional: per-draw statistics of the baseline sample")
  }
}

runtime_parts <- vapply(parts, `[[`, numeric(1), "runtime_min")
res <- list(spec_id = run.spec, grid_row = run.sl, est_spec = est.spec,
            seed = spec_seed(run.tag), est_seed = meta$seed, meta = meta,
            scenario = scenario, spec = spec, J = J_s, blocks = n_blk,
            yf = to_raw(Ys), yf0 = to_raw(Yb), theta_id = path_draw, win = win,
            girf_raw = girf_raw, girf = girf,
            max_inflation = girf$max_inflation, plausibility = plausibility, kl_bias = kl_bias,
            shocks = shocks, pilot = pilot, kl_check = kl_check,
            runtime_parts_min = runtime_parts,
            runtime_min = sum(runtime_parts) + as.numeric(difftime(Sys.time(), t_merge, units = "mins")))
tmp <- paste0(file.dir, ".tmp")
save(res, file = tmp)
stopifnot(file.rename(tmp, file.dir))
cat("saved", file.dir, "| max inflation", signif(girf$max_inflation, 3), "\n")
