# ------------------------------------------------------------------------------
# est_girf.R — structural and restricted GIRFs of a US financial shock on the
# NSST machinery.
#
# Usage: Rscript est_girf.R <row> [<part>]   (no argument or a bad row prints the grid)
#        Rscript est_girf.R tasks_est        (task list of the estimation rows: "<row> <part>")
# part (estimation rows only): "all" (default) runs the chains in turn and
# pools them, 1..n_chains runs one chain into results_irf/est/chains/, "merge"
# pools the chains into the cache.
#
# Two kinds of rows, one grid (as in est_cf.R):
#   scen == "est"  estimate the model once per mean, as n_chains chains
#                  pooled in chain order, and cache the retained draws in
#                  results_irf/est/ (BART: tree states, samplers rebuilt on
#                  load);
#   other rows     load that cache and compute one GIRF: shock size d, variant
#                  (sgirf / rgirf), batch of histories.
#
# Identification (paper Sec. "Spillovers and Spillbacks"): recursive Cholesky
# in the data order macro (incl. foreign GDP) | EBP | FEDFUNDS | other
# financial; the EBP innovation is the financial shock. The data file is
# already in this order (checked below).
#
# Variants (paper App. "Variants of GIRFs"):
#   sgirf  structural GIRF: u_EBP,1 = d vs d0 = 0; all other shocks keep
#          N(0, 1) at every horizon (common random numbers across the pair).
#   rgirf  restricted GIRF ("no spillovers"): as sgirf, plus foreign variables
#          (EARGDP, UKRGDP, USDEUR, EXUSUKx) pinned at the baseline path at
#          every horizon; all domestic shocks keep their unconditional law
#          (shared with the baseline), the foreign shocks drive.
# Shock sizes d in {-6, -3, -2, -1, -0.5, 0.5, 1, 2, 3, 6} structural SDs;
# responses are reported divided by d in the output script. The sizes
# {-6, -2, -0.5, 0.5, 2} form a second block of grid rows after the first.
#
# Histories: every tau with p lags available (tau = p, ..., T), split into
# four round-robin batches (grid.batch); the time average over ALL histories
# is formed when the batches are combined (girf_time_average on the
# concatenated per-history arrays; each row also reports its own batch
# average). Per draw and history the GIRF is the mean contrast over J pairs
# (func_girf-app.R: recursive substitution with common random numbers, the
# exact special case of Algorithm 1 for shock restrictions; the per-pair
# contrast is the Rao-Blackwellised value).
#
# Bands: type-7 posterior quantiles across the retained draws of the per-draw
# time-averaged expected response (uncorrected); the Gaussian-equivalent SD
# inflation diagnostic is reported in standardized units (girf_bands).
# Outliers (het): per-variable outlier scales in estimation only, free at the
# dates est_opts$ot_dates (2020Q1-Q4) and fixed at 1 elsewhere; ThetaDraw
# carries the regular-regime Sigma.
#
# Settings: estimation as in est_cf.R (chains, run length, estimator options,
# cache chunks; the pilot uses n_theta_pilot evenly spaced draws). J (pairs per history):
# inner noise averages over ~190 histories as well as over the J pairs. J_girf
# is fixed before the GIRF rows run; a row whose reported maximum inflation
# exceeds 0.02 is rerun with more pairs.
#
# Pilot (NSST_PILOT=1, optional): GIRF rows only, at
# J_girf, from the same estimation cache; outputs in <save.dir>/pilot/, seeds
# from "<spec>_pilot". The pilot summary derives the J needed per coordinate.
# ------------------------------------------------------------------------------

source("func_nsst-core.R")
source("func_nsst-fx.R")
source("func_nsst-est.R")
source("func_nsst-diag.R")
source("func_nsst-girf.R")
source("func_girf-app.R")

args <- commandArgs(trailingOnly = TRUE)
list_est <- identical(args[1], "tasks_est")
run <- suppressWarnings(as.integer(args[1]))
part_arg <- if (length(args) >= 2) args[2] else "all"
smoke <- identical(Sys.getenv("NSST_GIRF_SMOKE"), "1")  # synthetic data, tiny settings
pilot <- identical(Sys.getenv("NSST_PILOT"), "1")      # pilot (see header)

# ------------------------------------------------------------------------------
# grid
grid.mean <- c("lin", "bart")
grid.var <- "het"                                      # outliers in estimation (see header)
N_BATCH <- 4L
grid.est <- expand.grid("scen" = "est", "d" = 0, "batch" = 0L,
                        "mean" = grid.mean, "var" = grid.var, stringsAsFactors = FALSE)
grid.girf <- expand.grid("scen" = c("sgirf", "rgirf"), "d" = c(6, 3, 1, -1, -3),
                         "batch" = seq_len(N_BATCH),
                         "mean" = grid.mean, "var" = grid.var, stringsAsFactors = FALSE)
grid.girf2 <- expand.grid("scen" = c("sgirf", "rgirf"), "d" = c(-6, 2, -2, 0.5, -0.5),
                          "batch" = seq_len(N_BATCH),
                          "mean" = grid.mean, "var" = grid.var, stringsAsFactors = FALSE)
grid.all <- rbind(grid.est, grid.girf, grid.girf2)
rownames(grid.all) <- NULL
if (!list_est && (is.na(run) || run < 1 || run > nrow(grid.all))) {
  print(cbind(row = seq_len(nrow(grid.all)), grid.all))
  stop("row out of bounds")
}

run.sl <- grid.all[if (list_est) 1L else run, ]
est.spec <- paste("girf", run.sl$mean, run.sl$var, sep = "_")
run.spec <- if (run.sl$scen == "est") est.spec else
  paste("EBP", run.sl$d, run.sl$scen, paste0("b", run.sl$batch), run.sl$mean, run.sl$var, sep = "_")

spec_seed <- function(s) {                             # polynomial hash, exact in doubles
  h <- 0
  for (ch in utf8ToInt(s)) h <- (h * 131 + ch) %% 2147483587
  as.integer(h)
}
all_specs <- unique(with(grid.all, ifelse(scen == "est", paste("girf", mean, var, sep = "_"),
  paste("EBP", d, scen, paste0("b", batch), mean, var, sep = "_"))))
all_specs <- c(all_specs, paste0(all_specs[!startsWith(all_specs, "girf_")], "_pilot"))
stopifnot(!anyDuplicated(vapply(all_specs, spec_seed, integer(1))))
run.tag <- if (pilot) paste0(run.spec, "_pilot") else run.spec  # seed string

# settings (estimation as est_cf.R; J_girf: see header)
SET <- list(p = 5L, S = 17L, nburn = 10000L, nthin_lin = 50L, nthin_bart = 50L,
            num_trees = 250L, n_theta = 1000L, n_chains = 4L, J_girf = 256L,
            est_opts = list(lin_block = TRUE, lin_prior = "mhs", ot_collapse = TRUE,
                            ot_dates = c("2020-01-01", "2020-04-01", "2020-07-01", "2020-10-01"),
                            ot_init_dates = c("2020-04-01", "2020-07-01", "2020-10-01")),
            state_chunk = 25L, n_theta_pilot = 200L,
            probs = c(.05, .16, .5, .84, .95))
if (smoke) SET <- modifyList(SET, list(nburn = 20L, nthin_lin = 1L, nthin_bart = 1L,
                                       num_trees = 10L, n_theta = 4L, n_chains = 2L, J_girf = 4L,
                                       state_chunk = 2L, n_theta_pilot = 2L))
stopifnot(SET$n_theta %% SET$n_chains == 0L)
if (list_est) {                                        # task list of the estimation rows, merges last
  rows <- which(grid.all$scen == "est")
  for (r in rows) for (k in seq_len(SET$n_chains)) cat(r, k, "\n")
  for (r in rows) cat(r, "merge\n")
  quit(save = "no")
}
is_est <- run.sl$scen == "est"
part <- if (identical(part_arg, "all")) "all" else if (identical(part_arg, "merge")) "merge" else
  suppressWarnings(as.integer(part_arg))
if (!is_est && !identical(part, "all")) stop("GIRF rows take no part argument")
if (!(identical(part, "all") || identical(part, "merge") ||
      (is.integer(part) && !is.na(part) && part >= 1L && part <= SET$n_chains)))
  stop("part: 'all', a chain 1..", SET$n_chains, " or 'merge'")

save.dir <- if (smoke) Sys.getenv("NSST_GIRF_OUT") else "results_irf"
if (!nzchar(save.dir)) stop("smoke mode needs NSST_GIRF_OUT")
dir.create(file.path(save.dir, "est"), recursive = TRUE, showWarnings = FALSE)
est.file <- file.path(save.dir, "est", paste0(est.spec, ".rda"))
if (pilot && run.sl$scen == "est") stop("pilot mode runs GIRF rows only")
out.dir <- if (pilot) file.path(save.dir, "pilot") else save.dir
dir.create(out.dir, showWarnings = FALSE)
file.dir <- if (run.sl$scen == "est") est.file else
  file.path(out.dir, paste0(run.spec, ".rda"))
chain_file <- function(k) file.path(save.dir, "est", "chains", sprintf("%s_c%02d.rda", est.spec, k))
if (is.integer(part)) {
  dir.create(dirname(chain_file(part)), showWarnings = FALSE)
  if (file.exists(chain_file(part))) stop("File already exists.")
} else if (file.exists(file.dir)) stop("File already exists.")

# ------------------------------------------------------------------------------
# data and block ordering (the data order is the recursive ordering)
source("func_data.R"); invisible(list2env(data_girf(), environment()))  # Yraw (mts)
Ydata <- matrix(as.numeric(Yraw), nrow(Yraw),
                dimnames = list(rownames(Yraw), colnames(Yraw)))
var_ord <- colnames(Ydata)
if (smoke) {                                           # stationary VAR(1), same shape
  set.seed(1)
  for (t in 2:nrow(Ydata)) Ydata[t, ] <- 0.5 * Ydata[t - 1, ] + rnorm(ncol(Ydata))
}
SLOW <- c("GDPC1", "CPIAUCSL", "PAYEMS", "EARGDP", "UKRGDP")
FAST <- c("GS10", "SP500", "USDEUR", "EXUSUKx")
FOREIGN <- c("EARGDP", "UKRGDP", "USDEUR", "EXUSUKx")
stopifnot(is.matrix(Ydata), all(is.finite(Ydata)), !anyDuplicated(var_ord),
          identical(var_ord, c(SLOW, "EBP", "FEDFUNDS", FAST)),  # macro | EBP | FEDFUNDS | financial
          all(FOREIGN %in% var_ord), !anyNA(as.Date(rownames(Ydata))))
n <- ncol(Ydata)
dates <- as.Date(rownames(Ydata))
stopifnot(all(diff(as.numeric(format(dates, "%Y")) * 4 +
                     (as.numeric(format(dates, "%m")) - 1) / 3) == 1))  # quarterly, no gaps
SHOCK_GROUPS <- list(macro = match(SLOW, var_ord), credit = match("EBP", var_ord),
                     policy = match("FEDFUNDS", var_ord), financial = match(FAST, var_ord))
shock_pos <- SHOCK_GROUPS$credit
restr_pos <- match(FOREIGN, var_ord)
p <- SET$p; S <- SET$S
Tn <- nrow(Ydata)
stopifnot(Tn > 10 * p)

# standardize at the driver level, with outlier-robust moments (full sample:
# the GIRF uses all histories)
rm_est <- robust_moments(Ydata); Ymu <- rm_est$mu; Ysd <- rm_est$sd
stopifnot(all(Ysd > 0))
Yest <- scale(Ydata, center = Ymu, scale = Ysd)

# histories tau = p, ..., T (x_{tau+1} = y_tau, ..., y_{tau-p+1}); round-robin batches
hist_all <- seq.int(p, Tn)
hist_batch <- lapply(seq_len(N_BATCH), function(k) hist_all[(seq_along(hist_all) - 1L) %% N_BATCH == k - 1L])
stopifnot(identical(sort(unlist(hist_batch)), hist_all))

meta <- list(est_spec = est.spec, var_ord = var_ord, shock_groups = SHOCK_GROUPS,
             shock_var = "EBP", shock_pos = shock_pos, foreign = FOREIGN, restr_pos = restr_pos,
             Ymu = Ymu, Ysd = Ysd, settings = SET, smoke = smoke,
             histories = hist_all, batches = hist_batch, dates = dates)

# ------------------------------------------------------------------------------
# stage 1: estimation (cached per mean x var)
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
  # agreement of the chains: conditional mean at the last history and log
  # error variances per variable
  samplers <- if (run.sl$mean == "bart") rebuild_bart_samplers(est) else NULL
  s_last <- c(t(Yest[Tn - 0:(p - 1), , drop = FALSE]))
  F0 <- t(vapply(seq_len(est$nsave), function(j) {
    th <- if (run.sl$mean == "lin") theta_lin_draw(est, j) else theta_bart_draw(est, j, samplers)
    c(th$F_batch(matrix(s_last, 1)))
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
# stage 2: GIRF rows
if (!file.exists(est.file)) stop("estimation cache missing: run the est row for ", est.spec)
meta_run <- meta
load(est.file)                                         # est, meta (as saved)
stopifnot(identical(meta$var_ord, meta_run$var_ord),
          isTRUE(all.equal(meta$Ymu, Ymu, tolerance = 0)),
          isTRUE(all.equal(meta$Ysd, Ysd, tolerance = 0)),
          identical(meta$smoke, smoke), est$n == n, est$p == p,
          identical(meta$histories, hist_all), identical(meta$batches, hist_batch),
          identical(meta$settings[c("p", "nburn", "nthin_lin", "nthin_bart", "num_trees", "n_theta", "n_chains", "est_opts")],
                    SET[c("p", "nburn", "nthin_lin", "nthin_bart", "num_trees", "n_theta", "n_chains", "est_opts")]),
          est$nsave == SET$n_theta)

# retained draws used by this row (the pilot uses an evenly spaced subset);
# BART tree states are loaded one cache chunk at a time in the loop below
idx <- seq_len(est$nsave)
if (pilot) idx <- idx[unique(round(seq(1, length(idx), length.out = min(SET$n_theta_pilot, length(idx)))))]
theta_ids <- paste0("draw", idx)
B <- length(idx)
draw_chunks <- unname(split(seq_len(B), ceiling(seq_len(B) / SET$state_chunk)))
if (run.sl$mean == "bart") samplers <- rebuild_bart_samplers(est)
thetas_for <- function(pos) {                          # parameter draws at positions pos
  if (run.sl$mean == "lin") return(lapply(idx[pos], function(j) theta_lin_draw(est, j)))
  est_c <- load_est_states(est, est.file, idx[pos])
  lapply(idx[pos], function(j) theta_bart_draw(est_c, j, samplers))
}

taus <- hist_batch[[run.sl$batch]]
Tb <- length(taus)
S0 <- t(vapply(taus, function(tau) c(t(Yest[tau - 0:(p - 1), , drop = FALSE])), numeric(n * p)))
stopifnot(dim(S0) == c(Tb, n * p))
d <- run.sl$d
rp <- if (run.sl$scen == "rgirf") restr_pos else NULL

seed <- spec_seed(run.tag)
set.seed(seed)
g_hist <- cm_hist <- array(NA_real_, c(B, Tb, S, n))
ms_hist <- mb_hist <- array(NA_real_, c(B, Tb, S, n))
t0 <- Sys.time()
for (pos in draw_chunks) {
  th <- thetas_for(pos)
  for (i in seq_along(pos)) {
    b <- pos[i]
    gr <- girf_recursive(th[[i]], S0, d = d, shock_pos = shock_pos, J = SET$J_girf,
                         S = S, restr_pos = rp)
    g_hist[b, , , ] <- gr$g; cm_hist[b, , , ] <- gr$cmcse
    ms_hist[b, , , ] <- gr$mean_scenario; mb_hist[b, , , ] <- gr$mean_baseline
    if (b == 1L) exact <- gr$exact
    if (b %% 20L == 0L) cat(sprintf("draw %d/%d, %.1f min\n", b, B,
                                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  rm(th)
}
dn <- list(theta_ids, as.character(dates[taus]), paste0("h", seq_len(S)), var_ord)
dimnames(g_hist) <- dimnames(cm_hist) <- dimnames(ms_hist) <- dimnames(mb_hist) <- dn

# batch time average (standardized units) and raw-unit summaries
girf <- girf_time_average(g_hist, cm_hist, theta_ids, probs = SET$probs, exact = exact)
scale_g <- function(G, lead) {                         # last two dims S x n, scale only
  d_ <- dim(G); G <- array(G, c(prod(d_[-c(length(d_) - 1, length(d_))]), S, n))
  for (i in 1:n) G[, , i] <- G[, , i] * Ysd[i]
  array(G, d_, dimnames = c(lead, list(paste0("h", seq_len(S)), var_ord)))
}
girf_raw <- list(
  girf_mean = scale_g(girf$girf_mean, list(theta_ids)),
  point_estimate = scale_g(array(girf$point_estimate, c(1, S, n)), list(NULL))[1, , ],
  posterior_quantiles = scale_g(girf$posterior_quantiles, list(paste0("q", SET$probs))),
  units = "raw data units per structural shock of size d (divide by d for 1 SD), horizon h = 1 is impact"
)

res <- list(spec_id = run.spec, grid_row = run.sl, est_spec = est.spec,
            seed = seed, est_seed = meta$seed, meta = meta,
            d = d, variant = run.sl$scen, batch = run.sl$batch, histories = taus,
            hist = list(g = g_hist, cmcse = cm_hist, mean_scenario = ms_hist,
                        mean_baseline = mb_hist, units = "standardized"),
            girf = girf, girf_raw = girf_raw,
            max_inflation = girf$max_inflation, pilot = pilot,
            runtime_min = as.numeric(difftime(Sys.time(), t0, units = "mins")))
save(res, file = file.dir)
cat("saved", file.dir, "| max inflation", signif(girf$max_inflation, 3), "\n")
