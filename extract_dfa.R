# Stress-test application: one pass over the four reduced-form rows of est_cf.R for the nonlinear
# model (baseline and severely adverse scenario, three and five restricted variables) and over the
# identified shocks of the sample. Writes one small cache per row, cache/dfa/<row>.rds, and
# cache/dfa/hist_shocks.rds. Raw units, variables in the order of the data.
# Run from the folder of this script:
#   Rscript extract_dfa.R [folder with the rows, default results_cf] [output folder, default cache/dfa]
args <- commandArgs(trailingOnly = TRUE)
rows <- if (length(args) > 0) args[1] else "results_cf"; out <- if (length(args) > 1) args[2] else "cache/dfa"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

for (tag in c("base", "adv", "base5", "adv5")) {
  e <- new.env(); load(file.path(rows, sprintf("dfa_%s_rf_bart_het.rda", tag)), envir = e); r <- e$res; rm(e)
  vo <- r$meta$var_orig; k <- match(vo, r$meta$var_ord); Ysd <- r$meta$Ysd[vo]; Ymu <- r$meta$Ymu[vo]; dts <- dimnames(r$yf)[[2]]
  raw <- function(A) { A <- sweep(sweep(A[, , k, drop = FALSE], 3, Ysd, "*"), 3, Ymu, "+"); dimnames(A) <- list(NULL, dts, vo); A }
  std <- function(A) { A <- A[, , k, drop = FALSE]; dimnames(A) <- list(NULL, dts, vo); A }
  sh <- r$shocks$scenario
  o <- list(tag = tag, vars = vo, dates = dts, Ymu = Ymu, Ysd = Ysd, J = r$J,
            settings = r$meta$settings[c("p", "nburn", "nthin_bart", "num_trees", "n_theta", "n_chains", "N", "M")],
            restricted = colnames(r$scenario$r_raw)[colSums(!is.na(r$scenario$r_raw)) > 0],
            omega = r$scenario$omega_fc[vo],            # variance of the soft restrictions, standardized units
            E_sc = raw(r$girf$mean_scenario),           # expected path under the scenario, by parameter draw
            E_un = raw(r$girf$mean_baseline),           # expected path of the unconditional forecast
            E_sc_std = std(r$girf$mean_scenario),       # the same in standardized units
            mcse2 = { A <- apply(r$girf$inner_mcse^2, 2:3, mean)[, k]; dimnames(A) <- list(dts, vo); A },   # simulation variance of E_sc_std, mean over draws
            KL = c(q = r$plausibility$q, KL = r$plausibility$KL, KL_adjusted = r$kl_bias$KL_adjusted, bias = r$kl_bias$bias, bias_se = r$kl_bias$bias_se,
                   KL_se = sd(r$plausibility$per_draw[, "KL"]) / sqrt(nrow(r$plausibility$per_draw))),   # standard error of the average over the parameter draws
            u_mean = sh$u_mean[, , c("EBP", "FEDFUNDS")],   # mean financial and policy shock by draw and quarter
            energy = sh$energy,                         # mean squared shock by block
            gdp4 = r$win$scenario[, "GDPC1", "h1_4"],   # average GDP growth over the first four quarters, by path of the scenario forecast
            gdp4_draw = r$win$draw,                     # parameter draw of each of these paths
            gdp4_un_tail = r$win$unconditional[, "GDPC1", "h1_4", "tail0.05"],   # unconditional forecast: mean of this average below its 5% quantile, by draw
            ff_negative = mean(apply(r$yf[, , "FEDFUNDS"] < 0, 1, any)))   # share of paths with a negative federal funds rate
  saveRDS(o, file.path(out, sprintf("dfa_%s_rf_bart_het.rds", tag)))
  cat(sprintf("%-6s draws %d, paths per draw %d, KL %.1f (adjusted %.1f)\n", tag, dim(o$E_sc)[1], o$J, o$KL["KL"], o$KL["KL_adjusted"]))
  rm(r, o); gc(verbose = FALSE)
}

e <- new.env(); load(file.path(rows, "est", "dfa_bart_het_shocks.rda"), envir = e); hs <- e$hist_shocks
saveRDS(list(dates = dimnames(hs$u)[[2]], u = hs$u[, , c("EBP", "FEDFUNDS")], energy = hs$energy), file.path(out, "hist_shocks.rds"))
cat("identified shocks of the sample:", dim(hs$u)[2], "quarters\n")
