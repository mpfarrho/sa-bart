# Financial-conditions application: one pass over the 12 NFCI rows of est_cf.R (reduced form and
# structural, +1, +3 and +6 index points, linear and nonlinear model) in results_cf/. Writes one
# small cache per row, cache/nfci/<row>.rds: the expected responses by parameter draw, the mean
# shocks of the first quarter, the interval inflation, and summaries of the predictive paths
# (quantiles, moments, event probabilities by draw).
# Run from the folder of this script:
#   Rscript extract_nfci.R [folder with the rows, default results_cf] [output folder, default cache/nfci]
args <- commandArgs(trailingOnly = TRUE)
rows <- if (length(args) > 0) args[1] else "results_cf"; out <- if (length(args) > 1) args[2] else "cache/nfci"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source("func_data.R")
vt <- read.csv("data/variables.csv"); tfm <- setNames(vt$tfm, vt$code)
cum_fac <- function(v) ifelse(tfm[v] == 1, 1 / 4, ifelse(tfm[v] == 2, 1, 0))

PROBS <- c(.01, .05, .16, .25, .5, .75, .84, .95, .99)
NB <- 20L                                              # batches of draws for Monte Carlo SEs
mom <- function(x) {                                   # mean, sd, skewness, excess kurtosis
  m <- mean(x); d <- x - m; s2 <- mean(d^2)
  c(mean = m, sd = sqrt(s2 * length(x) / (length(x) - 1)), skew = mean(d^3) / s2^1.5, exkurt = mean(d^4) / s2^2 - 3)
}
stat_names <- c(paste0("q", PROBS * 100), "mean", "sd", "skew", "exkurt")
stats <- function(x) { x[!is.finite(x)] <- 0; c(quantile(x, PROBS, names = FALSE), mom(x)) }
n_modes <- function(x) {                               # local maxima of a kernel density (0 for a constant)
  if (sd(x) < 1e-12) return(0L)
  d <- density(x, bw = "SJ", n = 512)$y; sum(diff(sign(diff(d))) == -2)
}
BSTAT <- c("q5", "q50", "q95", "mean", "sd", "skew", "exkurt")  # statistics kept per batch

avg_path <- function(Y, fac) {                         # growth rates: average growth up to h; others unchanged
  for (i in seq_len(dim(Y)[3])) if (fac[i] > 0)
    Y[, , i] <- t(apply(Y[, , i], 1, function(x) cumsum(x) / seq_along(x)))
  Y
}
summarise_paths <- function(Y, id) {                   # Y: paths x S x n; id: draw of each path
  S <- dim(Y)[2]; n <- dim(Y)[3]; B <- max(id)
  full <- apply(Y, c(2, 3), stats); dimnames(full)[[1]] <- stat_names
  blk <- (id - 1L) %% NB + 1L                          # interleaved batches: every chain in every batch
  batch <- array(NA_real_, c(NB, length(BSTAT), S, n), list(NULL, BSTAT, NULL, NULL))
  for (b in seq_len(NB)) batch[b, , , ] <- apply(Y[blk == b, , , drop = FALSE], c(2, 3), function(x) setNames(stats(x), stat_names)[BSTAT])
  # per draw (50 paths): moments; then standardized within draw and pooled
  pd <- array(NA_real_, c(B, 4, S, n))
  Z <- Y
  for (h in seq_len(S)) for (i in seq_len(n)) {
    M <- matrix(Y[, h, i], ncol = B)                   # paths are stored draw by draw, equal counts
    mm <- apply(M, 2, mom); pd[, , h, i] <- t(mm)
    Z[, h, i] <- if (all(mm["sd", ] > 1e-12)) c(sweep(sweep(M, 2, mm["mean", ]), 2, mm["sd", ], "/")) else 0
  }
  zfull <- apply(Z, c(2, 3), stats); dimnames(zfull)[[1]] <- stat_names
  zmodes <- apply(Z, c(2, 3), n_modes); modes <- apply(Y, c(2, 3), n_modes)
  chain <- rep(1:4, each = B / 4)
  pd_mean <- apply(pd, 2:4, mean); pd_sd <- apply(pd, 2:4, sd)
  pd_chain <- apply(pd, 2:4, function(x) tapply(x, chain, mean))
  dens <- apply(Y, c(2, 3), function(x) if (sd(x) < 1e-12) rep(NA_real_, 128) else { d <- density(x, n = 64); c(d$x, d$y) })
  list(full = full, batch = batch, pd_mean = pd_mean, pd_sd = pd_sd, pd_chain = pd_chain,
       zfull = zfull, zmodes = zmodes, modes = modes, dens = dens)
}
events <- function(Y, id) {                            # per-draw probabilities of events (share of the 50 paths)
  g <- Y[, , "GDPC1"]; e <- Y[, , "PAYEMS"]; pc <- Y[, , "PCECTPI"]; cp <- Y[, , "CPIAUCSL"]
  u <- Y[, , "UNRATE"]; sp <- Y[, , "SP500"]; ip <- Y[, , "INDPRO"]
  two_neg <- function(x, H) { z <- x[, 1:H] < 0; rowSums(z[, -1, drop = FALSE] & z[, -H, drop = FALSE]) > 0 }
  E <- cbind(
    gdp_avg4_neg = rowMeans(g[, 1:4]) < 0, gdp_avg8_neg = rowMeans(g) < 0,
    gdp_any4_neg = rowSums(g[, 1:4] < 0) > 0, gdp_any8_neg = rowSums(g < 0) > 0,
    gdp_2neg_4 = two_neg(g, 4), gdp_2neg_8 = two_neg(g, 8),
    emp_avg4_neg = rowMeans(e[, 1:4]) < 0, emp_avg8_neg = rowMeans(e) < 0,
    emp_any4_neg = rowSums(e[, 1:4] < 0) > 0, emp_any8_neg = rowSums(e < 0) > 0,
    pce_avg4_neg = rowMeans(pc[, 1:4]) < 0, pce_avg8_neg = rowMeans(pc) < 0,
    pce_avg4_below1 = rowMeans(pc[, 1:4]) < 1, pce_avg8_below1 = rowMeans(pc) < 1,
    cpi_avg4_neg = rowMeans(cp[, 1:4]) < 0, cpi_avg8_neg = rowMeans(cp) < 0,
    ip_avg4_neg = rowMeans(ip[, 1:4]) < 0,
    ur_rise1_4 = apply(u[, 1:4], 1, max) > Y0_UR + 1, ur_rise1_8 = apply(u, 1, max) > Y0_UR + 1,
    sp_fall20_4 = rowSums(sp[, 1:4]) < -20, sp_fall20_8 = rowSums(sp) < -20)
  apply(E, 2, function(x) tapply(x, id, mean))
}

Yraw <- data_cf()$Yraw
Y0_UR <- as.numeric(window(Yraw[, "UNRATE"], start = c(2017, 4), end = c(2017, 4)))

for (m in c("lin", "bart")) for (sc in c("rf1", "rf3", "rf6", "st1", "st3", "st6")) {
  spec <- sprintf("gfc_%s_%s_het", sc, m)
  load(file.path(rows, paste0(spec, ".rda")))
  vars <- dimnames(res$yf)[[3]]; fac <- cum_fac(vars); vo <- res$meta$var_ord
  stopifnot(all(table(res$theta_id) == 50L), !is.unsorted(res$theta_id), identical(dimnames(res$girf_raw$girf_mean)[[3]], vars))
  to_raw <- function(A) {                              # draws x S x n, var_ord, standardized -> var_orig, raw scale (no shift)
    A <- sweep(A, 3, res$meta$Ysd[vo], "*"); dimnames(A)[[3]] <- vo; A[, , vars]
  }
  c1 <- list(spec = spec, kind = substr(sc, 1, 2), k = res$scenario$k, model = m, vars = vars, var_ord = vo,
             dates = dimnames(res$yf)[[2]], nfci_raw = res$scenario$nfci_raw, Ymu = res$meta$Ysd * 0 + res$meta$Ymu,
             Ysd = res$meta$Ysd, cum_fac = fac, J = res$J, J_girf = res$girf$settings$J,
             girf = res$girf_raw$girf_mean,           # per-draw expected response, raw units
             girf_mcse = apply(to_raw(res$girf$contrast_mcse), 2:3, function(x) sqrt(mean(x^2))),  # RMS over draws
             girf_chk = max(abs(to_raw(res$girf$girf_mean) - res$girf_raw$girf_mean)),
             inflation = `dimnames<-`(res$girf$inflation, list(NULL, vo))[, vars], max_inflation = res$girf$max_inflation,
             noise_var = res$girf$noise_var, parameter_var = res$girf$parameter_var, estimator = res$girf$estimator,
             hstar = res$girf$hstar, modesty = res$plausibility$per_draw, chain_diag = res$meta$chain_diag,
             outlier = res$meta$outlier, settings = res$meta$settings[c("p", "nburn", "nthin_bart", "nthin_lin", "num_trees", "n_theta", "n_chains", "N", "M")],
             shocks = list(u_s = res$shocks$scenario$u_mean, u_0 = apply(res$shocks$unconditional$u_mean, 2:3, mean),
                           en_s = res$shocks$scenario$energy, en_0 = res$shocks$unconditional$energy,
                           contrib_s_h1 = res$shocks$scenario$contrib[, 1, , ], contrib_0_h1 = apply(res$shocks$unconditional$contrib[, 1, , ], 2:3, mean),
                           groups = res$shocks$groups),
             runtime_min = res$runtime_min, blocks = res$blocks)
  for (nm in c("yf", "yf0")) {
    Y <- res[[nm]]
    c1[[paste0(nm, "_q")]] <- summarise_paths(Y, res$theta_id)
    c1[[paste0(nm, "_a")]] <- summarise_paths(avg_path(Y, fac), res$theta_id)
    c1[[paste0(nm, "_ev")]] <- events(Y, res$theta_id)
  }
  # NFCI at h = 1: unconditional per-draw mean and SD (50 paths), all paths pooled
  c1$nfci_h1_unc <- quantile(res$yf0[, 1, "NFCI"], PROBS)
  c1$nfci_h1_unc_sd <- sd(res$yf0[, 1, "NFCI"])
  c1$nfci_h1_scen_range <- range(res$yf[, 1, "NFCI"])
  saveRDS(c1, file.path(out, paste0(spec, ".rds")))
  cat(spec, "done; girf raw check", signif(c1$girf_chk, 3), "\n")
  rm(res); gc(verbose = FALSE)
}
