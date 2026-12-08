# Source data of the figures, tables and quoted numbers of the empirical applications. Reads the
# caches written by extract_nfci.R, extract_dfa.R and extract_girf.R and writes one CSV per output
# to outputs/source/, named after the output; the output script draws and prints from these files
# alone. The two figures of the methods appendix have their own scripts (fig_example.R,
# fig_linear_check.R), which write their source files to the same folder.
# Run from the folder of this script:
#   Rscript outputs_data.R [cache folder, default cache] [output folder, default outputs/source]
source("func_data.R")
a <- commandArgs(TRUE); C <- if (length(a) > 0) a[1] else "cache"; out <- if (length(a) > 1) a[2] else "outputs/source"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
wcsv <- function(x, name) { num <- sapply(x, is.double); x[num] <- lapply(x[num], signif, 8)
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = ""); cat(sprintf("%-32s %6d rows\n", name, nrow(x))) }
qs5 <- function(x) data.frame(p16 = quantile(x, .16), p25 = quantile(x, .25), p50 = median(x), p75 = quantile(x, .75), p84 = quantile(x, .84), row.names = NULL)
qm5 <- function(X) { q <- apply(X, 2, quantile, c(.16, .25, .5, .75, .84), names = FALSE); data.frame(p16 = q[1, ], p25 = q[2, ], p50 = q[3, ], p75 = q[4, ], p84 = q[5, ]) }
NUM <- list(); num <- function(section, quantity, value) NUM[[length(NUM) + 1]] <<- data.frame(section = section, quantity = quantity, value = value)
cf <- data_cf(); Yd <- unclass(cf$Yraw); dd <- as.Date(rownames(Yd))

# ------------------------------------------------------------------------------------------------
# Financial conditions: responses to an increase of the NFCI in 2018Q1
# ------------------------------------------------------------------------------------------------
v12 <- c("GDPC1", "PCECC96", "INDPRO", "PAYEMS", "UNRATE", "PCECTPI", "FEDFUNDS", "GS10", "EBP", "NFCI", "SP500", "HPI")
nfci_row <- function(kind, k) readRDS(file.path(C, "nfci", sprintf("gfc_%s%d_bart_het.rds", kind, k)))
# expected response by draw, growth rates cumulated to levels, per index point of the NFCI above its one-step forecast
per_unit <- function(L) { G <- L$girf
  for (v in L$vars) if (L$cum_fac[v] > 0) G[, , v] <- t(apply(G[, , v], 1, cumsum)) * L$cum_fac[v]
  G / G[, 1, "NFCI"] }
N <- list(); for (kind in c("rf", "st")) for (k in c(1, 3, 6)) N[[paste0(kind, k)]] <- nfci_row(kind, k)
PU <- lapply(N, per_unit)
resp <- do.call(rbind, lapply(names(PU), function(id) do.call(rbind, lapply(v12, function(v)
  data.frame(kind = substr(id, 1, 2), size = as.integer(substr(id, 3, 3)), variable = v, date = N[[id]]$dates, qm5(PU[[id]][, , v]))))))
wcsv(subset(resp, size == 3, -size), "s5_nfci_responses")
wcsv(resp, "s5_nfci_sizes")

# mean shocks of 2018Q1: squared length by block of the ordering (median over draws) and its share, with the
# median of the two single shocks (financial: EBP equation, policy: federal funds rate equation)
shk <- do.call(rbind, lapply(c("rf", "st"), function(kind) { L <- N[[paste0(kind, 3)]]; U <- L$shocks$u_s[, 1, ]; grp <- L$shocks$groups
  g <- sapply(grp, function(v) rowSums(U[, v, drop = FALSE]^2)); tot <- rowSums(g)
  data.frame(kind = kind, block = c(names(grp), "all"), norm2 = c(apply(g, 2, median), median(tot)), share = c(apply(g / tot, 2, median), 1),
             shock = c(NA, median(U[, "EBP"]), median(U[, "FEDFUNDS"]), NA, NA)[match(c(names(grp), "all"), c("macro", "credit", "policy", "financial", "all"))]) }))
wcsv(shk, "s5_nfci_shocks")

for (id in c("rf3", "st3")) num("5.2", sprintf("probability of negative average GDP growth over the first year, %s", c(rf3 = "reduced form", st3 = "structural")[id]), mean(N[[id]]$yf_ev[, "gdp_avg4_neg"]))
num("5.2", "probability of negative average GDP growth over the first year, unconditional", mean(N$rf3$yf0_ev[, "gdp_avg4_neg"]))
num("5.2", "structural scenario: shock of the NFCI equation in 2018Q1, SD (median)", median(N$st3$shocks$u_s[, 1, "NFCI"]))
for (v in c("FEDFUNDS", "GDPC1")) for (id in c("rf3", "st3")) for (h in c(1, 4, 8))
  num("5.2", sprintf("response per index point, %s, quarter %d, %s (median)", v, h, c(rf3 = "reduced form", st3 = "structural")[id]), median(PU[[id]][, h, v]))
# medians at the other sizes outside the 68 % interval at three index points, over the charted variables and horizons
for (kind in c("rf", "st")) { g3 <- PU[[paste0(kind, 3)]][, , v12]; lo <- apply(g3, 2:3, quantile, .16); hi <- apply(g3, 2:3, quantile, .84)
  for (k in c(1, 6)) { m <- apply(PU[[paste0(kind, k)]][, , v12], 2:3, median)
    num("5.2", sprintf("%s, +%d index points: medians outside the 68%% interval at +3 (of %d)", c(rf = "reduced form", st = "structural")[kind], k, length(m)), sum(m < lo | m > hi)) } }
num("C.3", "reduced form: share of the macroeconomic block in the squared length of the shocks", shk$share[shk$kind == "rf" & shk$block == "macro"])
# the NFCI in the estimation sample of this application (to 2017Q4)
keep <- dd <= as.Date("2017-10-01"); Z <- Yd[keep, c("NFCI", "FEDFUNDS")]; dz <- dd[keep]; top <- dz[order(-Z[, "NFCI"])[1:16]]
num("C.3", "16 quarters with the highest NFCI: in 1978-1982", sum(format(top, "%Y") %in% 1978:1982))
num("C.3", "16 quarters with the highest NFCI: 2008Q4 and 2009Q1", sum(top %in% as.Date(c("2008-10-01", "2009-01-01"))))
D <- diff(Z); early <- dz[-1] < as.Date("1985-01-01")
num("C.3", "correlation of quarterly changes, NFCI and federal funds rate, before 1985", cor(D[early, 1], D[early, 2]))
num("C.3", "correlation of quarterly changes, NFCI and federal funds rate, from 1985", cor(D[!early, 1], D[!early, 2]))
infl_nfci <- max(sapply(N, function(L) max(L$inflation[, v12], na.rm = TRUE)))

# ------------------------------------------------------------------------------------------------
# Stress test scenarios
# ------------------------------------------------------------------------------------------------
vs <- c("GDPC1", "PAYEMS", "RDI", "PCECTPI", "FEDFUNDS", "MR", "HPI", "SP500")
R <- lapply(c(base = "base", adv = "adv", base5 = "base5", adv5 = "adv5"), function(t) readRDS(file.path(C, "dfa", sprintf("dfa_%s_rf_bart_het.rds", t))))
dts <- R$adv$dates; H <- length(dts)
fed <- function(s) cbind(cf$scen_fed[s, 1:H, ], cf$scen_add[s, 1:H, ])                # the Fed's paths of unrestricted variables
dev <- do.call(rbind, lapply(c(3, 5), function(nv) { a <- R[[if (nv == 3) "adv" else "adv5"]]; b <- R[[if (nv == 3) "base" else "base5"]]
  do.call(rbind, lapply(vs, function(v) data.frame(nvar = nv, variable = v, h = 1:H, date = dts, qm5(a$E_sc[, , v] - b$E_sc[, , v]),
    fed = if (v %in% colnames(fed("adverse"))) fed("adverse")[, v] - fed("baseline")[, v] else NA))) }))
wcsv(dev, "s5_stress_deviation")

# the Fed's paths of the restricted variables with one standard deviation of the soft restriction, and history
rv <- c("CPIAUCSL", "UNRATE", "GS10", "HPI", "SP500"); k21 <- dd >= as.Date("2021-01-01")
pth <- do.call(rbind, lapply(rv, function(v) rbind(
  data.frame(variable = v, path = "history", date = as.character(dd[k21]), value = Yd[k21, v], sd = NA),
  do.call(rbind, lapply(c("baseline", "adverse"), function(s) data.frame(variable = v, path = s, date = dts,
    value = if (v %in% c("HPI", "SP500")) cf$scen_add[s, 1:H, v] else cf$scen_mat[s, 1:H, v], sd = sqrt(R$adv5$omega[v]) * R$adv5$Ysd[v]))))))
wcsv(pth, "s5_stress_paths")

# expected paths in levels: history, unconditional forecast, and the two scenarios with five restricted variables
q3 <- function(X) { q <- apply(X, 2, quantile, c(.16, .5, .84), names = FALSE); data.frame(p16 = q[1, ], p50 = q[2, ], p84 = q[3, ]) }
lev <- do.call(rbind, lapply(vs, function(v) rbind(
  data.frame(variable = v, path = "history", date = as.character(dd[k21]), p16 = NA, p50 = Yd[k21, v], p84 = NA),
  data.frame(variable = v, path = "unconditional", date = dts, q3(R$base5$E_un[, , v])),
  data.frame(variable = v, path = "baseline", date = dts, q3(R$base5$E_sc[, , v])),
  data.frame(variable = v, path = "adverse", date = dts, q3(R$adv5$E_sc[, , v])))))
wcsv(lev, "s5_stress_levels")

# identified shocks of the sample and the shocks that deliver the five-variable scenarios: the two single shocks
# and the root mean square of the shocks of the two blocks
HS <- readRDS(file.path(C, "dfa", "hist_shocks.rds"))
ser <- function(u, en, k) switch(k, credit = u[, , "EBP"], policy = u[, , "FEDFUNDS"], sqrt(en[, , k]))
shh <- do.call(rbind, lapply(c("credit", "policy", "macro", "financial"), function(k) rbind(
  data.frame(series = k, path = "history", date = HS$dates, qm5(ser(HS$u, HS$energy, k))),
  data.frame(series = k, path = "baseline", date = dts, qm5(ser(R$base5$u_mean, R$base5$energy, k))),
  data.frame(series = k, path = "adverse", date = dts, qm5(ser(R$adv5$u_mean, R$adv5$energy, k))))))
wcsv(shh, "s5_shocks_history")

# plausibility
kl <- do.call(rbind, lapply(names(R), function(t) data.frame(row = t, scenario = if (grepl("base", t)) "Baseline" else "Severely adverse",
  nvar = if (grepl("5", t)) 5 else 3, q = R[[t]]$KL[["q"]], KL = R[[t]]$KL[["KL_adjusted"]], KL_per_q = R[[t]]$KL[["KL_adjusted"]] / R[[t]]$KL[["q"]],
  KL_unadjusted = R[[t]]$KL[["KL"]], bias = R[[t]]$KL[["bias"]], bias_se = R[[t]]$KL[["bias_se"]], KL_se = R[[t]]$KL[["KL_se"]])))
wcsv(kl, "table_kl")
K <- setNames(kl$KL, kl$row)
num("C.3", "KL per restricted combination, the 24 added by house and equity prices (severely adverse)", (K[["adv5"]] - K[["adv"]]) / 24)
num("5.3", "KL, severely adverse over baseline, three variables", K[["adv"]] / K[["base"]])
num("5.3", "KL, severely adverse, five over three variables", K[["adv5"]] / K[["adv"]])
for (t in c("adv", "adv5")) { g <- rowMeans(R[[t]]$E_sc[, 1:4, "GDPC1"])
  num("5.3", sprintf("first-year average GDP growth, severely adverse, %s variables (median)", if (t == "adv") "three" else "five"), median(g))
  num("5.3", sprintf("share of paths with a negative federal funds rate, severely adverse, %s variables", if (t == "adv") "three" else "five"), R[[t]]$ff_negative) }
num("5.3", "first-year average GDP growth, severely adverse, published path", mean(cf$scen_fed["adverse", 1:4, "GDPC1"]))
# mixture of the five-variable baseline and severely adverse scenario with weight w on the latter:
# mean of first-year average GDP growth below its 5% quantile, by parameter draw from the paths of
# the two scenario forecasts weighted (1 - w) and w, and the weight at which it equals the same
# tail mean of the unconditional forecast
tail_mean <- function(x, w, a = .05) { o <- order(x); x <- x[o]; cw <- cumsum(w[o] / sum(w)); k <- which(cw >= a)[1]
  (sum(x[seq_len(k - 1)] * diff(c(0, cw))[seq_len(k - 1)]) + (a - c(0, cw)[k]) * x[k]) / a }
gb <- split(R$base5$gdp4, R$base5$gdp4_draw); ga <- split(R$adv5$gdp4, R$adv5$gdp4_draw); stopifnot(identical(names(gb), names(ga)))
mix_tail <- function(b, w) tail_mean(c(gb[[b]], ga[[b]]), rep(c((1 - w) / length(gb[[b]]), w / length(ga[[b]])), c(length(gb[[b]]), length(ga[[b]]))))
for (w in c(0, .01, .05, .10))
  num("5.3", sprintf("mixture, five variables, weight %g%% on severely adverse: 5%% tail mean of first-year GDP growth (median)", 100 * w),
      median(vapply(seq_along(gb), mix_tail, 1, w = w)))
un_tail <- R$base5$gdp4_un_tail
num("5.3", "unconditional forecast: 5% tail mean of first-year average GDP growth (median)", median(un_tail))
num("5.3", "mixture, five variables: weight that reproduces the unconditional 5% tail mean, percent (median)",
    100 * median(vapply(seq_along(gb), function(b) { f <- function(w) mix_tail(b, w) - un_tail[b]
      if (f(0) <= 0) 0 else uniroot(f, c(0, .3), tol = 1e-6)$root }, 1)))
not20 <- format(as.Date(HS$dates), "%Y") != "2020"
num("5.3", "macroeconomic shocks, root mean square: largest quarter of the sample outside 2020 (median)", max(apply(sqrt(HS$energy[, not20, "macro"]), 2, median)))
num("5.3", "macroeconomic shocks, root mean square: 2026Q1, severely adverse, five variables (median)", median(sqrt(R$adv5$energy[, 1, "macro"])))
num("5.3", "financial shock, 2026Q2, severely adverse, five variables, SD (median)", median(R$adv5$u_mean[, 2, "EBP"]))
num("5.3", "financial shock, largest absolute median over the quarters, severely adverse, three variables, SD", max(abs(apply(R$adv$u_mean[, , "EBP"], 2, median))))
# increase of the 90 % half-width of the charted difference due to simulation error, in SDs of the series
infl_diff <- function(a, b, vars) { D <- a$E_sc_std[, , vars] - b$E_sc_std[, , vars]; va <- apply(D, 2:3, var); nv <- a$mcse2[, vars] + b$mcse2[, vars]
  max(1.645 * (sqrt(va) - sqrt(pmax(va - nv, 0)))) }
infl_dfa <- max(infl_diff(R$adv, R$base, vs), infl_diff(R$adv5, R$base5, setdiff(vs, c("HPI", "SP500"))))

# ------------------------------------------------------------------------------------------------
# Financial shocks
# ------------------------------------------------------------------------------------------------
G <- readRDS(file.path(C, "girf", "girf_cache10.rds")); rows <- read.csv(file.path(C, "girf", "girf_cache10_rows.csv"))
Dz <- c(-6, -3, -2, -1, -0.5, 0.5, 1, 2, 3, 6)
vg <- c("EBP", "GDPC1", "PAYEMS", "CPIAUCSL", "FEDFUNDS", "GS10", "SP500"); vf <- c("EARGDP", "UKRGDP", "USDEUR", "EXUSUKx")
# response per SD by draw, averaged over the forecast origins, growth rates cumulated to levels: draws x horizons (impact first)
ta <- function(variant, v, d = "1") G[[variant]]$resp[[d]]$cum$ta[, , v]
irf <- function(f, vv, panel) do.call(rbind, lapply(vv, function(v) { X <- f(v); data.frame(panel = panel, variable = v, h = seq_len(ncol(X)) - 1L, d = NA, qm5(X)) }))
# size row: per draw 100 * [g(d)/d - g(1)] / m, with g the structural response at two years (one year for the EBP)
# and m the posterior median of g(1)
hs <- function(v) if (v == "EBP") 5L else 9L
size <- do.call(rbind, lapply(vg, function(v) { m <- median(ta("sgirf", v)[, hs(v)])
  x <- do.call(rbind, lapply(Dz, function(d) cbind(d = d, qs5(100 * (ta("sgirf", v, as.character(d))[, hs(v)] - ta("sgirf", v)[, hs(v)]) / m))))
  x[c("p16", "p84")] <- t(apply(x[c("p16", "p84")], 1, sort)); x[c("p25", "p75")] <- t(apply(x[c("p25", "p75")], 1, sort))
  data.frame(panel = "size", variable = v, h = hs(v) - 1L, x) }))
wcsv(rbind(irf(function(v) ta("sgirf", v), vg, "structural"), irf(function(v) ta("rgirf", v), vg, "restricted"),
           irf(function(v) ta("sgirf", v) - ta("rgirf", v), vg, "difference"), size), "s5_credit_shock")
wcsv(irf(function(v) ta("sgirf", v), vf, "structural")[c("variable", "h", "p16", "p25", "p50", "p75", "p84")], "s5_credit_shock_foreign")
# sign asymmetry at two years by forecast origin: response per SD to +3 SD minus that to -3 SD, with the premium at the origin
od <- as.character(G$sgirf$dates); Q <- G$sgirf$sign[["3"]]$cum$q                  # quantiles .05 .16 .25 .5 .75 .84 .95 by origin
sgn <- rbind(do.call(rbind, lapply(c("SP500", "PAYEMS"), function(v) { q <- Q[, , 9, v]
  data.frame(variable = v, date = od, p16 = q[2, ], p25 = q[3, ], p50 = q[4, ], p75 = q[5, ], p84 = q[6, ]) })),
  data.frame(variable = "EBP_origin", date = od, p16 = NA, p25 = NA, p50 = G$sgirf$Zraw[, "EBP"], p75 = NA, p84 = NA))
wcsv(sgn, "s5_credit_shock_sign_origin")

num("5.4", "forecast origins", length(od))
num("5.4", "EBP, +1 SD shock, impact, percentage points (median)", median(ta("sgirf", "EBP")[, 1]))
num("5.4", "federal funds rate, +1 SD shock, two years, percentage points (median)", median(ta("sgirf", "FEDFUNDS")[, 9]))
num("5.4", "CPI, four years: median restricted over median structural response", median(ta("rgirf", "CPIAUCSL")[, 17]) / median(ta("sgirf", "CPIAUCSL")[, 17]))
sp <- subset(size, variable == "SP500")
for (d in Dz[Dz < 0]) { x <- sp[sp$d == d, ]
  num("5.4", sprintf("S&P 500, two years, %g SD shock: per-SD response against +1 SD, percent (median)", d), x$p50)
  num("5.4", sprintf("S&P 500, two years, %g SD shock: 68%% interval excludes zero", d), as.numeric(x$p16 > 0 | x$p84 < 0)) }
infl_girf <- max(subset(rows, mean == "bart")$max_inflation)

# ------------------------------------------------------------------------------------------------
# Simulation settings and quoted numbers
# ------------------------------------------------------------------------------------------------
wcsv(data.frame(application = c("Financial conditions", "Stress test scenarios", "Financial shocks"),
                paths_per_draw = c(N$rf3$J_girf, R$adv$J, NA), origins = c(NA, NA, length(od)),
                particles = c(NA, R$adv$settings$N, NA), repetitions = c(NA, R$adv$settings$M, NA),
                largest_inflation = c(infl_nfci, infl_dfa, infl_girf)), "table_computation")
wcsv(do.call(rbind, NUM), "numbers")
