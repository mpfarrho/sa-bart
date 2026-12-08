# Financial-shock application: cache of the GIRF rows of est_girf.R for all ten shock sizes
# (-6, -3, -2, -1, -0.5, 0.5, 1, 2, 3, 6 SD), structural and restricted GIRF, nonlinear and linear model.
# Writes girf_cache10.rds (measures below), girf_cache10_byhist.rds (sign and size measures by draw and
# history), girf_cache10_lin.rds (linear model) and girf_cache10_rows.csv (checks and interval inflation
# by row). Needs about 16 GB of memory.
# Run from the folder of this script:
#   Rscript extract_girf.R [folder with the EBP_*.rda rows, default results_irf] [output folder, default cache/girf]
#
# g(d): expected response to a shock of d SD, raw units, by draw, history (origin = last observed
# quarter), horizon (index 1 = impact) and variable. With a in {0.5, 1, 2, 3, 6}:
#   resp_d    g(d) / d                         per-SD response
#   odd_a     [g(a) - g(-a)] / (2a)            per-SD response at |a|, free of sign
#   sign_a    [g(a) + g(-a)] / a               per-SD response to +a minus per-SD response to -a
#   size_a    odd_a - odd_1                    size dependence free of sign (a != 1)
#   state_a   odd_a by history minus its average over histories (a = 1, 3)
# Scales: "unc" as modelled, "cum" with growth rates cumulated to levels. Per measure and scale: the
# time average over histories per draw (ta), posterior quantiles and SD by history (q, s), and per-draw
# regressions of the by-history measure on standardized states at the origin (reg).
args <- commandArgs(trailingOnly = TRUE)
irf <- if (length(args) > 0) args[1] else "results_irf"; sp <- if (length(args) > 1) args[2] else "cache/girf"
dir.create(sp, recursive = TRUE, showWarnings = FALSE)
source("func_data.R")
A <- c(0.5, 1, 2, 3, 6); D <- c(A, -A)
vt <- read.csv("data/variables.csv"); tfm_code <- setNames(vt$tfm, vt$code)
cum_fac <- function(v) { tfm <- tfm_code[v]; ifelse(v %in% c("EARGDP", "UKRGDP") | tfm == 1, 1 / 4, ifelse(tfm == 2, 1, 0)) }
probs <- c(.05, .16, .25, .5, .75, .84, .95)
key <- function(d) as.character(d)
row_file <- function(d, variant, b, m) file.path(irf, sprintf("EBP_%s_%s_b%d_%s_het.rda", d, variant, b, m))

# all files present?
need <- unlist(lapply(c("bart", "lin"), function(m) lapply(c("sgirf", "rgirf"), function(v) lapply(D, function(d) sapply(1:4, function(b) row_file(d, v, b, m))))))
miss <- need[!file.exists(need)]
if (length(miss)) { writeLines(miss, file.path(sp, "MISSING.txt")); stop(length(miss), " row files missing, see MISSING.txt") }

bind2 <- function(L) {                          # concatenate 4-d arrays along the history dimension
  n2 <- sapply(L, function(x) dim(x)[2]); d <- dim(L[[1]])
  out <- array(NA_real_, c(d[1], sum(n2), d[3], d[4]), list(dimnames(L[[1]])[[1]], unlist(lapply(L, function(x) dimnames(x)[[2]])), dimnames(L[[1]])[[3]], dimnames(L[[1]])[[4]]))
  at <- 0L; for (x in L) { out[, at + seq_len(dim(x)[2]), , ] <- x; at <- at + dim(x)[2] }
  out
}
diag_rows <- list()
full <- function(d, variant, m = "bart", mc = FALSE) {
  rows <- lapply(1:4, function(b) { e <- new.env(); load(row_file(d, variant, b, m), envir = e); e$res })
  g <- bind2(lapply(rows, function(r) r$hist$g))
  o <- order(as.Date(dimnames(g)[[2]])); g <- g[, o, , , drop = FALSE]
  Ysd <- rows[[1]]$meta$Ysd
  for (v in dimnames(g)[[4]]) g[, , , v] <- Ysd[v] * g[, , , v]
  ids <- lapply(rows, function(r) r$girf$parameter_ids)
  diag_rows[[length(diag_rows) + 1L]] <<- data.frame(mean = m, variant = variant, d = d, draws = dim(g)[1], histories = dim(g)[2],
    hist_unique = !anyDuplicated(dimnames(g)[[2]]), any_na = anyNA(g),
    ids_same = all(sapply(ids, identical, ids[[1]])), ids_null = is.null(ids[[1]]),
    max_inflation = max(sapply(rows, function(r) if (is.null(r$max_inflation)) NA_real_ else r$max_inflation)),
    fields = paste(names(rows[[1]]), collapse = " "), hist_fields = paste(names(rows[[1]]$hist), collapse = " "))
  out <- list(g = g, dates_all = rows[[1]]$meta$dates)
  if (mc && !is.null(rows[[1]]$hist$cmcse)) {
    c2 <- Reduce(`+`, lapply(rows, function(r) apply(r$hist$cmcse^2, c(1, 3, 4), sum)))
    out$mcvar <- sweep(c2, 3, Ysd[dimnames(g)[[4]]]^2, `*`) / dim(g)[2]^2          # MC variance of the time average, by draw
    ch <- do.call(rbind, lapply(rows, function(r) { x <- apply(r$hist$cmcse^2, 2:4, mean); matrix(x, dim(x)[1]) }))[o, , drop = FALSE]
    ch <- array(ch, c(dim(g)[2], dim(g)[3], dim(g)[4]), dimnames(g)[2:4])
    out$mcvar_hist <- sweep(ch, 3, Ysd[dimnames(g)[[4]]]^2, `*`) }                 # MC variance by history, mean over draws
  out
}
cumX <- function(X) { for (v in dimnames(X)[[4]]) { f <- cum_fac(v)
  if (f > 0) { for (h in 2:dim(X)[3]) X[, , h, v] <- X[, , h - 1, v] + X[, , h, v]; X[, , , v] <- f * X[, , , v] } }; X }

Yraw <- data_girf()$Yraw; Yr <- matrix(as.numeric(Yraw), nrow(Yraw), dimnames = list(NULL, colnames(Yraw)))
ma4 <- function(x) as.numeric(stats::filter(x, rep(1 / 4, 4), sides = 1))
states_at <- function(dts_all, dts) {
  Z <- cbind(EBP = Yr[, "EBP"], FEDFUNDS = Yr[, "FEDFUNDS"], GDP4 = ma4(Yr[, "GDPC1"]), CPI4 = ma4(Yr[, "CPIAUCSL"]),
             EMP4 = ma4(Yr[, "PAYEMS"]), SP4 = ma4(Yr[, "SP500"]))
  rec <- data.frame(from = as.Date(c("1980-01-01", "1981-07-01", "1990-07-01", "2001-01-01", "2007-10-01", "2020-01-01")),
                    to = as.Date(c("1980-07-01", "1982-10-01", "1991-01-01", "2001-10-01", "2009-04-01", "2020-04-01")))
  Z <- cbind(Z, REC = as.numeric(sapply(dts_all, function(x) any(x >= rec$from & x <= rec$to))))
  Z <- Z[match(dts, dts_all), , drop = FALSE]; stopifnot(all(is.finite(Z)))
  Dm <- cbind(EBPtop = as.numeric(Z[, "EBP"] >= quantile(Z[, "EBP"], .8)), LOWFF = as.numeric(Z[, "FEDFUNDS"] < .25),
              P0307 = as.numeric(dts >= as.Date("2003-01-01") & dts <= as.Date("2007-01-01")),
              POST08 = as.numeric(dts >= as.Date("2008-07-01")))
  W <- cbind(Z, Dm); W <- W[, apply(W, 2, sd) > 0, drop = FALSE]                 # a state that is constant over the origins is dropped
  list(raw = W, Z = scale(W))
}
hsel <- list(unc = c(q1 = 2L, q2 = 3L, q3 = 4L, q4 = 5L, q8 = 9L), cum = c(y1 = 5L, y2 = 9L, y4 = 17L))
qs <- function(x) c(quantile(x, c(.16, .5, .84), names = FALSE), mean(x > 0))
scan <- function(X, Z, scale, centre = FALSE, reg = TRUE) {
  ta <- apply(X, c(1, 3, 4), mean); if (centre) X <- sweep(X, c(1, 3, 4), ta)
  out <- list(ta = ta, q = signif(apply(X, 2:4, quantile, probs, names = FALSE), 5), s = signif(apply(X, 2:4, sd), 5), ppos = apply(X > 0, 2:4, mean))
  if (reg) { hs <- hsel[[scale]]; hs <- hs[hs <= dim(X)[3]]; vars <- dimnames(X)[[4]]; K <- ncol(Z)
    Km <- sum(colnames(Z) %in% c("EBP", "FEDFUNDS", "GDP4", "CPI4", "EMP4", "SP4", "REC"))   # multiple regression on the continuous states and the recession indicator, which come first
    P1 <- sweep(Z, 2, colSums(Z^2), `/`); Zm <- Z[, seq_len(Km)]; Pm <- Zm %*% solve(crossprod(Zm))
    R <- array(NA_real_, c(4, K, 2, length(hs), length(vars)), list(c("lo", "med", "hi", "ppos"), colnames(Z), c("uni", "multi"), names(hs), vars))
    for (v in vars) for (k in seq_along(hs)) { Y <- X[, , hs[k], v]
      R[, , "uni", k, v] <- apply(Y %*% P1, 2, qs); R[, seq_len(Km), "multi", k, v] <- apply(Y %*% Pm, 2, qs) }
    out$reg <- R }
  out
}
both <- function(X, Z, centre = FALSE, reg = TRUE) list(unc = scan(X, Z, "unc", centre, reg), cum = scan(cumX(X), Z, "cum", centre, reg))

keyvars <- c("GDPC1", "PAYEMS", "CPIAUCSL", "FEDFUNDS", "EBP", "SP500")
R <- list(); BH <- list()
for (variant in c("sgirf", "rgirf")) {
  G <- list(); MC <- list(); MH <- list()
  for (d in D) { f <- full(d, variant, mc = TRUE); G[[key(d)]] <- f$g; MC[[key(d)]] <- f$mcvar; MH[[key(d)]] <- f$mcvar_hist; dts_all <- f$dates_all; rm(f); gc() }
  dts <- as.Date(dimnames(G[[1]])[[2]]); st <- states_at(dts_all, dts); Z <- st$Z
  R[[variant]]$dates <- dts; R[[variant]]$Z <- Z; R[[variant]]$Zraw <- st$raw
  R[[variant]]$resp_ta <- lapply(G, function(g) apply(g, c(1, 3, 4), mean))               # time average of g(d), uncumulated, by draw
  for (d in D) { R[[variant]]$resp[[key(d)]] <- both(G[[key(d)]] / d, Z); cat(variant, "resp", d, "done\n") }
  kv <- intersect(keyvars, dimnames(G[[1]])[[4]]); hc <- hsel$cum[hsel$cum <= dim(G[[1]])[3]]
  for (a in A) {
    odd <- (G[[key(a)]] - G[[key(-a)]]) / (2 * a); sgn <- (G[[key(a)]] + G[[key(-a)]]) / a
    R[[variant]]$odd[[key(a)]] <- both(odd, Z); R[[variant]]$sign[[key(a)]] <- both(sgn, Z)
    if (a %in% c(1, 3)) R[[variant]]$state[[key(a)]] <- both(odd, Z, centre = TRUE)
    if (a != 1) R[[variant]]$size[[key(a)]] <- both(odd - (G[["1"]] - G[["-1"]]) / 2, Z)
    R[[variant]]$mcvar_sign[[key(a)]] <- (MC[[key(a)]] + MC[[key(-a)]]) / a^2
    R[[variant]]$mcvar_hist_sign[[key(a)]] <- (MH[[key(a)]] + MH[[key(-a)]]) / a^2
    # by draw and history, cumulated scale, selected horizons and variables (4 significant digits)
    BH[[variant]]$odd[[key(a)]] <- signif(cumX(odd)[, , hc, kv, drop = FALSE], 4)
    BH[[variant]]$sign[[key(a)]] <- signif(cumX(sgn)[, , hc, kv, drop = FALSE], 4)
    rm(odd, sgn); gc(); cat(variant, "a =", a, "done\n")
  }
  rm(G, MC, MH); gc()
}
saveRDS(R, file.path(sp, "girf_cache10.rds")); saveRDS(BH, file.path(sp, "girf_cache10_byhist.rds")); rm(R, BH); gc()

# linear model: per-draw time average of g(d) for every size and both variants, and the checks that
# the response per SD is the same for every size and history
L <- list()
for (variant in c("sgirf", "rgirf")) { ref <- NULL
  for (d in D) { g <- full(d, variant, "lin")$g; L[[variant]]$resp_ta[[key(d)]] <- apply(g, c(1, 3, 4), mean)
    r <- g / d; if (is.null(ref)) ref <- r
    L[[variant]]$check[[key(d)]] <- c(max_abs_resp = max(abs(r)), max_dev_from_first_size = max(abs(r - ref)),
                                      max_dev_across_histories = max(abs(sweep(r, c(1, 3, 4), apply(r, c(1, 3, 4), mean)))))
    rm(g, r); gc(); cat("lin", variant, d, "done\n") } }
saveRDS(L, file.path(sp, "girf_cache10_lin.rds"))
write.csv(do.call(rbind, diag_rows), file.path(sp, "girf_cache10_rows.csv"), row.names = FALSE)
cat("done\n")
