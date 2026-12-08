# Figures, tables and quoted numbers of the paper, each from its source file in outputs/source/
# (written by outputs_data.R, fig_example.R and fig_linear_check.R) and from data/variables.csv.
# Greyscale: one distribution as 50 and 68 % bands with a solid median, a second one as a dashed
# median with dotted 68 % edges.
# Run from the folder of this script:
#   Rscript outputs.R [output folder, default outputs]
# Figures of the main text go to <output folder>/figures, those of the appendix to its subfolder
# z_app, the tables to <output folder>/tables and the quoted numbers to <output folder>/numbers.txt.
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(grid) })
source("theme_paper.R")
a <- commandArgs(TRUE); out <- if (length(a) > 0) a[1] else "outputs"; src <- "outputs/source"
fig <- file.path(out, "figures"); dir.create(file.path(fig, "z_app"), showWarnings = FALSE, recursive = TRUE)
tab <- file.path(out, "tables"); dir.create(tab, showWarnings = FALSE)
rd <- function(name) read.csv(file.path(src, paste0(name, ".csv")), stringsAsFactors = FALSE)
W <- 6.4                                                # text width in inches
sv <- function(p, name, h, app = FALSE, w = W) { ggsave(file.path(fig, if (app) "z_app" else "", paste0(name, ".pdf")), p, width = w, height = h); message("saved ", name) }
th <- theme_paper(8) + theme(legend.position = "bottom", legend.key.width = unit(20, "pt"), legend.key.height = unit(9, "pt"), legend.margin = margin(0, 0, 0, 0),
                             legend.title = element_blank(), axis.text = element_text(size = 6.5), plot.margin = margin(2, 6, 2, 2))
short <- c(GDPC1 = "Real GDP", PCECC96 = "Consumption", RDI = "Disposable income", INDPRO = "Industrial production", PCECTPI = "PCE prices",
           HPI = "House prices", MR = "Mortgage rate", PAYEMS = "Employment", UNRATE = "Unemployment rate", FEDFUNDS = "Federal funds rate",
           GS10 = "10-year yield", EBP = "EBP", NFCI = "NFCI", SP500 = "S&P 500", CPIAUCSL = "CPI",
           EARGDP = "Euro area real GDP", UKRGDP = "UK real GDP", USDEUR = "USD per EUR", EXUSUKx = "USD per GBP")
lab <- function(d, vv, labels = short) { d$variable <- factor(labels[d$variable], labels[vv]); d }
pad <- function(d, lo = "p16", hi = "p84", zero = TRUE, mult = .06, extra = NULL) do.call(rbind, lapply(split(d, d$variable, drop = TRUE), function(x) {
  r <- range(x[[lo]], x[[hi]], if (!is.null(extra)) x[[extra]], if (zero) 0, na.rm = TRUE); data.frame(variable = x$variable[1], y = r + c(-1, 1) * mult * diff(r)) }))
qlab <- function(d) { y <- format(d, "%Y"); q <- paste0("Q", (as.integer(format(d, "%m")) - 1) %/% 3 + 1); ifelse(!duplicated(y), paste0(q, "\n", y), q) }
fl <- c("Median" = "black", "50 %" = col_band_inner, "68 %" = col_band_outer); lt <- c("Median" = "dashed", "68 %" = "dotted")
key_band <- function(data, params, size) if (identical(data$fill, "black")) draw_key_path(transform(data, colour = "black", linewidth = lw_median, linetype = 1, alpha = NA), params, size) else
  draw_key_rect(data, params, size)
leg <- theme(legend.title = element_text(size = 7), legend.title.position = "left", legend.spacing.x = unit(18, "pt"), legend.key.spacing.x = unit(5, "pt"))
# bands for the data frame s, lines for r (columns p16 ... p84 and the x variable); one legend heading per series
bw <- function(s, r, x, band, line, edges = TRUE, ncol = 4, extra = NULL) {
  p <- ggplot(s, aes(.data[[x]])) + geom_ribbon(aes(ymin = p16, ymax = p84, fill = "68 %"), key_glyph = key_band, show.legend = c(fill = TRUE, linetype = FALSE)) +
    geom_ribbon(aes(ymin = p25, ymax = p75, fill = "50 %"), key_glyph = key_band, show.legend = c(fill = TRUE, linetype = FALSE)) +
    geom_hline(yintercept = 0, linewidth = lw_ref, colour = col_ref)
  if (edges) p <- p + geom_line(data = r, aes(y = p16, linetype = "68 %"), linewidth = lw_ref * 1.3) + geom_line(data = r, aes(y = p84, linetype = "68 %"), linewidth = lw_ref * 1.3)
  cols <- c("variable", "p16", "p84", extra)
  p + geom_line(data = r, aes(y = p50, linetype = "Median"), linewidth = lw_line) + geom_line(aes(y = p50), linewidth = lw_median) +
    geom_blank(data = pad(rbind(s[cols], if (edges) r[cols]), extra = extra), aes(x = s[[x]][1], y = y)) +
    scale_fill_manual(name = paste0(band, ":"), values = fl, limits = names(fl), guide = guide_legend(order = 1)) +
    scale_linetype_manual(name = paste0(line, ":"), values = if (edges) lt else lt[1], limits = names(if (edges) lt else lt[1]), guide = guide_legend(order = 2)) +
    facet_wrap(~ variable, ncol = ncol, scales = "free_y") + scale_y_paper() + coord_cartesian(expand = FALSE) + th + leg
}

# ------------------------------------------------------------------------------------------------
# Financial conditions
# ------------------------------------------------------------------------------------------------
# expected response per unit of the NFCI surprise, reduced form against the structural scenario
v12 <- c("GDPC1", "PCECC96", "INDPRO", "PAYEMS", "UNRATE", "PCECTPI", "FEDFUNDS", "GS10", "EBP", "NFCI", "SP500", "HPI")
n <- lab(rd("s5_nfci_responses"), v12); n$date <- as.Date(n$date); n_rf <- subset(n, kind == "rf"); n_st <- subset(n, kind == "st")
xq <- scale_x_date(breaks = sort(unique(n_rf$date)), labels = qlab); yn <- labs(x = NULL, y = "Response per unit of the NFCI surprise")
xyr <- scale_x_date(breaks = as.Date(c("2018-01-01", "2019-01-01")), date_labels = "%Y")              # six columns: one tick per year
tight <- theme(strip.text = element_text(size = 7), strip.clip = "off", axis.text = element_text(size = 6), panel.spacing.x = unit(5, "pt"))
sv(bw(n_rf, n_st, "date", "Reduced form", "Structural", ncol = 6) + xyr + yn + tight, "s5_nfci_responses", 2.3)

# appendix: the other sizes (+1 and +6 index points, medians in blue and red) over the figure for +3
z <- lab(rd("s5_nfci_sizes"), v12); z$date <- as.Date(z$date)
z_rf <- subset(z, kind == "rf" & size == 3); z_st <- subset(z, kind == "st" & size == 3)
oth <- subset(z, size != 3); oth$size <- factor(paste0("+", oth$size), c("+1", "+6"))
cl_sz <- c("+1" = unname(col_bands["low"]), "+6" = unname(col_bands["bc"]))
p_sz <- bw(z_rf, z_st, "date", "Reduced form (+3)", "Structural (+3)", ncol = 4) +
  geom_line(data = subset(oth, kind == "rf"), aes(y = p50, colour = size), linewidth = lw_line, linetype = "solid") +
  geom_line(data = subset(oth, kind == "st"), aes(y = p50, colour = size), linewidth = lw_line, linetype = "dashed", show.legend = FALSE) +
  scale_colour_manual(name = "Sizes:", values = cl_sz, limits = names(cl_sz), guide = guide_legend(order = 3)) +
  xq + yn + theme(legend.key.width = unit(14, "pt"), legend.spacing.x = unit(8, "pt"), legend.key.spacing.x = unit(3, "pt"),
                  legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5))
sv(p_sz, "s5_nfci_sizes", 4.7, app = TRUE)

# appendix: shocks of the first quarter that deliver the increase, shares of the squared length by block. The
# label of a single shock adds its median in SD, the number to the right is the squared length.
kinds <- c(rf = "Reduced form", st = "Structural"); gl <- c(macro = "Macro", credit = "Financial", policy = "Policy", financial = "Fin. markets")
g <- rd("s5_nfci_shocks"); tot <- subset(g, block == "all"); g <- subset(g, block != "all")
g$block <- factor(gl[g$block], gl); g <- g[order(g$kind, g$block), ]
g$hi <- ave(g$share, g$kind, FUN = cumsum); g$lo <- g$hi - g$share
g$yy <- match(g$kind, rev(names(kinds))); tot$yy <- match(tot$kind, rev(names(kinds)))
g$lab <- ifelse(is.na(g$shock), sprintf("%s %.0f %%", g$block, 100 * g$share), sprintf("%s %.0f %% (%+.1f SD)", g$block, 100 * g$share, g$shock))
g$w <- nchar(g$lab) * .0088; g$fits <- g$w <= g$share; g$lab[g$share < .005] <- ""
ab <- subset(g, !fits & lab != ""); ab$lx <- pmin(pmax((ab$lo + ab$hi) / 2, ab$w / 2), 1 - ab$w / 2)
ab <- do.call(rbind, lapply(split(ab, ab$kind, drop = TRUE), function(x) { x <- x[order(x$lx), ]
  for (i in seq_len(nrow(x))[-1]) x$lx[i] <- max(x$lx[i], x$lx[i - 1] + (x$w[i - 1] + x$w[i]) / 2 + .02); x }))
fills <- c(Macro = "grey25", Financial = "grey50", Policy = "grey68", "Fin. markets" = "grey86")
p <- ggplot(g) + geom_rect(aes(xmin = lo, xmax = hi, ymin = yy - .3, ymax = yy, fill = block), colour = "white", linewidth = .25) +
  geom_segment(data = ab, aes(x = (lo + hi) / 2, xend = pmin(pmax((lo + hi) / 2, lx - w / 2 + .02), lx + w / 2 - .02), y = yy + .01, yend = yy + .16), linewidth = lw_ref, colour = "grey40") +
  geom_text(data = ab, aes(x = lx, y = yy + .24, label = lab), size = 1.9) +
  geom_text(data = subset(g, fits), aes(x = (lo + hi) / 2, y = yy - .15, label = lab, colour = block), size = 1.9, show.legend = FALSE) +
  geom_text(data = tot, aes(x = 1.015, y = yy - .15, label = sprintf("%.0f", norm2)), hjust = 0, size = 2.4) +
  scale_colour_manual(values = c(Macro = "white", Financial = "white", Policy = "black", "Fin. markets" = "black")) +
  scale_fill_manual(values = fills, breaks = names(fills)) +
  scale_x_continuous(labels = function(x) paste0(100 * x), breaks = seq(0, 1, .25), limits = c(0, 1.07), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:2 - .15, labels = rev(unname(kinds)), limits = c(.62, 2.36), expand = c(0, 0)) +
  labs(x = "Share of the squared length of the shocks (percent)", y = NULL) + th + theme(panel.grid = element_blank())
sv(p, "s5_nfci_shocks", 1.5, app = TRUE)

# ------------------------------------------------------------------------------------------------
# Stress test scenarios
# ------------------------------------------------------------------------------------------------
# severely adverse minus baseline, three against five restricted variables, with the Fed's paths
vs <- c("GDPC1", "PAYEMS", "RDI", "PCECTPI", "FEDFUNDS", "MR", "HPI", "SP500")
x <- lab(rd("s5_stress_deviation"), vs); x$date <- as.Date(x$date); x <- x[order(x$nvar, x$variable, x$date), ]
xy <- scale_x_date(date_labels = "%Y", breaks = as.Date(c("2026-01-01", "2027-01-01", "2028-01-01"))); yd <- labs(x = NULL, y = "Adverse minus baseline")
cross <- function(d) geom_point(data = d, aes(y = fed, shape = "Fed path"), fill = "white", colour = "black", size = 1.25, stroke = .45, na.rm = TRUE)
sc_fed <- scale_shape_manual(name = NULL, values = c("Fed path" = 21), guide = guide_legend(order = 3, override.aes = list(fill = "white", colour = "black", size = 1.5, stroke = .5)))
xc_pad <- coord_cartesian(xlim = as.Date(c("2025-11-25", "2028-11-10")), expand = FALSE)
x3 <- subset(x, nvar == 3); x5 <- subset(x, nvar == 5)
sv(bw(x3, x5, "date", "Three variables", "Five variables", extra = "fed") + cross(x5) + sc_fed + xy + xc_pad + yd +
   theme(legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5), legend.spacing.x = unit(10, "pt"), legend.key.width = unit(16, "pt")), "s5_stress_deviation", 2.3)

# appendix: the Fed's paths of the restricted variables with one standard deviation of the soft restriction
rv <- c(CPIAUCSL = "CPI inflation", UNRATE = "Unemployment rate", GS10 = "10-year yield", HPI = "House prices", SP500 = "Equity prices")
pt <- lab(rd("s5_stress_paths"), names(rv), rv); pt$date <- as.Date(pt$date)
hi <- subset(pt, path == "history"); last <- hi[hi$date == max(hi$date), ]
pth <- do.call(rbind, lapply(c("baseline", "adverse"), function(s) rbind(transform(last, path = s, sd = 0), subset(pt, path == s))))   # paths start at the last observation
pth$scenario <- factor(pth$path, c("baseline", "adverse"), c("Baseline", "Severely adverse"))
p <- ggplot(pth, aes(date)) + geom_ribbon(aes(ymin = value - sd, ymax = value + sd, group = scenario), fill = col_band_outer) +
  geom_line(data = hi, aes(y = value), linewidth = lw_line) + geom_line(aes(y = value, linetype = scenario), linewidth = lw_median) +
  facet_wrap(~ variable, scales = "free_y", nrow = 1) + scale_linetype_manual(values = c(Baseline = "dashed", `Severely adverse` = "solid")) +
  scale_x_date(date_labels = "%Y", breaks = as.Date(paste0(c(2022, 2025, 2028), "-01-01"))) + scale_y_paper() + labs(x = NULL, y = NULL) + th
sv(p, "s5_stress_paths", 1.9, app = TRUE)

# appendix: levels of the variables of the main figure, history, unconditional forecast and the five-variable scenarios
lv <- lab(rd("s5_stress_levels"), vs); lv$date <- as.Date(lv$date)
hi8 <- subset(lv, path == "history"); anc <- hi8[hi8$date == max(hi8$date), ]
sl <- c(unconditional = "Unconditional", baseline = "Baseline (5-var)", adverse = "Severely adverse (5-var)")
lv <- do.call(rbind, lapply(names(sl), function(s) rbind(transform(anc, path = s, p16 = p50, p84 = p50), subset(lv, path == s))))
lv$scenario <- factor(sl[lv$path], sl)
p <- ggplot() + geom_vline(xintercept = max(hi8$date), linewidth = lw_ref, linetype = "dotted", colour = col_ref_v) +
  geom_ribbon(data = lv, aes(x = date, ymin = p16, ymax = p84, fill = scenario), alpha = alpha_scen_ribbon) +
  geom_line(data = hi8, aes(x = date, y = p50), colour = "black", linewidth = lw_line) +
  geom_line(data = lv, aes(x = date, y = p50, colour = scenario), linewidth = lw_median) +
  facet_wrap(~ variable, ncol = 4, scales = "free_y") +
  scale_colour_manual(values = c("Unconditional" = "grey45", "Baseline (5-var)" = unname(col_bands["low"]), "Severely adverse (5-var)" = unname(col_bands["bc"]))) +
  scale_fill_manual(values = c("Unconditional" = "grey75", "Baseline (5-var)" = unname(col_bands["low"]), "Severely adverse (5-var)" = unname(col_bands["bc"]))) +
  scale_x_date(date_labels = "%Y", breaks = as.Date(c("2022-01-01", "2025-01-01", "2028-01-01"))) + scale_y_paper() + labs(x = NULL, y = NULL) + th + theme(legend.text = element_text(size = 7))
sv(p, "s5_stress_levels", 2.8, app = TRUE)

# appendix: identified shocks over the sample with the shocks that deliver the five-variable scenarios appended.
# The quarters of 2020 are shown in a compressed window with their values divided by a round factor.
SER <- c(credit = "Financial shock", policy = "Policy shock", macro = "Macro shocks, RMS", financial = "Fin.-market shocks, RMS")
qv <- c("p16", "p25", "p50", "p75", "p84")
s <- rd("s5_shocks_history"); s$date <- as.Date(s$date); s$series <- factor(SER[s$series], SER); s$model <- factor("model")
Hs <- subset(s, path == "history"); Sc <- subset(s, path != "history"); Sc$scen <- factor(Sc$path, c("baseline", "adverse"), c("Baseline", "Severely adverse"))
scol <- c(Baseline = unname(col_bands["low"]), "Severely adverse" = unname(col_bands["bc"]))
ref <- data.frame(series = factor(SER, SER), y = c(0, 0, 1, 1))        # 0 for single shocks, 1 = RMS under the model
lim_d <- list(c(-4, 7), c(-6, 7), c(0, 4), c(0, 3.5))                  # axis range per series outside 2020
nber <- data.frame(from = as.Date(c("1980-03-01", "1981-09-01", "1990-09-01", "2001-03-01", "2007-12-01", "2020-02-01")),
                   to   = as.Date(c("1980-09-01", "1982-12-01", "1991-03-01", "2001-12-01", "2009-06-01", "2020-04-01")))
clamp_nber <- function(dates) { ep <- nber[nber$to >= min(dates) & nber$from <= max(dates), , drop = FALSE]
  ep$from <- pmin(pmax(ep$from, min(dates)), max(dates)); ep$to <- pmin(pmax(ep$to, min(dates)), max(dates)); ep }
ep_cov <- nber[nber$from >= as.Date("2020-01-01"), ]
cov <- Hs[format(Hs$date, "%Y") == "2020", ]
kf <- do.call(rbind, lapply(split(cov, cov$series, drop = TRUE), function(d) { lim <- lim_d[[as.integer(d$series[1])]]
  k <- c(2, 5, 10, 20, 50)[which(sapply(c(2, 5, 10, 20, 50), function(k) max(d$p84) / k <= .95 * lim[2] && min(d$p16) / k >= .95 * lim[1]))[1]]
  data.frame(model = d$model[1], series = d$series[1], k = k) }))
tk <- do.call(rbind, lapply(seq_len(nrow(kf)), function(j) { sr <- kf$series[j]; k <- kf$k[j]; lim <- lim_d[[as.integer(sr)]]; d <- cov[cov$series == sr, ]
  b <- scales::breaks_extended(n = 4)(c(min(d$p16), max(d$p84))); b <- b[b != 0 & b / k > .95 * lim[1] & b / k < .95 * lim[2]]
  b <- if (sr %in% SER[3:4]) max(b) else c(if (any(b < 0)) min(b[b < 0]), if (any(b > 0)) max(b[b > 0]))
  data.frame(model = kf$model[j], series = sr, y = b / k, lab = b) }))
last <- Hs[Hs$date == max(Hs$date), ]                                  # scenario lines start from the last quarter of the sample
SJ <- rbind(Sc, do.call(rbind, lapply(levels(Sc$scen), function(sc) transform(last, scen = factor(sc, levels(Sc$scen)))))[names(Sc)])
SJ <- SJ[order(SJ$series, SJ$scen, SJ$date), ]
x_fc <- as.Date("2025-11-15")
ct <- covid_time(as.Date("2020-01-01"), as.Date("2020-10-01"), stretch_post = 1.6)
HL <- merge(transform(Hs, win = ct$window(date)), kf, all.x = TRUE); HL$k[HL$win != "covid"] <- 1
for (v in qv) HL[[v]] <- HL[[v]] / HL$k
HL$x <- ct$x(HL$date); HL$grp <- interaction(HL$model, HL$series, HL$win)
SL <- transform(SJ, x = ct$x(date))
lims <- do.call(rbind, lapply(seq_along(SER), function(i) data.frame(series = factor(SER[i], SER), y = lim_d[[i]], x = 2000, row.names = NULL)))
ref_L <- do.call(rbind, lapply(seq_len(nrow(kf)), function(j) { y <- ref$y[as.integer(kf$series[j])]
  data.frame(model = kf$model[j], series = kf$series[j], x0 = c(-Inf, ct$left, ct$right), x1 = c(ct$left, ct$right, Inf), y = c(y, y / kf$k[j], y)) }))
ticks_L <- transform(merge(tk[c("model", "series", "lab")], kf), value = lab)
fac_L <- transform(kf, top = sapply(lim_d, `[`, 2)[as.integer(series)])
ep_p <- clamp_nber(Hs$date[Hs$date < ct$from])
p <- ggplot(HL, aes(x)) +
  shade_episodes(ct$x(ep_p$from), ct$x(ep_p$to)) +
  covid_shade(ct, ep_cov$from, ep_cov$to) +
  bar_episodes(ct$x(c(ep_p$from, ep_cov$from)), ct$x(c(ep_p$to, ep_cov$to))) +
  geom_blank(data = lims, aes(x = x, y = y)) +
  geom_ribbon(aes(ymin = p16, ymax = p84, group = grp), fill = col_band_outer) +
  geom_ribbon(aes(ymin = p25, ymax = p75, group = grp), fill = col_band_inner) +
  geom_segment(data = ref_L, aes(x = x0, xend = x1, y = y, yend = y), linewidth = lw_ref, colour = col_ref, inherit.aes = FALSE) +
  geom_line(aes(y = p50, group = grp), linewidth = lw_line, colour = col_median) +
  geom_vline(xintercept = ct$x(x_fc), linewidth = lw_ref, colour = col_ref_v, linetype = "dashed") +
  geom_ribbon(data = SL[SL$date > max(Hs$date), ], aes(ymin = p16, ymax = p84, fill = scen, group = scen), alpha = alpha_scen_ribbon) +
  geom_line(data = SL, aes(y = p50, colour = scen, group = scen), linewidth = lw_median) +
  covid_borders(ct) +
  covid_axis(ct, ticks_L, fac_L, base_size = 8) +
  scale_colour_manual(values = scol, name = NULL) + scale_fill_manual(values = scol, name = NULL) +
  facet_grid(series ~ model, scales = "free_y") + scale_y_paper() +
  scale_x_covid(ct, breaks = as.Date(paste0(seq(1980, 2010, 10), "-01-01")), marks = x_fc) +
  coord_cartesian(expand = FALSE, clip = "off") + labs(x = NULL, y = NULL) +
  theme_paper(8) + theme(legend.position = "bottom", legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0),
                         panel.spacing.x = unit(10, "pt"), panel.spacing.y = unit(12, "pt"), strip.text.x = element_blank(), plot.margin = margin(9, 3, 2, 2))
sv(p, "s5_shocks_history", 5, app = TRUE)

# ------------------------------------------------------------------------------------------------
# Financial shocks
# ------------------------------------------------------------------------------------------------
# Three rows: structural GIRF as bands with the restricted GIRF as lines, their difference by draw, and the size
# row from the structural GIRF. Each panel is its own plot, so that the panels of a variable are aligned across
# the rows although their axes differ.
vg <- c(EBP = "EBP", GDPC1 = "Real GDP", PAYEMS = "Employment", CPIAUCSL = "CPI", FEDFUNDS = "Federal funds rate", GS10 = "10-year yield", SP500 = "S&P 500")
cs <- lab(rd("s5_credit_shock"), names(vg), vg)
st <- subset(cs, panel == "structural"); re <- subset(cs, panel == "restricted"); df <- subset(cs, panel == "difference"); sz <- subset(cs, panel == "size")
sz$sgn <- ifelse(sz$d < 0, "neg", "pos")
small <- theme(strip.text = element_text(size = 6.5), strip.clip = "off", axis.text = element_text(size = 6))
col_lo <- unname(col_bands["low"]); col_hi <- unname(col_bands["bc"])
et <- data.frame(d = c(-3, 3), lab = c("looser", "tighter"), col = c(col_lo, col_hi))
one <- function(d, k) d[d$variable == vg[[k]], ]
first <- function(k, s) if (k == 1) s                    # title of the vertical axis in the first column only
mid <- function(k, s) if (k == 4) s                      # title of the horizontal axis below the middle column only
cell <- theme(axis.text = element_text(size = 6), axis.title = element_text(size = 7), plot.margin = margin(2, 3, 2, 2))
cell_r3 <- theme(axis.text = element_text(size = 6), axis.title = element_text(size = 7), plot.margin = margin(9, 3, 2, 2))
bands <- function(d, x) ggplot(d, aes(.data[[x]])) + geom_ribbon(aes(ymin = p16, ymax = p84), fill = col_band_outer) + geom_ribbon(aes(ymin = p25, ymax = p75), fill = col_band_inner) +
  geom_hline(yintercept = 0, linewidth = lw_ref, colour = col_ref)
r1 <- lapply(seq_along(vg), function(k) suppressMessages(bw(one(st, k), one(re, k), "h", "Structural", "Restricted", ncol = 1) + scale_x_continuous(breaks = c(0, 8, 16)) +
  scale_y_continuous(breaks = scales::breaks_extended(4)) + labs(x = NULL, y = first(k, "Response,\n+1 SD shock")) + small + cell + theme(axis.text.x = element_blank())))
r2 <- lapply(seq_along(vg), function(k) bands(one(df, k), "h") + geom_line(aes(y = p50), linewidth = lw_median) + geom_blank(data = pad(one(df, k), mult = .08), aes(x = 0, y = y)) +
  scale_x_continuous(breaks = c(0, 8, 16)) + scale_y_continuous(breaks = scales::breaks_extended(3)) + coord_cartesian(expand = FALSE) +
  labs(x = mid(k, "Quarters after the shock"), y = first(k, "Structural\nminus restricted")) + th + cell)
# values outside the axis of the size row are cut by the panel, not moved onto its border
r3 <- lapply(seq_along(vg), function(k) ggplot(one(sz, k), aes(d, group = sgn)) +
  geom_ribbon(aes(ymin = p16, ymax = p84), fill = col_band_outer) + geom_ribbon(aes(ymin = p25, ymax = p75), fill = col_band_inner) +
  geom_hline(yintercept = 0, linewidth = lw_ref, colour = col_ref) +
  geom_vline(xintercept = 0, linewidth = lw_ref, colour = col_ref) +
  geom_vline(xintercept = 1, linewidth = lw_ref, linetype = "dotted", colour = "grey30") +
  geom_line(aes(y = p50), linewidth = lw_median) + geom_point(aes(y = p50), size = .5) +
  bar_episodes(-6, 0, fill = col_lo, height_pt = 2.2) + bar_episodes(0, 6, fill = col_hi, height_pt = 2.2) +
  (if (k == 1) geom_text(data = et, aes(x = d, y = 50, label = lab), colour = et$col, inherit.aes = FALSE, vjust = -0.45, size = 1.9, fontface = "italic")) +
  scale_x_continuous(breaks = c(-6, -3, 0, 3, 6)) + scale_y_continuous(breaks = c(-50, 0, 50)) +
  coord_cartesian(xlim = c(-6, 6), ylim = c(-50, 50), expand = FALSE, clip = if (k == 1) "off" else "on") +
  labs(x = mid(k, "Size of the shock in SD"), y = first(k, "Against +1 SD,\npercent")) + th + cell_r3 + (if (k > 1) theme(axis.text.y = element_blank())))
sv(wrap_plots(c(r1, r2, r3), ncol = 7, heights = c(.58, .58, .44), guides = "collect") & theme(legend.position = "top", legend.box.spacing = unit(2, "pt")), "s5_credit_shock", 3.1)

# appendix: structural GIRF of the foreign block (held on its baseline path in the restricted GIRF)
vf <- c("EARGDP", "UKRGDP", "USDEUR", "EXUSUKx"); f <- lab(rd("s5_credit_shock_foreign"), vf)
p <- ggplot(f, aes(h)) + geom_ribbon(aes(ymin = p16, ymax = p84), fill = col_band_outer) + geom_ribbon(aes(ymin = p25, ymax = p75), fill = col_band_inner) +
  geom_hline(yintercept = 0, linewidth = lw_ref, colour = col_ref) + geom_line(aes(y = p50), linewidth = lw_median) + geom_blank(data = pad(f), aes(x = 0, y = y)) +
  facet_wrap(~ variable, ncol = 4, scales = "free_y") + scale_x_continuous(breaks = seq(0, 16, 4)) + scale_y_paper() + coord_cartesian(expand = FALSE) +
  labs(x = "Quarters after the shock", y = "Response to a +1 SD shock") + th
sv(p, "s5_credit_shock_foreign", 1.7, app = TRUE)

# appendix: sign asymmetry at two years by forecast origin, with the premium at the origin
pn <- c(SP500 = "S&P 500", PAYEMS = "Employment", EBP_origin = "EBP at the origin")
sq <- lab(rd("s5_credit_shock_sign_origin"), names(pn), pn); sq$date <- as.Date(sq$date)
eb <- subset(sq, variable == pn[3]); eb$p16 <- eb$p84 <- eb$p50; sq <- subset(sq, variable != pn[3])
rec <- data.frame(from = as.Date(c("1980-01-01", "1981-07-01", "1990-07-01", "2001-01-01", "2007-10-01", "2020-01-01")),
                  to = as.Date(c("1980-07-01", "1982-10-01", "1991-01-01", "2001-10-01", "2009-04-01", "2020-04-01")))
p <- ggplot(sq, aes(date)) + shade_episodes(rec$from, rec$to) + geom_ribbon(aes(ymin = p16, ymax = p84), fill = col_band_outer) + geom_ribbon(aes(ymin = p25, ymax = p75), fill = col_band_inner) +
  geom_hline(yintercept = 0, linewidth = lw_ref, colour = col_ref) + geom_line(aes(y = p50), linewidth = lw_median) + geom_line(data = eb, aes(y = p50), linewidth = lw_line) +
  geom_blank(data = pad(rbind(sq, eb)), aes(x = min(sq$date), y = y)) + facet_wrap(~ variable, ncol = 1, scales = "free_y") +
  scale_x_paper() + scale_y_paper() + coord_cartesian(expand = FALSE) + labs(x = "Forecast origin", y = NULL) + th
sv(p, "s5_credit_shock_sign_origin", 4.3, app = TRUE)

# ------------------------------------------------------------------------------------------------
# Methods appendix: bivariate example
# ------------------------------------------------------------------------------------------------
# Unconditional forecast as filled grey regions (50 and 68 %), every other forecast as the contour of its 68 %
# region with a dot at its mean; marginal densities along the panel edges.
e <- rd("example_joint"); H <- max(e$h); r <- 2; xl <- c(-5.7, 3.1); yl <- c(-4.7, 4.7)
rows <- c(a = "(a) Hard restriction", b = "(b) Soft restriction", c = "(c) Soft, Bayesian update")
lab_h <- function(h) factor(sprintf("h == %d", h), sprintf("h == %d", seq_len(H)))
e$hl <- lab_h(e$h); e$rw <- factor(rows[e$row], rows)
cont <- subset(e, layer == "contour"); marg <- subset(e, layer == "marginal"); mu <- subset(e, layer == "mean")
lev <- c("myopic", "scenario", "bayes")                 # the filled unconditional forecast is named in the caption
cols <- c(myopic = "black", scenario = unname(col_bands["low"]), bayes = unname(col_bands["bc"]))
ltys <- c(myopic = "dashed", scenario = "solid", bayes = "solid")
lwds <- c(myopic = 0.45, scenario = 0.55, bayes = 0.55)
labs_fc <- c(myopic = "myopic forecast", scenario = "scenario forecast", bayes = "Bayesian update")
# one layer per forecast: groups within a layer are drawn in the order of their names, not of the data
path <- function(d, fc, thin = 1) { d <- d[d$fc == fc, ]
  geom_path(data = d, aes(group = grp), linewidth = thin * lwds[[fc]]) }
uc <- cont[cont$fc == "unconditional", ]; um <- marg[marg$fc == "unconditional", ]
um_poly <- do.call(rbind, lapply(split(um, um$grp), function(d)      # close the marginal curve along its edge
  if (d$ax[1] == "g") rbind(d, transform(d[nrow(d):1, ], f = yl[1])) else rbind(d, transform(d[nrow(d):1, ], g = xl[1]))))
p <- ggplot(mapping = aes(g, f, colour = fc, linetype = fc)) +
  geom_polygon(data = uc[uc$outer, ],  aes(g, f, group = grp), inherit.aes = FALSE, fill = col_band_outer) +
  geom_polygon(data = uc[!uc$outer, ], aes(g, f, group = grp), inherit.aes = FALSE, fill = col_band_inner) +
  geom_polygon(data = um_poly, aes(g, f, group = grp), inherit.aes = FALSE, fill = col_band_outer) +
  geom_hline(yintercept = 0, linewidth = lw_ref, colour = "white") + geom_vline(xintercept = 0, linewidth = lw_ref, colour = "white") +
  geom_segment(data = data.frame(hl = lab_h(H), rw = factor(rows[["a"]], rows)), aes(x = -Inf, xend = Inf, y = r, yend = r), inherit.aes = FALSE,
               linewidth = lw_ref, linetype = "dotted") +
  path(cont, "bayes") + path(cont, "scenario") + path(cont, "myopic") +
  path(marg, "bayes", 0.8) + path(marg, "scenario", 0.8) + path(marg, "myopic", 0.8) +
  geom_point(data = mu[mu$fc == "unconditional", ], size = 0.9, colour = "white") +
  geom_point(data = mu[mu$fc %in% c("scenario", "bayes"), ], size = 0.9, show.legend = FALSE) +
  geom_point(data = mu[mu$fc == "myopic", ], size = 0.9, shape = 1, stroke = 0.5, show.legend = FALSE) +
  facet_grid(rw ~ hl, labeller = labeller(hl = label_parsed, rw = label_value)) +
  scale_colour_manual(values = cols, labels = labs_fc, breaks = lev, name = NULL) +
  scale_linetype_manual(values = ltys, labels = labs_fc, breaks = lev, name = NULL) +
  scale_x_continuous(breaks = c(-2, 0, 2)) + scale_y_continuous(breaks = c(-2, 0, 2)) +
  coord_cartesian(expand = FALSE, xlim = xl, ylim = yl) +
  labs(x = "Growth", y = "Financial conditions") + theme_paper(base_size = 8) +
  theme(legend.position = "bottom", legend.key.width = unit(18, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-6, 0, 0, 0), plot.margin = margin(2, 4, 2, 2), axis.title = element_text(size = rel(0.9)),
        strip.text.y = element_text(angle = 270, size = rel(0.9)))
sv(p, "example_joint", 6.0, app = TRUE, w = 6.45)

# ------------------------------------------------------------------------------------------------
# Methods appendix: closed form against the algorithms in a linear VAR
# ------------------------------------------------------------------------------------------------
if (file.exists(file.path(src, "example_linear.csv"))) {
l <- rd("example_linear"); nv <- max(l$var); HL8 <- max(l$h)
l$var_lab <- factor(sprintf("Var %d", l$var), sprintf("Var %d", seq_len(nv)))
l$scen_lab <- factor(ifelse(l$scenario == "multi", "Multi-horizon", "Late-horizon"), c("Multi-horizon", "Late-horizon"))
unc_df <- subset(l, method == "unconditional"); restr_fc <- subset(l, method == "restriction")
col_alg <- unname(col_bands["low"]); col_unc <- unname(col_bands["bc"])
make_block <- function(kind_val, title_txt, show_right_strip = TRUE, show_unc = FALSE) {
  sub <- l[l$kind == kind_val & l$method %in% c("closed", "alg"), ]
  cf_s <- sub[sub$method == "closed", ]; alg_s <- sub[sub$method == "alg", ]
  pad_s <- do.call(rbind, lapply(split(sub, sub$scen_lab), function(d) {
    vals <- c(d$q16, d$q84, 0)
    if (show_unc) vals <- c(vals, unc_df$q16, unc_df$q84)
    rg <- range(vals); pd <- 0.08 * diff(rg)
    data.frame(scen_lab = d$scen_lab[1], var_lab = sub$var_lab[1], h = c(1, HL8), y = c(rg[1] - pd, rg[2] + pd)) }))
  g <- ggplot() +
    geom_blank(data = pad_s, aes(x = h, y = y)) +
    geom_ribbon(data = cf_s, aes(x = h, ymin = q16, ymax = q84), fill = col_band_outer) +
    geom_ribbon(data = cf_s, aes(x = h, ymin = q25, ymax = q75), fill = col_band_inner) +
    geom_hline(yintercept = 0, linewidth = lw_ref, colour = col_ref)
  if (show_unc) for (q in c("q16", "q84", "q50"))
    g <- g + geom_line(data = unc_df, aes(x = h, y = .data[[q]]), colour = col_unc, linetype = "longdash", linewidth = 0.35)
  g <- g + geom_line(data = cf_s, aes(x = h, y = q50), colour = "black", linetype = "solid", linewidth = 0.45) +
    geom_line(data = alg_s, aes(x = h, y = q50), colour = col_alg, linetype = "dashed", linewidth = 0.45)
  for (q in c("q25", "q75", "q16", "q84"))
    g <- g + geom_line(data = alg_s, aes(x = h, y = .data[[q]]), colour = col_alg, linetype = "dotted", linewidth = 0.28)
  if (show_unc) g <- g + geom_point(data = restr_fc, aes(x = h, y = q50), shape = 1, size = 1.2, stroke = 0.45, colour = "black")
  g + facet_grid(scen_lab ~ var_lab, scales = "free_y") +
    scale_x_continuous(breaks = c(2, 4, 6), name = NULL) + scale_y_paper(name = NULL) +
    coord_cartesian(expand = FALSE, xlim = c(0.7, HL8 + 0.3)) + ggtitle(title_txt) + theme_paper(base_size = 7.5) +
    theme(plot.title = element_text(hjust = 0.5, size = 8, face = "plain", margin = margin(b = 3)), legend.position = "none",
          panel.spacing.x = unit(3, "pt"), panel.spacing.y = unit(4, "pt"), plot.margin = margin(2, if (show_right_strip) 2 else 5, 2, 2),
          strip.text.y = if (show_right_strip) element_text(angle = 270, size = rel(0.9)) else element_blank())
}
p_left  <- make_block("forecast", "Scenario forecast", show_right_strip = FALSE, show_unc = TRUE)
p_right <- make_block("girf",     "Dynamic effect",    show_right_strip = TRUE,  show_unc = FALSE)
leg_lab <- c("Closed form", "Algorithm", "Unconditional (68%)")
leg_df <- data.frame(x = rep(1:2, 3), y = rep(1:2, 3), m = factor(rep(leg_lab, each = 2), leg_lab))
p_leg <- ggplot(leg_df, aes(x, y, colour = m, linetype = m)) + geom_line(linewidth = 0.48) +
  scale_colour_manual(name = NULL, values = setNames(c("black", col_alg, col_unc), leg_lab)) +
  scale_linetype_manual(name = NULL, values = setNames(c("solid", "dashed", "longdash"), leg_lab)) +
  theme_paper(base_size = 7.5) + theme(legend.position = "bottom", legend.key.width = unit(16, "pt"), legend.margin = margin(0, 0, 0, 0))
gt <- ggplotGrob(p_leg); leg_grob <- gt$grobs[[which(sapply(gt$grobs, function(x) x$name) == "guide-box")]]
pdf(file.path(fig, "z_app", "example_linear.pdf"), width = 6.45, height = 2.75)
grid.newpage()
pushViewport(viewport(layout = grid.layout(3, 2, widths = unit(c(1, 1.08), "null"), heights = unit(c(1, 0.08, 0.12), "null"))))
print(p_left,  vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_right, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1:2)); grid.text("Horizon", gp = gpar(fontsize = 7.5)); popViewport()
pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1:2)); grid.draw(leg_grob); popViewport()
invisible(dev.off()); message("saved example_linear")
} else message("outputs/source/example_linear.csv not found (written by fig_linear_check.R): figure skipped")

# ------------------------------------------------------------------------------------------------
# Tables and quoted numbers
# ------------------------------------------------------------------------------------------------
tex <- function(lines, name) { writeLines(lines, file.path(tab, paste0(name, ".tex"))); message("saved ", name) }
big <- function(x) gsub(",", "{,}", formatC(x, format = "d", big.mark = ","))
vt <- read.csv("data/variables.csv", stringsAsFactors = FALSE)
tr <- c("level" = "level", "400 x log difference" = "$400\\,\\Delta\\log$", "100 x log difference" = "$100\\,\\Delta\\log$",
        "100 x log" = "$100\\log$", "annualized growth" = "annualized growth")
tex(c("\\begin{tabular}{lllllcc}", "\\toprule", "Code & Series & Transformation & Source & Block & (i) & (ii) \\\\", "\\midrule",
      sprintf("%s & %s & %s & %s & %s & %s & %s \\\\", vt$code, gsub("&", "\\\\&", vt$series), tr[vt$transformation], vt$source,
              sub("Fin. markets", "Fin.\\\\ markets", vt$block), ifelse(vt$scenarios == 1, "x", ""), ifelse(vt$shocks == 1, "x", "")),
      "\\bottomrule", "\\end{tabular}"), "table_data")
tc <- rd("table_computation"); infl <- ifelse(tc$largest_inflation < .001, "$<0.001$", sprintf("%.3f", tc$largest_inflation))
tex(c("\\begin{tabular}{lllc}", "\\toprule", "Application & Sampling & Paths per parameter draw & Largest inflation \\\\", "\\midrule",
      sprintf("Financial conditions & paired forward simulation & $%s$ pairs & %s \\\\", big(tc$paths_per_draw[1]), infl[1]),
      sprintf("Stress test scenarios & Algorithm \\ref{alg:sfcs} & $%s$ per scenario & %s \\\\", big(tc$paths_per_draw[2]), infl[2]),
      sprintf("Financial shocks & paired forward simulation & $256$ pairs at each of $%d$ origins & %s \\\\", tc$origins[3], infl[3]),
      "\\bottomrule", "\\end{tabular}"), "table_computation")
kl <- rd("table_kl")
# the divergence is split at its decimal point into two columns, which aligns the values there
tex(c("\\begin{tabular}{lcr@{.}lc}", "\\toprule", "Scenario & $q$ & \\multicolumn{2}{c}{KL divergence} & per restricted combination \\\\", "\\midrule",
      sprintf("%s, %s variables & %d & %s (%.1f) & %.2f \\\\", kl$scenario, ifelse(kl$nvar == 3, "three", "five"), kl$q, sub(".", " & ", sprintf("%.1f", kl$KL), fixed = TRUE), kl$KL_se, kl$KL_per_q),
      "\\bottomrule", "\\end{tabular}"), "table_kl")

nm <- rd("numbers"); lines <- sprintf("%-5s %-100s %s", nm$section, nm$quantity, formatC(nm$value, digits = 4, format = "g"))
if (file.exists(file.path(src, "example_linear_kl.csv"))) { k <- rd("example_linear_kl")
  lines <- c(lines, sprintf("%-5s %-100s %.2f (algorithm %.2f)", "A.6", sprintf("KL divergence, %s scenario, closed form", k$scenario), k$closed, k$alg)) }
writeLines(lines, file.path(out, "numbers.txt")); cat(lines, sep = "\n")
