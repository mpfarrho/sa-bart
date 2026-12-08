# ----------------------------------------------------------------------
# theme_paper.R -- shared figure design for paper charts
#
# Self-contained (depends only on ggplot2/scales); copy between projects.
# Conventions, applied at the call site (draw order cannot live in a theme):
#   - fan charts: opaque bands, outer (90%) below inner (68%), median on top
#   - reference lines (zero, thresholds) drawn ON TOP of the bands, below the
#     median: opaque fills hide anything drawn earlier
#   - episode (recession) shading is drawn FIRST, right after ggplot(),
#     opaque and very light: the opaque bands occlude it, so it shows only
#     in the whitespace (see shade_episodes()/bar_episodes() below)
#   - coord_cartesian(expand = FALSE) everywhere
# ----------------------------------------------------------------------

# fan-chart greyscale
col_median <- "black" # posterior median
col_band_inner <- "grey60" # 68% band (p16-p84)
col_band_outer <- "grey82" # 90% band (p5-p95)
col_ref <- "black" # zero lines / thresholds (solid resp. dotted)
col_ref_v <- "grey40" # vertical event markers (e.g. forecast origin)
col_frame <- "grey30" # panel border and ticks
col_latent <- "#2166ac" # latent-scale paths (and secondary-axis labels)

# band colours (2026-10-09): one fixed scheme for every figure that distinguishes the frequency bands. Tints for fan bands.
# 2026-10-30: royalblue3 / firebrick / seagreen replace Okabe-Ito blue #0072B2 / vermillion #D55E00 / green #009E73
# (vermillion disliked; navy too close to the black of reference lines and medians; royalblue #4169E1 too light next to the other two)
# 2026-11-11: orange #E69F00 replaces seagreen #2E8B57, so that the three colours stay apart under colour-vision deficiency. Smallest
# CIELAB distance between any two of the colours, black, grey60, grey85 and white under simulated deutan, protan and tritan vision
# (colorspace): 33 against 21 with seagreen; between the 68% tints 21 against 8. The 90% tints stay close together for any hue.
col_bands <- c(low = "#3A5FCD", bc = "#B22222", high = "#E69F00")
lab_bands <- c(low = "low frequency", bc = "business cycle", high = "high frequency")
tint <- function(col, w) rgb(t((1 - w) * col2rgb(col) + w * 255), maxColorValue = 255) # mix with white, w in [0, 1]
col_bands_inner <- sapply(col_bands, tint, 0.55) # 68% band
col_bands_outer <- sapply(col_bands, tint, 0.80) # 90% band
col_idio <- "grey85" # idiosyncratic share next to the band colours

lw_median <- 0.6
lw_line <- 0.4 # secondary lines (history, raw data)
lw_ref <- 0.3

# bands within a fan chart cannot overlap, hence opaque; ribbons of different
# scenarios in one panel can, hence the transparent exception
alpha_scen_ribbon <- 0.25

theme_paper <- function(base_size = 11) {
    theme_minimal(base_size = base_size) +
        theme(
            panel.grid = element_blank(),
            panel.border = element_rect(colour = col_frame, fill = NA, linewidth = 0.25),
            panel.spacing = unit(8, "pt"),
            axis.ticks = element_line(colour = col_frame, linewidth = 0.25),
            axis.ticks.length = unit(-2.5, "pt"), # inside the panel
            axis.text.x = element_text(margin = margin(t = 4)),
            axis.text.y = element_text(margin = margin(r = 4)),
            # secondary (right) axes: the y.right text inherits the r = 4
            # margin and hjust = 1 of axis.text.y, padding the wrong side and
            # right-aligning the labels -- mirror both
            axis.text.y.right = element_text(margin = margin(l = 4), hjust = 0),
            strip.text = element_text(colour = "black")
        )
}

# recession (episode) shading, two coordinated pieces, BOTH drawn first
# (immediately after ggplot()) so all actual content sits on top of them:
#   shade_episodes(): opaque very light full-height rects; the opaque bands
#     occlude them -- the shade only shows in the whitespace
#   bar_episodes(): thin opaque bar along the top panel edge
# The bar height is in absolute pt, so it is identical across plots and
# panels irrespective of plot/panel height; placed via annotation_custom,
# which repeats across facet panels.
# The data must always dominate the shading wrt. the axis range: the shade
# rects train the x-scale, so an episode span reaching beyond the plotted
# data widens the axis with empty space. When the data is subsetted, clamp
# the span to the data range at the call site BEFORE shading, e.g.
#   episode <- pmin(pmax(episode, min(dates)), max(dates))
# (the helpers cannot do this -- they do not know the data range).
shade_episodes <- function(from, to, fill = "grey95") {
    annotate("rect", xmin = from, xmax = to, ymin = -Inf, ymax = Inf, fill = fill)
}

bar_episodes <- function(from, to, fill = "grey60", height_pt = 3) {
    Map(function(f, t) {
        annotation_custom(
            grid::rectGrob(
                y = grid::unit(1, "npc"), height = grid::unit(height_pt, "pt"),
                vjust = 1, gp = grid::gpar(fill = fill, col = NA)
            ),
            xmin = f, xmax = t, ymin = -Inf, ymax = Inf
        )
    }, from, to)
}

# few, round y breaks so small panels do not get crowded labels
scale_y_paper <- function(...) {
    scale_y_continuous(breaks = scales::breaks_extended(n = 4), ...)
}

# date x-axis that drops labels which would overlap (narrow panels, e.g. a
# covid subsample squeezed into a fraction of the page width); keeps the
# first and last label and thins the ones in between
scale_x_paper <- function(...) {
    scale_x_date(guide = guide_axis(check.overlap = TRUE), ...)
}

# ----------------------------------------------------------------------
# time series with a compressed covid window
#
# The covid quarters (or months) sit on their own, compressed y scale in a
# window that is stretched on the time axis and joined to the sample around
# it, so the rest of the sample keeps a readable scale. One panel per series;
# the x axis is numeric (decimal years) through ct$x(). Call-site recipe:
#   ct <- covid_time(from, to)             # first and last covid observation
#   k  <- covid_factor(window values, row limits)   # per facet
#   divide the covid values by k; give each series a group per window
#   (aes(group = interaction(series_id, ct$window(date)))) so lines do not
#   join across the scale change
#   ggplot(...) + shade_episodes(...) (episodes before the window, through
#     ct$x) + covid_shade(ct, episodes) + bar_episodes(...) + data layers +
#     covid_borders(ct) + covid_axis(ct, ticks, factors) +
#     scale_x_covid(ct, ...) + coord_cartesian(expand = FALSE, clip = "off")
# clip = "off" lets the factor sit above the panel; keep every layer inside
# the plotted range (episodes clamped) since nothing is clipped.
# ----------------------------------------------------------------------

# decimal years of a Date
year_dec <- function(d) {
    y <- as.numeric(format(d, "%Y"))
    y + (as.numeric(d) - as.numeric(as.Date(paste0(y, "-01-01")))) / 365.25
}

# time map: the window [from, to] (first and last covid observation) is
# stretched by `stretch`, later dates by `stretch_post` (e.g. to widen a short
# sample end with a forecast). The step of one `period` (in years: 0.25 for
# quarterly, 1/12 for monthly data) into and out of the window is removed, so
# the observations next to the window sit on its edges.
# window() labels each date "pre", "covid" or "post"
covid_time <- function(from = as.Date("2020-01-01"), to = as.Date("2020-10-01"), stretch = 4, stretch_post = 1,
                       period = 0.25) {
    a <- year_dec(from); b <- year_dec(to); b_x <- a + (b - a) * stretch
    by <- paste(round(period * 12), "months")
    gap_in <- a - year_dec(seq(from, by = paste0("-", by), length.out = 2)[2])   # last observation before the window
    gap_out <- year_dec(seq(to, by = by, length.out = 2)[2]) - b                 # first observation after it
    x <- function(d) {
        t <- if (inherits(d, "Date")) year_dec(d) else d
        ifelse(t < a, pmin(t + gap_in, a), ifelse(t <= b, a + (t - a) * stretch, b_x + pmax(t - b - gap_out, 0) * stretch_post))
    }
    window <- function(d) factor(ifelse(d < from, "pre", ifelse(d <= to, "covid", "post")),
                                 c("pre", "covid", "post"))
    list(from = from, to = to, stretch = stretch, stretch_post = stretch_post, x = x, window = window,
         left = x(from), right = x(to), mid = x(from) + (x(to) - x(from)) / 2)
}

# smallest round factor that brings the window values into the limits lim
covid_factor <- function(x, lim, factors = c(2, 5, 10, 20, 50, 100)) {
    ok <- vapply(factors, function(k) max(x) / k <= 0.95 * lim[2] && min(x) / k >= 0.95 * lim[1], logical(1))
    factors[which(ok)[1]]
}

# background of the window, with the episodes inside it lighter on top
covid_shade <- function(ct, ep_from = NULL, ep_to = NULL, fill = "grey92", fill_episode = "grey97") {
    out <- list(annotate("rect", xmin = ct$left, xmax = ct$right, ymin = -Inf, ymax = Inf, fill = fill))
    if (length(ep_from)) {
        f <- pmax(ct$x(ep_from), ct$left); t <- pmin(ct$x(ep_to), ct$right); keep <- f < t
        if (any(keep)) out <- c(out, list(annotate("rect", xmin = f[keep], xmax = t[keep], ymin = -Inf, ymax = Inf,
                                                   fill = fill_episode)))
    }
    out
}

# window edges drawn like the panel border (after the data)
covid_borders <- function(ct) {
    geom_vline(xintercept = c(ct$left, ct$right), colour = col_frame, linewidth = 0.25)
}

# axis of the window: ticks pointing in from its left edge, labelled in the
# original units to their left (axis-text size, semi-transparent background
# over the data before the window), and the factor centred above the panel.
# ticks: data frame with the facet columns, `value` (original units) and `k`;
# factors: facet columns, `k` and `top` (upper limit of the panel).
# tick_len is in units of the window width.
covid_axis <- function(ct, ticks, factors, base_size = 11, tick_len = 0.13) {
    w <- ct$right - ct$left
    list(
        geom_segment(data = transform(ticks, x0 = ct$left, x1 = ct$left + tick_len * w, y = value / k),
                     aes(x = x0, xend = x1, y = y, yend = y), linewidth = 0.25, colour = col_frame,
                     inherit.aes = FALSE),
        geom_label(data = transform(ticks, x = ct$left, y = value / k, lab = value),
                   aes(x = x, y = y, label = lab), hjust = 1, size = 0.8 * base_size / .pt, colour = "grey30",
                   fill = scales::alpha("white", 0.7), linewidth = 0,
                   label.padding = unit(c(0.5, 2, 0.5, 0.5), "pt"), inherit.aes = FALSE),
        geom_text(data = transform(factors, x = ct$mid, lab = paste0("×", k)),
                  aes(x = x, y = top, label = lab), vjust = -0.35, size = 0.65 * base_size / .pt,
                  colour = "grey60", inherit.aes = FALSE)
    )
}

# x axis: date breaks before the window, the middle of the window labelled
# with its year, and optional marks after it (e.g. the forecast origin,
# labelled with the year of the next quarter)
scale_x_covid <- function(ct, breaks, marks = NULL, ...) {
    br <- c(ct$x(breaks[breaks < ct$from]), ct$mid, if (length(marks)) ct$x(marks))
    lab <- c(format(breaks[breaks < ct$from], "%Y"), format(ct$from, "%Y"),
             if (length(marks)) format(marks + 60, "%Y"))
    scale_x_continuous(breaks = br, labels = lab, ...)
}
