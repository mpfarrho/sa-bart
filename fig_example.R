# Appendix figure: joint distribution of growth and financial conditions by
# horizon in a bivariate threshold example, H periods ahead from zero initial
# conditions, with a restriction on financial conditions in period H only.
#   g_t = 0.3 g_{t-1} - 0.5 max(f_{t-1}, 0) + e_g
#   f_t = 0.6 f_{t-1} - 0.3 min(g_{t-1}, 0) + e_f,   corr(e_g, e_f) = -0.5
# Rows: (a) hard restriction f_H = r; (b) soft restriction f_H ~ N(r, omega);
# (c) soft restriction, scenario forecast against the Bayesian update.
#
# All forecasts are computed from the same N unconditional paths up to H - 1
# by importance sampling, which is exact up to simulation error and does not
# use the scenario sampler. Each path is paired with a target z (z = r if
# hard, a draw from N(r, omega) if soft), and m is the one-step prediction of
# f_H along the path:
#   scenario forecast   weight N(z | m, 1) / p(z), p(z) the density the model assigns to the target
#   Bayesian update     weight N(z | m, 1)
#   myopic forecast     no weight (equals the unconditional forecast before period H)
#
# The figure shows the unconditional forecast as filled grey regions (50% and
# 68% highest-density regions), every other forecast as the contour of its 68%
# region with a dot at its mean, and the marginal densities along the panel
# edges: growth along the bottom, financial conditions along the left.
#
# Writes the data of the figure (example_joint.csv: the contour lines, the
# marginal density curves and the means, one row per point); the figure is
# drawn from that file by the output script.
# Run from the folder of this script:
#   Rscript fig_example.R [output directory, default outputs/source]
a <- commandArgs(trailingOnly = TRUE)
out <- if (length(a) > 0) a[1] else "outputs/source"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

H <- 3L; r <- 2; om <- 0.5; rho <- -0.5; s2 <- 1 - rho^2; N <- 2e6
Fg <- function(g, f) 0.3 * g - 0.5 * pmax(f, 0)
Ff <- function(g, f) 0.6 * f - 0.3 * pmin(g, 0)
set.seed(1)
G <- Fm <- matrix(0, N, H); g <- f <- numeric(N)
for (h in seq_len(H)) {
  eg <- rnorm(N); ef <- rho * eg + sqrt(s2) * rnorm(N)
  mg <- Fg(g, f); mf <- Ff(g, f)
  if (h == H) { mgH <- mg; mfH <- mf }
  g <- mg + eg; f <- mf + ef; G[, h] <- g; Fm[, h] <- f
}
eq <- rep(1 / N, N); nrm <- function(w) w / sum(w)
eH <- rnorm(N)                                               # unrestricted part of growth in period H
gH_given <- function(z) mgH + rho * (z - mfH) + sqrt(s2) * eH
# hard restriction
w_hard <- nrm(dnorm(r - mfH)); gH_hard <- gH_given(r)
# soft restriction: one target per path
zt <- rnorm(N, r, sqrt(om)); lik <- dnorm(zt - mfH)
zg <- seq(r - 6 * sqrt(om), r + 6 * sqrt(om), length.out = 97)
lpz <- vapply(zg, function(z) log(mean(dnorm(z - mfH))), 0)  # log density of the target under the model
w_soft <- nrm(lik / exp(approx(zg, lpz, zt, rule = 2)$y)); w_bayes <- nrm(lik); gH_soft <- gH_given(zt)
ess <- function(w) 1 / sum(w^2)
cat(sprintf("effective sample sizes of %d: hard %.0f, soft %.0f, Bayes %.0f\n", N, ess(w_hard), ess(w_soft), ess(w_bayes)))
mv <- function(w, x) c(sum(w * x), sum(w * x^2) - sum(w * x)^2)
cat(sprintf("f_H, soft restriction: scenario forecast mean %.3f variance %.3f (stated %g, %g); Bayesian update mean %.3f variance %.3f\n",
            mv(w_soft, zt)[1], mv(w_soft, zt)[2], r, om, mv(w_bayes, zt)[1], mv(w_bayes, zt)[2]))

# weighted two-dimensional density on a grid: binning plus a small Gaussian smoother
br <- seq(-7, 7, by = 0.1); mid <- br[-1] - 0.05; nb <- length(mid)
ker <- dnorm(-6:6, sd = 2.2); ker <- ker / sum(ker)
sm <- function(M) { M <- apply(M, 2, function(v) stats::filter(v, ker, circular = FALSE)); M[is.na(M)] <- 0
                    M <- t(apply(M, 1, function(v) stats::filter(v, ker, circular = FALSE))); M[is.na(M)] <- 0; M }
dens2 <- function(x, y, w) {
  i <- findInterval(x, br); j <- findInterval(y, br); ok <- i >= 1 & i <= nb & j >= 1 & j <= nb
  M <- matrix(0, nb, nb); s <- rowsum(w[ok], (j[ok] - 1) * nb + i[ok]); M[as.integer(rownames(s))] <- s
  sm(M)
}
xl <- c(-5.7, 3.1); yl <- c(-4.7, 4.7); ms <- 1.8      # panel limits; height of a marginal density per unit of density
m1 <- function(x, w, axis) { d <- density(x, weights = w, from = -6, to = 6, n = 481, bw = 0.15); keep <- d$y > 0.012
  if (axis == "g") data.frame(g = d$x, f = yl[1] + ms * d$y)[keep, ] else data.frame(g = xl[1] + ms * d$y, f = d$x)[keep, ] }
cont <- mu <- marg <- list()
# joint = FALSE where the restricted variable is at its target and there is no joint density to contour
add <- function(k, h, x, y, w, fc, joint = TRUE) {
  for (ax in c("g", if (joint) "f")) marg[[length(marg) + 1]] <<- cbind(m1(if (ax == "g") x else y, w, ax),
    grp = paste(k, fc, h, ax), fc = fc, ax = ax, h = h, row = k)
  if (joint) { M <- dens2(x, y, w); o <- sort(M, decreasing = TRUE); pl <- if (fc == "unconditional") c(0.5, 0.68) else 0.68
    for (q in pl) { cl <- grDevices::contourLines(mid, mid, M, levels = o[which(cumsum(o) >= q * sum(o))[1]])
      cont[[length(cont) + 1]] <<- do.call(rbind, lapply(seq_along(cl), function(i)
        data.frame(g = cl[[i]]$x, f = cl[[i]]$y, grp = paste(k, fc, h, q, i), fc = fc, outer = q == max(pl), h = h, row = k))) } }
  mu[[length(mu) + 1]] <<- data.frame(g = sum(w * x), f = sum(w * y), fc = fc, h = h, row = k)
}
for (h in seq_len(H)) { last <- h == H
  gu <- G[, h]; fu <- Fm[, h]
  for (k in c("a", "b", "c")) add(k, h, gu, fu, eq, "unconditional")
  add("a", h, if (last) gH_hard else gu, if (last) rep(r, N) else fu, eq,     "myopic",   joint = !last)
  add("a", h, if (last) gH_hard else gu, if (last) rep(r, N) else fu, w_hard, "scenario", joint = !last)
  add("b", h, if (last) gH_soft else gu, if (last) zt else fu, eq,      "myopic")
  add("b", h, if (last) gH_soft else gu, if (last) zt else fu, w_soft,  "scenario")
  add("c", h, if (last) gH_soft else gu, if (last) zt else fu, w_bayes, "bayes")
  add("c", h, if (last) gH_soft else gu, if (last) zt else fu, w_soft,  "scenario")
}
cont <- do.call(rbind, cont); mu <- do.call(rbind, mu); marg <- do.call(rbind, marg)
mu <- mu[!(mu$fc == "myopic" & mu$h < H), ]             # before period H the myopic mean is the unconditional one
print(data.frame(row = mu$row, h = mu$h, fc = mu$fc, g = round(mu$g, 2), f = round(mu$f, 2))[order(mu$row, mu$h), ], row.names = FALSE)

cols <- c("layer", "row", "h", "fc", "grp", "ax", "outer", "g", "f")
lay <- function(d, name) { d$layer <- name; for (v in setdiff(cols, names(d))) d[[v]] <- NA; d[cols] }
x <- rbind(lay(cont, "contour"), lay(marg, "marginal"), lay(mu, "mean")); x$g <- signif(x$g, 7); x$f <- signif(x$f, 7)
write.csv(x, file.path(out, "example_joint.csv"), row.names = FALSE)
message("Saved ", file.path(out, "example_joint.csv"))
