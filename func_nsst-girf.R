# Expected-response posterior bands. Complete paths within each
# parameter/scenario group; predictive paths are never pooled into these bands.
# (i) Scenario and baseline paths
# of a parameter draw share one random stream by default (`settings$paired`,
# common random numbers; each marginal is unchanged, only the covariance of the
# contrast changes) and the MCSE of the per-draw contrast is estimated from the
# paired path differences (`contrast_mcse`). (ii) The reported band is
# `posterior_quantiles`: type-7 quantiles of the per-draw expected responses
# across draws (uncorrected). (iii) Diagnostics: the across-draw variance of the
# per-draw expected responses is E[V_param] + mean_b contrast_mcse_b^2, so
# `parameter_var` = var_b(girf_mean) - mean_b(contrast_mcse^2) estimates the
# parameter variance without bias; `corrected_quantiles` shrinks per-draw means
# linearly toward the pooled mean by sqrt(max(parameter_var,0)/var_b) before
# taking type-7 quantiles, under its own label; `inflation` is the
# Gaussian-equivalent standard-deviation inflation diagnostic
# 1.645*(sqrt(var_b) - sqrt(max(var_b - noise_var, 0))), computed from estimated
# variances. Inner noise adds variance, but
# that does not imply wider type-7 quantiles, so `inflation` is neither the actual
# quantile half-width change nor a general bound on it; its population version
# equals that change when the across-draw law and the inner noise are Gaussian.
# (iv) Per-path values are the Rao-Blackwellised values of SF_PGAS_GIRF (exact
# conditional means from h* on) and coordinates pinned by a single observable
# row carry their known value with zero inner variance (`exact`). Expectations
# only: confirmatory cells and the oracle never use these values.
girf_input_error <- function(message) {
  stop(structure(list(message = message, call = NULL),
                 class = c("nsst_girf_input_error", "error", "condition")))
}

# Noise-corrected band from per-draw means g (B x S x n) and their contrast
# MCSE (B x S x n). Shared by girf_summarize() and girf_bind_chunks() so that
# reassembled parameter blocks reproduce the monolithic bands bit-for-bit.
girf_bands <- function(g, contrast_mcse, probs) {
  B <- dim(g)[1L]; shape <- dim(g)[2:3]
  noise_var <- array(apply(contrast_mcse^2, c(2L, 3L), mean), shape)
  if (B >= 2L) {
    var_across <- array(apply(g, c(2L, 3L), var), shape)
    parameter_var <- var_across - noise_var
    shrinkage <- ifelse(var_across > 0, sqrt(pmax(parameter_var, 0) / var_across), 0)
    pooled <- array(apply(g, c(2L, 3L), mean), shape)
    shrunk <- g
    for (b in seq_len(B)) shrunk[b, , ] <- pooled + shrinkage * (g[b, , ] - pooled)
    corrected <- array(apply(shrunk, c(2L, 3L), quantile, probs = probs, type = 7),
                       c(length(probs), shape))
    inflation <- 1.645 * (sqrt(var_across) - sqrt(pmax(parameter_var, 0)))
  } else {                     # a single draw has no across-draw variance
    parameter_var <- shrinkage <- inflation <- array(NA_real_, shape)
    corrected <- array(NA_real_, c(length(probs), shape))
  }
  list(noise_var = noise_var, parameter_var = parameter_var, shrinkage = shrinkage,
       corrected_quantiles = corrected,
       corrected_band_label = "Diagnostic only: noise-corrected posterior quantiles of per-parameter expected responses (inner variance subtracted, linear shrinkage)",
       inflation = inflation, max_inflation = if (B >= 2L) max(inflation) else NA_real_)
}

girf_summarize <- function(scenario, baseline, parameter_ids,
                           probs = c(.05, .5, .95), paired = FALSE, exact = NULL) {
  dims <- dim(scenario)
  if (is.null(exact) && length(dims) == 4L) exact <- matrix(FALSE, dims[3L], dims[4L])
  if (!is.numeric(scenario) || !is.numeric(baseline) || length(dims) != 4L ||
      !identical(dims, dim(baseline)) || any(dims < 1L) || dims[2L] < 2L ||
      any(!is.finite(scenario)) || any(!is.finite(baseline)) ||
      !is.character(parameter_ids) || length(parameter_ids) != dims[1L] ||
      anyNA(parameter_ids) || any(!nzchar(parameter_ids)) || anyDuplicated(parameter_ids) ||
      !is.numeric(probs) || !length(probs) || any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1) ||
      !is.logical(exact) || !identical(dim(exact), dims[3:4]) || anyNA(exact)) {
    girf_input_error("finite B x J x S x n paths (J >= 2), unique parameter IDs and valid probabilities required")
  }
  mom <- girf_moments_init(dims[1L], dims[3L], dims[4L])
  for (b in seq_len(dims[1L]))
    mom <- girf_moments_add(mom, b, array(scenario[b, , , ], dims[2:4]),
                            array(baseline[b, , , ], dims[2:4]))
  girf_assemble(mom, dims[2L], parameter_ids, probs, paired, exact)
}

# Per-draw moments over the J paths of each (h, i) cell: means, variances and
# the variance of the paired differences. Accumulated one draw at a time so
# that callers need not hold all B x J x S x n paths at once.
girf_moments_init <- function(B, S, n) {
  shape <- c(B, S, n)
  list(ms = array(NA_real_, shape), mb = array(NA_real_, shape),
       vs = array(NA_real_, shape), vb = array(NA_real_, shape),
       vd = array(NA_real_, shape))
}

# scenario, baseline: J x S x n paths of draw b
girf_moments_add <- function(mom, b, scenario, baseline) {
  mom$ms[b, , ] <- apply(scenario, c(2L, 3L), mean)
  mom$mb[b, , ] <- apply(baseline, c(2L, 3L), mean)
  mom$vs[b, , ] <- apply(scenario, c(2L, 3L), var)
  mom$vb[b, , ] <- apply(baseline, c(2L, 3L), var)
  mom$vd[b, , ] <- apply(scenario - baseline, c(2L, 3L), var)
  mom
}

# Expected responses, MCSEs and bands from the per-draw moments of J paths each.
girf_assemble <- function(mom, J, parameter_ids, probs, paired, exact) {
  dims <- c(dim(mom$ms)[1L], J, dim(mom$ms)[2:3])
  ms <- mom$ms; mb <- mom$mb
  g <- ms - mb
  mcse <- sqrt((mom$vs + mom$vb) / J)
  # MCSE of the per-draw contrast from the path differences: exact under any
  # coupling of the two path sets (equals the summed-variance form in
  # expectation when they are independent).
  cmcse <- sqrt(mom$vd / J)
  bands <- array(apply(g, c(2L, 3L), quantile, probs = probs, type = 7),
                 c(length(probs), dims[3L], dims[4L]))
  if (any(!is.finite(c(g, mcse, cmcse, bands)))) girf_input_error("nonfinite GIRF summary")
  cb <- girf_bands(g, cmcse, probs)
  if (dims[1L] >= 2L && any(!is.finite(c(cb$parameter_var, cb$shrinkage, cb$corrected_quantiles))))
    girf_input_error("nonfinite corrected GIRF band")
  c(list(mean_scenario = ms, mean_baseline = mb, girf_mean = g,
         inner_mcse = mcse, contrast_mcse = cmcse, parameter_ids = parameter_ids,
         point_estimate = array(apply(g, c(2L, 3L), mean), dims[3:4]),
         posterior_quantiles = bands, probs = probs,
         band_label = "Reported band: posterior quantiles of per-parameter expected responses (uncorrected; inner-noise effect summarised by the Gaussian-equivalent SD inflation diagnostic `inflation`)",
         exact = exact,
         sampling = if (paired) "paired (common random numbers) scenario and baseline complete paths"
                    else "independent scenario and baseline complete paths",
         paired = paired),
    cb)
}

# Each SF_PGAS invocation draws the full scenario law afresh for each path and
# keeps that realization fixed through all conditional sweeps. L'Ecuyer streams
# separate parameter draws; two streams are reserved per draw. With
# `settings$paired` (default TRUE) the baseline run
# reuses the scenario stream (common random numbers: identical scenario-law
# draws and free-shock proposals until adaptive resampling diverges); with
# FALSE it uses the second reserved stream (independent sampling). Restore the
# caller's RNG exactly.
# Paths come from SF_PGAS_GIRF and the Rao-Blackwellised
# values R enter all expectations; pinned coordinates are set to their known
# value on each side (`exact` where both sides are pinned).
girf_pinned <- function(pre) {
  # One observable row with a single nonzero loading a on y_{h,i} fixes
  # y_{h,i} = z_k / a on every path; its mean r_k / a is known when the
  # scenario law is the Gaussian one (a sampler-based nu is never treated so).
  out <- matrix(NA_real_, pre$S, pre$n)
  if (!is.null(pre$nu$sampler)) return(out)
  for (k in seq_len(nrow(pre$Lt))) {
    nz <- which(pre$Lt[k, ] != 0)
    if (length(nz) == 1L)
      out[(nz - 1L) %/% pre$n + 1L, (nz - 1L) %% pre$n + 1L] <- pre$nu$r[pre$obs_canon[k]] / pre$Lt[k, nz]
  }
  out
}

girf_expectation <- function(parameter_ids, parameters, initial_state,
                              scenario, baseline, settings, seed, parameter_offset = 0L) {
  count <- function(x, minimum) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x >= minimum && x == floor(x) && x <= .Machine$integer.max
  if (!is.list(parameters) || !length(parameters) ||
      !is.character(parameter_ids) || length(parameter_ids) != length(parameters) ||
      anyNA(parameter_ids) || anyDuplicated(parameter_ids) || any(!nzchar(parameter_ids)) ||
      !is.list(settings) || !count(settings$J, 2) || !count(settings$N, 2) ||
      !count(settings$M, 0) || !count(seed, 0) || !count(parameter_offset, 0) ||
      !(is.null(settings$paired) || (is.logical(settings$paired) && length(settings$paired) == 1L && !is.na(settings$paired))))
    girf_input_error("invalid GIRF parameters, settings or seed")
  paired <- if (is.null(settings$paired)) TRUE else settings$paired
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  stream <- get(".Random.seed", .GlobalEnv)
  if (parameter_offset > 0L) for (k in seq_len(2L*parameter_offset))
    stream <- parallel::nextRNGStream(stream)
  B <- length(parameters); seeds <- vector("list", B)
  mom <- exact <- hstar <- NULL
  for (b in seq_len(B)) {
    ps <- PRECOMPUTE(parameters[[b]], scenario)
    pb <- PRECOMPUTE(parameters[[b]], baseline)
    if (ps$S != pb$S || ps$n != pb$n) girf_input_error("scenario/baseline dimensions differ")
    if (is.null(mom)) mom <- girf_moments_init(B, ps$S, ps$n)
    if (!identical(dim(mom$ms)[2:3], as.integer(c(ps$S, ps$n)))) girf_input_error("parameter path dimensions differ")
    second <- parallel::nextRNGStream(stream)
    seeds[[b]] <- list(scenario = stream, baseline = if (paired) stream else second)
    assign(".Random.seed", seeds[[b]]$scenario, .GlobalEnv)
    gs <- SF_PGAS_GIRF(parameters[[b]], ps, initial_state, N = settings$N,
                       M = settings$M, J = settings$J)
    assign(".Random.seed", seeds[[b]]$baseline, .GlobalEnv)
    gb <- SF_PGAS_GIRF(parameters[[b]], pb, initial_state, N = settings$N,
                       M = settings$M, J = settings$J)
    ks <- girf_pinned(ps); kb <- girf_pinned(pb)
    ex <- !is.na(ks) & !is.na(kb)
    if (is.null(exact)) { exact <- ex; hstar <- gs$hstar }
    if (gs$hstar != gb$hstar || gs$hstar != hstar || !identical(ex, exact))
      girf_input_error("restriction pattern differs across scenario/baseline or parameter draws")
    ys <- gs$R; yb <- gb$R
    for (h in seq_len(ps$S)) for (i in seq_len(ps$n)) {
      if (!is.na(ks[h, i])) ys[, h, i] <- ks[h, i]
      if (!is.na(kb[h, i])) yb[, h, i] <- kb[h, i]
    }
    if (!is.numeric(ys) || !is.numeric(yb) || any(!is.finite(ys)) || any(!is.finite(yb)))
      girf_input_error("finite B x J x S x n paths (J >= 2), unique parameter IDs and valid probabilities required")
    mom <- girf_moments_add(mom, b, ys, yb)
    stream <- parallel::nextRNGStream(second)
  }
  probs <- if (is.null(settings$probs)) c(.05,.5,.95) else settings$probs
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs)) || any(probs < 0 | probs > 1))
    girf_input_error("finite B x J x S x n paths (J >= 2), unique parameter IDs and valid probabilities required")
  out <- girf_assemble(mom, settings$J, parameter_ids, probs, paired, exact)
  out$hstar <- hstar
  out$estimator <- "Rao-Blackwellised from h* with sweeps truncated after h*; pinned coordinates exact"
  out$settings <- settings; out$seeds <- seeds; out$seed <- seed
  out$parameter_offset <- as.integer(parameter_offset)
  out$initial_state <- initial_state; out$scenario <- scenario; out$baseline <- baseline
  out
}

# Reassemble independently scheduled parameter blocks before posterior
# quantiles. Offsets choose the same streams as a monolithic call.
girf_bind_chunks <- function(chunks) {
  if (!is.list(chunks) || !length(chunks)) girf_input_error("GIRF chunks required")
  offsets <- vapply(chunks,function(x)x$parameter_offset,integer(1))
  chunks <- chunks[order(offsets)]; first <- chunks[[1L]]
  cursor <- 0L; ids <- character()
  fields <- c("mean_scenario","mean_baseline","girf_mean","inner_mcse","contrast_mcse")
  for (x in chunks) {
    if (!identical(x$parameter_offset,cursor) ||
        !all(vapply(c("scenario","baseline","initial_state","settings","seed","probs","paired",
                      "exact","hstar","estimator"),
                    function(key)identical(x[[key]],first[[key]]),logical(1))))
      girf_input_error("incompatible, missing or overlapping parameter chunks")
    B <- length(x$parameter_ids); shape <- c(B,dim(first$girf_mean)[2:3])
    if (B==0L || !all(vapply(fields,function(key)
        identical(dim(x[[key]]),shape) && all(is.finite(x[[key]])),logical(1))))
      girf_input_error("invalid parameter chunk arrays")
    cursor <- cursor+B;ids <- c(ids,x$parameter_ids)
  }
  if (anyDuplicated(ids)) girf_input_error("duplicate parameter IDs across chunks")
  out <- first;out$parameter_ids <- ids;out$parameter_offset <- 0L
  shape <- c(length(ids),dim(first$girf_mean)[2:3])
  for (key in fields) out[[key]] <- array(do.call(rbind,lapply(chunks,function(x)
    matrix(x[[key]],nrow=length(x$parameter_ids)))),shape)
  out$seeds <- do.call(c,lapply(chunks,function(x)x$seeds))
  out$point_estimate <- array(apply(out$girf_mean,c(2L,3L),mean),shape[2:3])
  out$posterior_quantiles <- array(apply(out$girf_mean,c(2L,3L),quantile,
    probs=out$probs,type=7),c(length(out$probs),shape[2:3]))
  cb <- girf_bands(out$girf_mean, out$contrast_mcse, out$probs)
  out[names(cb)] <- cb
  out
}
