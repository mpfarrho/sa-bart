# ------------------------------------------------------------------------------
# func_nsst-fx.R — the evaluator seam
#
# This is the ONLY file in the NSST codebase that knows how a predictor
# evaluates. Everything in func_nsst-core.R receives an `F_batch` closure
# (plus H, Hinv) and is otherwise predictor-free linear algebra.
#
# Contract:
#   F_batch : function(X)
#     X : N x (n*p) matrix of lag windows, row-wise; the lag window is
#         x_t = (y_{t-1}', ..., y_{t-p}')', i.e. columns ordered variable-fastest
#         within lag, most recent lag first (matches embed()-based design
#         matrices of the estimation routines).
#     returns : N x n matrix of conditional means F(x_i), row i for row i of X.
#   Requirements: deterministic within one retained draw (same X -> same
#   output, coherent across all calls inside one output draw); batched
#   (matrix in, matrix out — the cost model assumes all N particles are
#   evaluated in one call); no side effects.
#
# Constructors:
#   make_F_linear(A, cons)          — linear VAR mean; oracle tests + benchmark
#   make_F_bart(state_list, sampler_list) — BART (bart-store pattern)
#   (make_F_tanh, make_F_threshold — the simulation DGPs — and the
#   make_F_gp stub are in func_nsst-aux.R)
#
# Convention for coefficient matrices here: A is (n*p) x n, so that the batch
# evaluation is X %*% A (the transpose of the "F(x) = A x" convention).
# This matches the estimation routines, where fitted values are
# X %*% A_draw with X the embed()-lag design matrix.
# ------------------------------------------------------------------------------

# internal: validate an input batch against the constructor's dimension
.check_X <- function(X, np) {
  if (!is.matrix(X) || !is.numeric(X))
    stop("F_batch: X must be a numeric matrix (N x n*p) of lag windows")
  if (ncol(X) != np)
    stop(sprintf("F_batch: ncol(X) = %d, expected n*p = %d", ncol(X), np))
  invisible(TRUE)
}

# ------------------------------------------------------------------------------
# linear evaluator: F(x) = A'x + cons  (batched: X %*% A + cons)
make_F_linear <- function(A, cons = NULL) {
  A <- as.matrix(A)
  np <- nrow(A)
  n  <- ncol(A)
  if (is.null(cons)) cons <- rep(0, n)
  cons <- as.numeric(cons)
  stopifnot(length(cons) == n)
  force(A); force(cons)
  function(X) {
    .check_X(X, np)
    out <- X %*% A
    if (any(cons != 0)) out <- sweep(out, 2, cons, "+")
    out
  }
}

# ------------------------------------------------------------------------------
# make_F_bart — BART evaluator.
# One retained draw of F is a set of per-equation tree states captured during
# estimation via storeState() + serialize/unserialize deep copy (bart-store
# pattern, est_mfvar_est.R). Evaluation restores the state via setState() and
# calls $predict() per equation (est_mfvar_girf.R pattern), stripped of the
# MF-VAR/regime specifics.
#
#   state_list   : length-n list for ONE retained draw; element nn is
#                  list(state = <dbarts state, deep copy via
#                       unserialize(serialize(., NULL))>,
#                       schema, original_y, offset, construction) — as produced
#                  by est_bart_var()$state_store
#   sampler_list : length-n list of dbarts sampler objects constructed on the
#                  SAME training data/settings as at estimation (the live
#                  estimation samplers, or rebuild_bart_samplers() from
#                  func_nsst-est.R for a fresh session)
#
# setOffset(offset, updateScale=FALSE) + setState(state) are called before a
# retained state is used. The sampler remains on the original response/prior
# scale, while prediction omits offset.test and therefore returns F(X), not the
# likelihood mean F(X)+offset. Sampler objects may be shared across evaluators for
# different retained draws, and restoring on entry makes each call
# deterministic in (state_list, X) alone — A7 coherence and state isolation
# regardless of interleaving.
make_F_bart <- function(state_list, sampler_list) {
  schema_error <- function(message =
      "unsupported or malformed retained BART state schema") {
    stop(structure(
      list(message = message, call = NULL),
      class = c("nsst_state_schema_error", "error", "condition")
    ))
  }
  valid_count <- function(x, positive = TRUE) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x == floor(x) && x <= .Machine$integer.max &&
      if (positive) x > 0 else x >= 0
  }
  # dbarts >= 1.0-0 states are opaque and versioned: a bartcoreState holding
  # one chain. Whether the trees fit the sampler is decided by setState().
  valid_opaque_state <- function(x, nobs, np, num_trees) {
    tryCatch(methods::is(x, "bartcoreState") && is.list(x) && length(x) == 1L,
             error = function(e) FALSE)
  }
  sampler_matches <- function(sampler, retained) {
    tryCatch({
      sampler_y <- sampler$data@y
      sampler_X <- as.matrix(sampler$data@x)           # dbartsMixedMatrix -> dense
      sampler_trees <- sampler$control@n.trees
      is.numeric(sampler_y) && all(is.finite(sampler_y)) &&
        identical(as.numeric(sampler_y), retained$original_y) &&
        is.matrix(sampler_X) && is.numeric(sampler_X) &&
        all(is.finite(sampler_X)) &&
        identical(dim(sampler_X), dim(retained$construction$X)) &&
        identical(as.numeric(sampler_X),
                  as.numeric(retained$construction$X)) &&
        valid_count(sampler_trees) &&
        identical(as.numeric(sampler_trees),
                  as.numeric(retained$construction$num_trees))
    }, error = function(e) FALSE)
  }
  n <- length(sampler_list)
  valid <- is.list(state_list) && is.list(sampler_list) &&
    length(state_list) == n && n > 0L && all(vapply(
    state_list,
    function(s) {
      is.list(s) && identical(s$schema, "nsst-bart-v3") &&
        is.numeric(s$original_y) &&
        length(s$original_y) > 0L && all(is.finite(s$original_y)) &&
        is.numeric(s$offset) && length(s$offset) == length(s$original_y) &&
        all(is.finite(s$offset)) && is.list(s$construction) &&
        identical(s$construction$dbarts_version,
                  as.character(utils::packageVersion("dbarts"))) &&
        is.matrix(s$construction$X) && is.numeric(s$construction$X) &&
        ncol(s$construction$X) > 0L && all(is.finite(s$construction$X)) &&
        nrow(s$construction$X) == length(s$original_y) &&
        valid_count(s$construction$num_trees) &&
        valid_opaque_state(s$state, length(s$original_y),
                           ncol(s$construction$X),
                           s$construction$num_trees)
    }, logical(1)))
  if (!valid) {
    schema_error()
  }
  np <- ncol(state_list[[1L]]$construction$X)
  if (any(vapply(state_list, function(z) ncol(z$construction$X) != np,
                 logical(1))) ||
      !all(vapply(seq_len(n), function(nn) {
        sampler_matches(sampler_list[[nn]], state_list[[nn]])
      }, logical(1)))) {
    schema_error("sampler construction does not match retained BART state")
  }
  # restore-skipping registry: an environment attached to the sampler list
  # (environments are shared by reference across copies of the list) records
  # which evaluator's state is currently installed in each sampler. A restore
  # runs only when another evaluator touched the sampler in between — same
  # isolation semantics as restore-always, ~(M+1)S times cheaper
  # inside SF-PGAS. Without the attribute the safe restore-always path runs.
  reg <- attr(sampler_list, "nsst_registry")
  token <- format(new.env())                           # unique per evaluator
  force(state_list); force(sampler_list)
  function(X) {
    .check_X(X, np)
    out <- matrix(NA_real_, nrow(X), n)
    for (nn in seq_len(n)) {
      if (is.null(reg) || !identical(reg[[as.character(nn)]], token)) {
        z <- state_list[[nn]]
        if (!sampler_matches(sampler_list[[nn]], z)) {
          schema_error("sampler construction does not match retained BART state")
        }
        sampler_list[[nn]]$setOffset(z$offset, updateScale = FALSE)
        # setState() returns FALSE when a tree does not fit the sampler and
        # errors on a state written by another dbarts state-format version
        installed <- tryCatch(
          sampler_list[[nn]]$setState(z$state),
          error = function(e) schema_error(paste(
            "unsupported or malformed retained BART state schema:",
            conditionMessage(e)))
        )
        if (!isTRUE(installed)) {
          schema_error("retained BART state does not fit the sampler")
        }
        if (!is.null(reg)) reg[[as.character(nn)]] <- token
      }
      out[, nn] <- as.numeric(sampler_list[[nn]]$predict(X, offset.test = NULL))
    }
    out
  }
}
