#' Bootstrap confidence intervals for fixed effects
#'
#' Computes bootstrap confidence intervals for the fixed-effect coefficients
#' of a linear model by resampling whole clusters (typically participants),
#' so that any dependence within clusters, such as autocorrelated samples
#' within trials, is preserved.
#'
#' @details
#' Two resampling schemes are available:
#'
#' * `resample = "case"`: clusters are drawn with replacement and the model
#'   is refitted to the resampled data. Clusters drawn more than once are
#'   given distinct identifiers, as are grouping factors nested within them
#'   (e.g. trials), so that each copy is treated as a different participant.
#' * `resample = "wild"`: the model is refitted to
#'   \eqn{y^* = X\hat\beta + v_c (y - X\hat\beta)}, where \eqn{X\hat\beta} are
#'   the fitted values of the fixed effects and \eqn{v_c = \pm 1} is drawn
#'   independently for each cluster (Rademacher weights). It keeps the
#'   design fixed, is robust to heteroscedasticity and behaves better than
#'   the case bootstrap with few clusters.
#'
#' Four interval types are available, and all replicates are stored, so
#' [confint()] can return another type without refitting (BCa only if the
#' jackknife was computed):
#'
#' * `"expanded"` (default): the percentile interval taken at a wider nominal
#'   level, so that it matches a *t* interval with \eqn{G - 1} degrees of
#'   freedom, where \eqn{G} is the number of clusters (expanded percentile
#'   interval; Hesterberg, 2015). Plain percentile intervals are too narrow
#'   with few clusters; the correction removes most of that shortfall and has
#'   little effect with many clusters (about 2% wider with 30 clusters).
#'   The limits are the quantiles at
#'   \eqn{\Phi(\mp \sqrt{G / (G - 1)}\, t_{1 - \alpha/2,\, G - 1})}.
#' * `"percentile"`: quantiles of the bootstrap distribution.
#' * `"bca"`: bias-corrected and accelerated (Efron, 1987), with acceleration
#'   estimated by a leave-one-cluster-out jackknife. It corrects for bias and
#'   skewness and is recommended with at least 2000 replicates. The jackknife
#'   requires one extra refit per cluster and is only computed when
#'   `ci = "bca"`.
#' * `"basic"`: reflection of the percentile interval around the estimate.
#'
#' With `strata`, case resampling draws clusters separately within each
#' stratum, so every bootstrap sample keeps the observed number of clusters
#' per stratum (e.g. 20 controls and 10 patients). Use it when clusters belong
#' to groups that are compared, such as patients and controls: unstratified
#' resampling would produce samples with unbalanced or empty groups. The
#' expanded percentile interval then uses \eqn{G - S} degrees of freedom,
#' where \eqn{S} is the number of strata. The wild bootstrap keeps the design
#' fixed, so strata are not needed there and `strata` is ignored.
#'
#' The Monte Carlo error of each limit (element `mc_error`, and the last
#' line of the printed output) is the standard error of the limit across
#' repetitions of the bootstrap with different seeds, estimated from the
#' order statistics around it. It shows whether `B` was large enough: a
#' value of a few per cent of the interval width is negligible.
#'
#' The case bootstrap requires clusters to be the top level of the design.
#' When the model contains random effects crossed with `cluster` (e.g. items
#' shared by all participants), the intervals reflect sampling of clusters
#' only and a warning is given; [lme4::bootMer()] provides a parametric
#' alternative.
#'
#' @param model A linear model fitted with [stats::lm()] or [lme4::lmer()].
#' @param cluster Name of the column identifying the clusters to resample.
#' @param resample Resampling scheme: `"case"` or `"wild"`. See Details.
#' @param ci Interval type: `"expanded"` (default), `"percentile"`, `"bca"`
#'   or `"basic"`. See Details.
#' @param level Confidence level.
#' @param strata Optional name of a column that is constant within each
#'   cluster (e.g. `"group"`). Case resampling is then done within its levels.
#'   See Details.
#' @param terms Names of the fixed-effect coefficients. By default all except
#'   the intercept and the coefficients of terms involving `cluster` (or
#'   grouping factors nested in it), which are not estimable in resampled
#'   data.
#' @param B Number of bootstrap replicates. The default, 4999, is suitable for
#'   reporting, in particular with BCa intervals.
#' @param seed Optional integer seed. The global random number generator
#'   state is left unchanged.
#' @param data The data used to fit `model`, if it cannot be recovered from
#'   the model call.
#' @param statfun Optional function of a fitted model returning a number, or
#'   a (preferably named) numeric vector, for which intervals are computed
#'   instead of the coefficients (`terms` is then not used). See the section
#'   on custom statistics.
#' @param mc_tol Optional tolerance for an adaptive number of replicates.
#'   Replicates are run in batches (1000, then 500 at a time) until the Monte
#'   Carlo error of every interval limit is at most `mc_tol` times the width
#'   of its interval, or `B` replicates have been run. For example,
#'   `mc_tol = 0.02` stops when repeating the bootstrap would move each limit
#'   by about 2% of the interval width. Not available for BCa intervals.
#'
#' @section Custom statistics:
#' With `statfun`, the intervals are for any quantity computed from the
#' fitted model instead of its coefficients, such as the latency or onset of
#' an effect read from the predicted curves, the time of the peak, or the
#' difference between conditions in a time window. The function receives
#' the original model, then every bootstrap refit (and, for BCa, every
#' leave-one-cluster-out refit), each holding its own data, so [predict()]
#' and [stats::model.frame()] work as usual. It must return a number or a
#' numeric vector of fixed length; names of the vector label the intervals.
#' Refits for which it fails are excluded and counted.
#'
#' Statistics that change in steps, such as an onset read from a grid of
#' time points, have bootstrap distributions with ties and gaps. The
#' percentile and expanded intervals handle them better than BCa, whose
#' bias correction and acceleration assume a smooth statistic. With
#' parallel workers, the function is sent to each worker together with its
#' environment: refer to functions of other packages as `pkg::fun`.
#'
#' @return An object of class `lmmr_boot` with methods for [print()],
#'   [confint()], [tidy()][generics::tidy] and [plot()].
#'
#' @references
#' Hesterberg, T. C. (2015). What teachers should know about the bootstrap:
#' Resampling in the undergraduate statistics curriculum. *The American
#' Statistician, 69*(4), 371-386. \doi{10.1080/00031305.2015.1089789}
#'
#' Efron, B. (1987). Better bootstrap confidence intervals. *Journal of the
#' American Statistical Association, 82*(397), 171-185.
#' \doi{10.1080/01621459.1987.10478410}
#'
#' Cameron, A. C., Gelbach, J. B., & Miller, D. L. (2008). Bootstrap-based
#' improvements for inference with clustered errors. *The Review of Economics
#' and Statistics, 90*(3), 414-427. \doi{10.1162/rest.90.3.414}
#'
#' @seealso [diag_loso()], [perm_test()]
#'
#' @examples
#' d <- sim_blocks("within", level = "trial", n_participants = 12,
#'                 n_trials = 10, effect_condition = 0.5, seed = 1)
#' m <- lm(y ~ condition + participant, data = d)
#'
#' # B is small here to keep the example fast; use the default for reporting
#' bt <- boot_ci(m, cluster = "participant", terms = "conditionB", ci = "bca",
#'               B = 99, seed = 1)
#' bt
#' confint(bt, type = "bca")
#' @export
boot_ci <- function(model,
                    cluster,
                    resample = c("case", "wild"),
                    ci = c("expanded", "percentile", "bca", "basic"),
                    level = 0.95,
                    strata = NULL,
                    terms = NULL,
                    B = 4999,
                    seed = NULL,
                    data = NULL,
                    mc_tol = NULL,
                    statfun = NULL) {
  call <- match.call()
  statfun_name <- statfun_label(substitute(statfun))
  check_model(model)
  check_column_name(cluster, "cluster")
  resample <- match.arg(resample)
  ci <- match.arg(ci)
  if (!is.null(mc_tol)) {
    check_number(mc_tol, "mc_tol", min = 0, max = 1, min_inclusive = FALSE)
    if (ci == "bca") {
      cli::cli_abort(c(
        "{.arg mc_tol} is not available for BCa intervals.",
        "i" = "Use {.code ci = \"expanded\"} or {.code \"percentile\"}, or a
               fixed {.arg B}."
      ))
    }
  }
  check_number(level, "level", min = 0, max = 1, min_inclusive = FALSE)
  if (level >= 1) cli::cli_abort("{.arg level} must be smaller than 1.")
  check_count(B, "B", min = 2)
  data <- model_data(model, data)
  if (!cluster %in% names(data)) {
    cli::cli_abort("Column {.field {cluster}} not found in the data.")
  }
  if (anyNA(data[[cluster]])) {
    cli::cli_abort("Column {.field {cluster}} contains missing values.")
  }
  est <- fixed_estimates(model)
  n_clusters <- length(unique(data[[cluster]]))
  if (n_clusters < 3) {
    cli::cli_abort("At least 3 clusters are needed; found {n_clusters}.")
  }
  stratum_of <- cluster_strata(data, cluster, strata)
  n_strata <- if (is.null(stratum_of) || resample == "wild") 1L else
    length(unique(stratum_of))

  nested <- nested_grouping(model, data, cluster)
  if (!is.null(statfun)) {
    if (!is.function(statfun)) {
      cli::cli_abort("{.arg statfun} must be a function of a fitted model.")
    }
    if (!is.null(terms)) {
      cli::cli_abort("{.arg terms} and {.arg statfun} cannot be used
                      together.")
    }
    v <- tryCatch(statfun(model), error = function(e) e)
    if (inherits(v, "error")) {
      cli::cli_abort("{.arg statfun} failed on the fitted model:
                      {conditionMessage(v)}")
    }
    if (!is.numeric(v) || length(v) < 1 || anyNA(v)) {
      cli::cli_abort("{.arg statfun} must return one or more numbers for the
                      fitted model.")
    }
    terms <- if (!is.null(names(v)) && all(nzchar(names(v))) &&
                 !anyDuplicated(names(v))) {
      names(v)
    } else if (length(v) == 1) {
      statfun_name
    } else {
      paste0(statfun_name, "[", seq_along(v), "]")
    }
    est <- stats::setNames(as.numeric(v), terms)
  } else {
    if (is.null(terms)) terms <- default_terms(model, c(cluster, nested))
    terms <- check_terms(terms, est)
  }
  refit <- make_refitter(model)
  make_data <- if (resample == "case") {
    case_resampler(data, cluster, nested, stratum_of)
  } else {
    wild_resampler(model, data, cluster)
  }

  ids <- with_seed(seed, make_data$draw(B))
  use_progress <- requireNamespace("progressr", quietly = TRUE)
  p <- if (use_progress) progressr::progressor(steps = B) else NULL
  worker <- boot_worker(refit, replicate_data(make_data$build, ids), terms, p,
                        statfun)
  packages <- refit_packages(model)
  run_batch <- function(idx) {
    future.apply::future_lapply(idx, worker, future.seed = FALSE,
                                future.packages = packages)
  }
  collect <- function(results) {
    list(
      boot = matrix(vapply(results, function(r) r$est, numeric(length(terms))),
                    ncol = length(terms), byrow = TRUE,
                    dimnames = list(NULL, terms)),
      status = vapply(results, function(r) r$status, character(1))
    )
  }

  # Jackknife (leave one cluster out) only needed for BCa acceleration
  jack <- if (ci == "bca") {
    loso_refits(refit, data, cluster, terms, packages = packages,
                statfun = statfun)$estimates
  } else {
    NULL
  }

  if (is.null(mc_tol)) {
    rs <- collect(run_batch(seq_len(B)))
  } else {
    # Adaptive number of replicates: batches of the pre-drawn resamples, in
    # order, until the Monte Carlo error of every interval limit is below
    # mc_tol times the width of its interval (or B is reached)
    results <- list()
    done <- 0L
    repeat {
      size <- if (done == 0L) min(B, 1000L) else 500L
      idx <- seq.int(done + 1L, min(B, done + size))
      results <- c(results, run_batch(idx))
      done <- max(idx)
      rs <- collect(results)
      tmp <- list(estimate = est[terms], boot = rs$boot, jackknife = jack,
                  n_clusters = n_clusters, n_strata = n_strata)
      mc <- boot_mc_error(tmp, ci, level)
      if (done >= B || all(mc$relative <= mc_tol, na.rm = TRUE)) break
    }
  }
  boot <- rs$boot
  status <- rs$status
  B_run <- nrow(boot)
  used <- stats::complete.cases(boot)
  if (sum(!used) / B_run > 0.05) {
    cli::cli_warn(c(
      "{sum(!used)} of {B_run} bootstrap refits {if (is.null(statfun))
       'failed or did not converge' else 'failed, did not converge or gave
       no value of {.arg statfun}'} and were excluded.",
      "i" = "Consider simplifying the random-effects structure."
    ))
  }

  out <- structure(
    list(
      estimate = est[terms],
      boot = boot,
      status = status,
      jackknife = jack,
      resample = resample,
      ci = ci,
      level = level,
      cluster = cluster,
      n_clusters = n_clusters,
      strata = if (resample == "case") strata else NULL,
      n_strata = n_strata,
      B = B,
      B_used = sum(used),
      B_run = B_run,
      mc_tol = mc_tol,
      custom = !is.null(statfun),
      seed = seed,
      call = call
    ),
    class = "lmmr_boot"
  )
  out$intervals <- boot_intervals(out, ci, level)
  out$mc_error <- boot_mc_error(out, ci, level)
  out
}

# Function run by the workers for each replicate, built outside boot_ci()
# so that its environment does not carry the model and the data.
boot_worker <- function(refit, make_data, terms, progress = NULL,
                        statfun = NULL) {
  force(refit); force(make_data); force(terms); force(progress)
  force(statfun)
  function(b) {
    res <- safe_refit_estimates(refit, make_data(b), terms, statfun)
    if (!is.null(progress)) progress()
    res
  }
}

# Grouping columns of the random effects nested within `cluster`, which must
# be relabelled when a cluster is drawn more than once. Crossed grouping
# factors trigger a warning.
nested_grouping <- function(model, data, cluster) {
  if (!is_mixed(model)) return(character(0))
  bars <- reformulas::findbars(stats::formula(model))
  cl <- as.character(data[[cluster]])
  nested <- character(0)
  for (bar in bars) {
    vars <- intersect(all.vars(bar[[3]]), names(data))
    # Groupings that include the cluster become unique once it is relabelled
    if (cluster %in% vars || length(vars) == 0) next
    g <- as.character(interaction(data[vars], drop = TRUE))
    n_per_level <- tapply(cl, g, function(x) length(unique(x)))
    if (all(n_per_level == 1)) {
      nested <- c(nested, vars)
    } else {
      label <- paste(vars, collapse = ":")
      cli::cli_warn(c(
        "Random effects grouped by {.field {label}} are crossed with
         {.field {cluster}}.",
        "i" = "Bootstrap intervals reflect sampling of {.field {cluster}}
               only, not of {.field {label}}. {.fn lme4::bootMer} provides a
               parametric alternative."
      ), call = rlang::caller_env(2))
    }
  }
  unique(nested)
}

# Stratum of each cluster (in order of first appearance), or NULL. The
# stratum column must be constant within clusters and every stratum must
# contain at least two clusters.
cluster_strata <- function(data, cluster, strata, call = rlang::caller_env()) {
  if (is.null(strata)) return(NULL)
  check_column_name(strata, "strata", call = call)
  if (!strata %in% names(data)) {
    cli::cli_abort("Column {.field {strata}} not found in the data.",
                   call = call)
  }
  if (anyNA(data[[strata]])) {
    cli::cli_abort("Column {.field {strata}} contains missing values.",
                   call = call)
  }
  cl <- as.character(data[[cluster]])
  st <- as.character(data[[strata]])
  per_cluster <- tapply(st, factor(cl, levels = unique(cl)),
                        function(x) length(unique(x)))
  if (any(per_cluster > 1)) {
    cli::cli_abort(c(
      "{.field {strata}} must be constant within each {.field {cluster}}.",
      "i" = "{sum(per_cluster > 1)} cluster{?s} belong{?s/} to more than one
             stratum."
    ), call = call)
  }
  stratum_of <- st[match(unique(cl), cl)]
  size <- table(stratum_of)
  if (any(size < 2)) {
    cli::cli_abort(c(
      "Every stratum needs at least 2 clusters.",
      "x" = "Too few in: {.val {names(size)[size < 2]}}."
    ), call = call)
  }
  stratum_of
}

case_resampler <- function(data, cluster, nested, stratum_of = NULL) {
  # Force the arguments: unevaluated promises would keep the caller's
  # environment (and its fitted model) in the functions sent to the workers
  force(data); force(cluster); force(nested); force(stratum_of)
  cl <- as.character(data[[cluster]])
  ids <- unique(cl)
  rows_of <- split(seq_len(nrow(data)), factor(cl, levels = ids))
  # Positions of the clusters of each stratum; each position is filled with a
  # cluster drawn from the same stratum
  groups <- if (is.null(stratum_of)) list(seq_along(ids)) else
    split(seq_along(ids), factor(stratum_of, levels = unique(stratum_of)))
  list(
    draw = function(B) {
      out <- matrix(0L, nrow = length(ids), ncol = B)
      for (g in groups) {
        out[g, ] <- g[sample.int(length(g), length(g) * B, replace = TRUE)]
      }
      out
    },
    build = function(draws, b) {
      pick <- draws[, b]
      rows <- unlist(rows_of[pick], use.names = FALSE)
      copy <- rep(seq_along(pick), lengths(rows_of[pick]))
      newdata <- data[rows, , drop = FALSE]
      for (v in c(cluster, nested)) {
        newdata[[v]] <- factor(paste0(as.character(newdata[[v]]), "#", copy))
      }
      rownames(newdata) <- NULL
      newdata
    }
  )
}

wild_resampler <- function(model, data, cluster) {
  force(data); force(cluster)
  response <- response_name(model)
  xb <- if (is_mixed(model)) {
    as.vector(stats::predict(model, re.form = NA))
  } else {
    as.vector(stats::fitted(model))
  }
  e <- data[[response]] - xb
  cl <- match(as.character(data[[cluster]]), unique(as.character(data[[cluster]])))
  n_cl <- max(cl)
  rm(model)  # not needed by the functions below, which go to the workers
  list(
    draw = function(B) {
      matrix(sample(c(-1L, 1L), n_cl * B, replace = TRUE), nrow = n_cl)
    },
    build = function(draws, b) {
      newdata <- data
      newdata[[response]] <- xb + draws[cl, b] * e
      newdata
    }
  )
}

# Interval computation ---------------------------------------------------------

boot_intervals <- function(x, type, level) {
  alpha <- (1 - level) / 2
  rows <- lapply(colnames(x$boot), function(cf) {
    b <- x$boot[, cf]
    b <- b[!is.na(b)]
    est <- x$estimate[[cf]]
    lim <- switch(type,
      expanded = stats::quantile(b, expanded_probs(
        x$n_clusters, alpha, if (is.null(x$n_strata)) 1L else x$n_strata),
                                 names = FALSE, type = 6),
      percentile = stats::quantile(b, c(alpha, 1 - alpha), names = FALSE,
                                   type = 6),
      basic = 2 * est - stats::quantile(b, c(1 - alpha, alpha), names = FALSE,
                                        type = 6),
      bca = bca_limits(b, est, if (is.null(x$jackknife)) NULL else
        x$jackknife[, cf], alpha)
    )
    data.frame(term = cf, estimate = est, conf.low = lim[1],
               conf.high = lim[2], type = type, level = level)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Monte Carlo error of the interval limits: how much each limit would vary
# if the bootstrap were repeated with another seed. For a limit at the
# quantile q of n replicates, it is half the distance between the order
# statistics at ranks n q -/+ sqrt(n q (1 - q)), a distribution-free
# estimate of the standard error of a sample quantile. `relative` is the
# larger of the two errors divided by the width of the interval. Not
# computed for BCa intervals.
boot_mc_error <- function(x, type, level) {
  alpha <- (1 - level) / 2
  probs <- switch(type,
    expanded = expanded_probs(x$n_clusters, alpha,
                              if (is.null(x$n_strata)) 1L else x$n_strata),
    percentile = c(alpha, 1 - alpha),
    basic = c(alpha, 1 - alpha),
    bca = NULL
  )
  rows <- lapply(colnames(x$boot), function(cf) {
    b <- sort(x$boot[, cf][!is.na(x$boot[, cf])])
    n <- length(b)
    if (is.null(probs) || n < 10) {
      return(data.frame(term = cf, mc.se.low = NA_real_, mc.se.high = NA_real_,
                        relative = NA_real_))
    }
    se <- vapply(probs, function(q) {
      half <- sqrt(n * q * (1 - q))
      lo <- max(1L, floor(n * q - half))
      hi <- min(n, ceiling(n * q + half))
      (b[hi] - b[lo]) / 2
    }, numeric(1))
    lim <- stats::quantile(b, probs, names = FALSE, type = 6)
    width <- abs(lim[2] - lim[1])
    data.frame(term = cf, mc.se.low = se[1], mc.se.high = se[2],
               relative = if (width > 0) max(se) / width else NA_real_)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Tail probabilities of the expanded percentile interval (Hesterberg, 2015):
# the normal quantile is replaced by a t quantile with G - 1 df, inflated by
# sqrt(G / (G - 1)).
expanded_probs <- function(n_clusters, alpha, n_strata = 1L) {
  df <- n_clusters - n_strata
  if (df < 1) return(c(alpha, 1 - alpha))
  z <- sqrt(n_clusters / df) * stats::qt(1 - alpha, df)
  stats::pnorm(c(-z, z))
}

bca_limits <- function(boot, est, jack, alpha) {
  if (is.null(jack)) {
    cli::cli_abort(c(
      "BCa intervals need the leave-one-cluster-out jackknife.",
      "i" = "Run {.fn boot_ci} with {.code ci = \"bca\"}."
    ), call = rlang::caller_env(3))
  }
  jack <- jack[!is.na(jack)]
  p_below <- mean(boot < est) + 0.5 * mean(boot == est)
  if (p_below <= 0 || p_below >= 1) {
    cli::cli_warn("BCa bias correction is undefined (all bootstrap estimates
                   on one side of the estimate); returning percentile limits.")
    return(stats::quantile(boot, c(alpha, 1 - alpha), names = FALSE,
                           type = 6))
  }
  z0 <- stats::qnorm(p_below)
  d <- mean(jack) - jack
  acc <- sum(d^3) / (6 * sum(d^2)^1.5)
  if (!is.finite(acc)) acc <- 0
  z <- stats::qnorm(c(alpha, 1 - alpha))
  adj <- stats::pnorm(z0 + (z0 + z) / (1 - acc * (z0 + z)))
  stats::quantile(boot, adj, names = FALSE, type = 6)
}

# Methods ---------------------------------------------------------------------

#' Confidence intervals from a bootstrap
#'
#' @param object An object of class `lmmr_boot`.
#' @param parm Coefficients to return; all by default.
#' @param level Confidence level.
#' @param type Interval type: `"expanded"`, `"percentile"`, `"bca"` or
#'   `"basic"`. Defaults to the type used in [boot_ci()].
#' @param ... Not used.
#' @return A matrix with one row per coefficient and the lower and upper
#'   limits, as returned by [stats::confint()].
#' @export
confint.lmmr_boot <- function(object, parm = NULL, level = object$level,
                              type = object$ci, ...) {
  type <- match.arg(type, c("expanded", "percentile", "bca", "basic"))
  iv <- boot_intervals(object, type, level)
  if (!is.null(parm)) iv <- iv[iv$term %in% parm, , drop = FALSE]
  pct <- paste0(format(100 * c((1 - level) / 2, 1 - (1 - level) / 2),
                       trim = TRUE), " %")
  matrix(c(iv$conf.low, iv$conf.high), ncol = 2,
         dimnames = list(iv$term, pct))
}

#' @export
print.lmmr_boot <- function(x, digits = 3, ...) {
  f <- function(v) formatC(v, digits = digits, format = "f")
  cat("\nBootstrap confidence intervals (", x$resample, " bootstrap of `",
      x$cluster, "`, ", x$n_clusters, " clusters",
      if (!is.null(x$strata)) paste0(" within ", x$n_strata, " strata of `",
                                     x$strata, "`"),
      ")\n\n", sep = "")
  iv <- x$intervals
  tab <- data.frame(
    Coefficient = iv$term,
    Estimate = f(iv$estimate),
    Lower = f(iv$conf.low),
    Upper = f(iv$conf.high),
    check.names = FALSE
  )
  if (isTRUE(x$custom)) names(tab)[1] <- "Statistic"
  cat(100 * x$level, "% ", ci_label(x$ci), " intervals\n", sep = "")
  print(tab, row.names = FALSE, right = FALSE)
  B_run <- if (is.null(x$B_run)) x$B else x$B_run
  cat("\nReplicates: ", x$B_used, " of ", B_run, " used", sep = "")
  if (B_run < x$B) {
    cat(" (stopped at Monte Carlo error <= ", 100 * x$mc_tol,
        "% of the interval width; maximum ", x$B, ")", sep = "")
  }
  cat("\n")
  rel <- if (is.null(x$mc_error)) NA_real_ else
    suppressWarnings(max(x$mc_error$relative, na.rm = TRUE))
  if (is.finite(rel)) {
    cat("Monte Carlo error of the limits: up to ", formatC(100 * rel,
        digits = 1, format = "f"), "% of the interval width\n", sep = "")
  }
  if (x$B < 1000) {
    cat("Note: fewer than 1000 replicates; treat these intervals as",
        "exploratory.\n")
  }
  cat("\n")
  invisible(x)
}

ci_label <- function(type) {
  switch(type, expanded = "expanded percentile", percentile = "percentile",
         bca = "BCa", basic = "basic")
}

#' Tidy a bootstrap
#'
#' @param x An object of class `lmmr_boot`.
#' @param type `"summary"` returns the estimates and intervals of the type
#'   used in [boot_ci()]; `"replicates"` returns all bootstrap estimates in
#'   long format.
#' @param ... Not used.
#' @return A data frame.
#' @export
tidy.lmmr_boot <- function(x, type = c("summary", "replicates"), ...) {
  type <- match.arg(type)
  if (type == "replicates") {
    return(data.frame(
      replicate = rep(seq_len(nrow(x$boot)), ncol(x$boot)),
      term = rep(colnames(x$boot), each = nrow(x$boot)),
      estimate = as.vector(x$boot)
    ))
  }
  x$intervals
}

#' Plot a bootstrap
#'
#' Shows the bootstrap distribution of each coefficient with the estimate,
#' the expanded percentile and percentile intervals, and the BCa interval if
#' it was computed, so that their differences (due to few clusters, bias or
#' skewness) can be seen.
#'
#' @param x An object of class `lmmr_boot`.
#' @param ... Not used.
#' @return A [ggplot2::ggplot()] object with one panel per coefficient.
#' @export
plot.lmmr_boot <- function(x, ...) {
  rlang::check_installed("ggplot2", reason = "to plot results.")
  reps <- tidy.lmmr_boot(x, type = "replicates")
  reps <- reps[!is.na(reps$estimate), ]
  shown <- unique(c("expanded", "percentile",
                    if (!is.null(x$jackknife)) "bca"))
  iv <- do.call(rbind, lapply(shown, function(t) boot_intervals(x, t, x$level)))
  labs <- c(expanded = "Expanded percentile", percentile = "Percentile",
            bca = "BCa")
  iv$type <- factor(labs[iv$type], levels = labs[shown])
  peak <- vapply(split(reps$estimate, reps$term), function(v) {
    if (length(unique(v)) < 2) return(1)
    max(stats::density(v)$y)
  }, numeric(1))
  iv$y <- -peak[iv$term] * 0.06 * as.integer(iv$type)
  est <- data.frame(term = names(x$estimate), estimate = unname(x$estimate))
  ggplot2::ggplot(reps, ggplot2::aes(x = .data$estimate)) +
    ggplot2::geom_density(fill = "grey85", colour = "grey40") +
    ggplot2::geom_vline(data = est, ggplot2::aes(xintercept = .data$estimate),
                        colour = "grey15") +
    ggplot2::geom_segment(
      data = iv,
      ggplot2::aes(x = .data$conf.low, xend = .data$conf.high,
                   y = .data$y, yend = .data$y, colour = .data$type),
      inherit.aes = FALSE, linewidth = 1.2
    ) +
    ggplot2::scale_colour_manual(values = c(`Expanded percentile` = "grey15",
                                            Percentile = "grey60",
                                            BCa = "#C0392B"), name = NULL) +
    ggplot2::facet_wrap(~term, scales = "free") +
    ggplot2::labs(
      x = "Bootstrap estimate", y = "Density",
      title = "Bootstrap distribution",
      subtitle = paste0(x$B_used, " ", x$resample, " bootstrap replicates; ",
                        100 * x$level, "% intervals below the axis")
    ) +
    theme_lmmr() +
    ggplot2::theme(legend.position = "bottom")
}
