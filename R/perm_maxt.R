#' Specify tests for a family of permutation tests
#'
#' Pairs a fitted model with the term or terms tested in it, for use in
#' [perm_maxt()].
#'
#' @inheritParams perm_test
#' @param term Fixed-effect term(s) to test. Several terms of the same model
#'   give one test each; with relabelling they share one refit per
#'   permutation.
#' @param coef Optional coefficient(s) of `term` (only with a single term).
#' @param family If `FALSE`, the tests are run with the same permutations
#'   but kept out of the family-wise correction (e.g. secondary outcomes).
#' @param statfun Optional function of a fitted model returning a single
#'   number, used as the statistic instead of the Wald statistic (only with a
#'   single term). The null hypothesis is still the one of `term`. See the
#'   section on custom statistics in [perm_test()]. In [perm_maxt()] its
#'   absolute value is used (two-sided test), and families that include it
#'   are combined by min-p. To test a term with both its Wald statistic and a
#'   custom statistic, give two specifications.
#' @return An object of class `lmmr_spec`.
#' @seealso [perm_maxt()]
#' @examples
#' d <- sim_blocks("within", level = "trial", n_participants = 6,
#'                 n_trials = 6, seed = 1)
#' perm_spec(lm(y ~ condition + participant, data = d), "condition")
#' @export
perm_spec <- function(model, term, coef = NULL, data = NULL, variable = NULL,
                      covariates = NULL, family = TRUE, statfun = NULL) {
  statfun_name <- statfun_label(substitute(statfun))
  check_model(model)
  if (!is.character(term) || length(term) < 1 || anyNA(term) ||
      any(!nzchar(term)) || anyDuplicated(term)) {
    cli::cli_abort("{.arg term} must be a character vector of distinct term
                    labels.")
  }
  if (!is.null(coef) && (!is.character(coef) || anyNA(coef))) {
    cli::cli_abort("{.arg coef} must be a character vector of coefficient
                    names.")
  }
  if (!is.null(coef) && length(term) > 1) {
    cli::cli_abort("{.arg coef} can only be given with a single term.")
  }
  if (!is.logical(family) || length(family) != 1 || is.na(family)) {
    cli::cli_abort("{.arg family} must be {.code TRUE} or {.code FALSE}.")
  }
  check_statfun(statfun, coef)
  if (!is.null(statfun) && length(term) > 1) {
    cli::cli_abort("{.arg statfun} can only be given with a single term.")
  }
  data <- model_data(model, data)
  for (t in term) term_info(model, t)
  structure(list(model = model, term = term, coef = coef, data = data,
                 variable = variable, covariates = covariates,
                 family = family, statfun = statfun,
                 statfun_name = if (!is.null(statfun)) statfun_name),
            class = "lmmr_spec")
}

#' @export
print.lmmr_spec <- function(x, ...) {
  cat("<test specification> ", paste0("`", x$term, "`", collapse = ", "),
      " in a ", class(x$model)[1], " model of `",
      deparse(stats::formula(x$model)[[2]]), "`",
      if (!isTRUE(x$family)) " (outside the family)", "\n", sep = "")
  invisible(x)
}

#' Family-wise permutation tests (max-t and min-p)
#'
#' Tests several model terms at once, for example the same condition effect
#' in one model per feature extracted from the same trials, and controls the
#' family-wise error rate with the max-t or min-p procedures of Westfall and
#' Young (1993). In each permutation the same resampling of units is applied to
#' every model, so the dependence among the test statistics is preserved and
#' the correction is less conservative than Bonferroni when the statistics
#' are correlated.
#'
#' @details
#' All models must be fitted to data that share the resampled units (e.g.
#' the same trials of the same participants). Two resampling methods are
#' available, as in [perm_test()]:
#'
#' * `"relabel"`: the values of one variable are reassigned among units,
#'   with the same permutation in every model. All specifications must
#'   relabel the same variable, with the same values for the same units (for
#'   example a participant-level biomarker in models of several outcomes). The
#'   tested terms may be the variable itself or its interactions with
#'   variables that change within units (e.g. `"condition:biomarker"`), and a
#'   specification may test several terms of the same model, which is then
#'   refitted once per permutation. See [perm_test()] for the hypothesis
#'   tested when the variable appears in interactions, and for covariates
#'   (Smith procedure).
#' * `"freedman-lane"`: the residuals of each reduced model are permuted or
#'   sign-flipped with the same draw for every model. Specifications may test
#'   different terms, including interactions and effects adjusted for
#'   covariates.
#'
#' With `method = "auto"`, relabelling is used when it is valid for every
#' specification, and Freedman-Lane otherwise.
#'
#' Two ways of combining the tests are available:
#'
#' * `combine = "max-t"`: in each permutation the largest statistic across
#'   tests is recorded. The statistics must be on the same scale, so every
#'   term must have a single coefficient (absolute *t* statistics).
#' * `combine = "min-p"`: each statistic is first converted into a p-value
#'   within its own permutation distribution, and the smallest p-value across
#'   tests is recorded. It accepts statistics on different scales, such as a
#'   *t* for a main effect and a chi-square for a condition by spline-of-time
#'   interaction, or a custom statistic from `perm_spec(statfun = )`, and
#'   gives each test the same weight.
#'
#' With `combine = "auto"`, max-t is used when every term has a single
#' coefficient and no custom statistic, and min-p otherwise.
#'
#' * `adjust = "single-step"`: the adjusted p-value of each test is the
#'   proportion of permutations whose maximum statistic (or minimum p-value)
#'   is at least as extreme as the observed one for that test.
#' * `adjust = "step-down"`: tests are ordered from the most to the least
#'   extreme and the maximum (or minimum) is taken only over the tests not yet
#'   rejected, with monotonicity enforced. It is uniformly more powerful than
#'   the single-step procedure and controls the family-wise error rate under
#'   the same conditions.
#'
#' Tests created with `perm_spec(..., family = FALSE)` are run with the same
#' permutations and get unadjusted p-values, but are left out of the family
#' (their adjusted p-value is `NA`).
#'
#' Adjusted p-values use the Phipson and Smyth (2010) correction. Permutations
#' in which any model failed to fit are excluded and counted. Tests are
#' two-sided.
#'
#' @param ... Named test specifications created with [perm_spec()]. Names are
#'   used to label the tests; a specification with several terms gives one
#'   test per term, labelled `name/term`.
#' @param unit,exchange,time,B,seed As in [perm_test()].
#' @param method Resampling method: `"auto"`, `"relabel"` or
#'   `"freedman-lane"`. See Details.
#' @param combine `"auto"`, `"max-t"` or `"min-p"`. See Details.
#' @param adjust `"step-down"` (default) or `"single-step"`. See Details.
#'
#' @return An object of class `lmmr_maxt` with methods for [print()],
#'   [tidy()][generics::tidy] and [plot()]. Its element `results` is a data
#'   frame with the observed statistic, the unadjusted permutation p-value
#'   and the family-wise adjusted p-value of each test; `null` is the matrix
#'   of permuted statistics (one column per test).
#'
#' @references
#' Westfall, P. H., & Young, S. S. (1993). *Resampling-based multiple
#' testing: Examples and methods for p-value adjustment*. Wiley.
#'
#' Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
#' zero. *Statistical Applications in Genetics and Molecular Biology, 9*(1),
#' Article 39. \doi{10.2202/1544-6115.1585}
#'
#' @seealso [perm_spec()], [perm_test()]
#'
#' @examples
#' d <- sim_blocks("within", level = "trial", n_participants = 10,
#'                 n_trials = 8, effect_condition = 0.5, seed = 1)
#' m_mean <- lm(y ~ condition + participant, data = d)
#' m_peak <- lm(peak ~ condition + participant, data = d)
#'
#' # B is small here to keep the example fast; use the default for reporting
#' res <- perm_maxt(
#'   mean = perm_spec(m_mean, "condition"),
#'   peak = perm_spec(m_peak, "condition"),
#'   unit = "trial", exchange = exch_signflip("participant"),
#'   B = 99, seed = 1
#' )
#' res
#'
#' # A participant-level variable and its interaction with condition, in two
#' # outcome models, with one permutation of participants for all tests
#' dm <- sim_blocks("mixed", level = "trial", n_participants = 16,
#'                  n_trials = 6, seed = 2)
#' dm$score <- ave(as.numeric(dm$group == "patient"), dm$participant) +
#'   rnorm(16)[as.integer(factor(dm$participant))]
#' dm$cond <- ifelse(dm$condition == "B", 0.5, -0.5)
#' if (requireNamespace("lme4", quietly = TRUE)) {
#'   m1 <- lme4::lmer(y ~ cond * score + (1 | participant), data = dm)
#'   m2 <- lme4::lmer(peak ~ cond * score + (1 | participant), data = dm)
#'   perm_maxt(
#'     mean = perm_spec(m1, c("score", "cond:score")),
#'     peak = perm_spec(m2, c("score", "cond:score")),
#'     unit = "participant", exchange = exch_free(), method = "relabel",
#'     B = 99, seed = 1
#'   )
#' }
#' @export
perm_maxt <- function(...,
                      unit,
                      exchange,
                      method = c("auto", "relabel", "freedman-lane"),
                      time = NULL,
                      combine = c("auto", "max-t", "min-p"),
                      adjust = c("step-down", "single-step"),
                      B = 4999,
                      seed = NULL) {
  call <- match.call()
  method <- match.arg(method)
  combine <- match.arg(combine)
  adjust <- match.arg(adjust)
  check_count(B, "B", min = 1)
  specs <- list(...)
  check_specs(specs)

  # One row per test: specification, term and resolved test
  tests <- do.call(c, lapply(seq_along(specs), function(i) {
    s <- specs[[i]]
    lapply(s$term, function(t) {
      list(spec = i, term = t,
           label = if (length(s$term) > 1) paste0(names(specs)[i], "/", t)
                   else names(specs)[i])
    })
  }))
  resolve_all <- function(m) {
    lapply(tests, function(t) {
      s <- specs[[t$spec]]
      resolve_test(s$model, s$data, t$term, s$coef, m, variable = s$variable,
                   unit = unit, covariates = s$covariates)
    })
  }
  resolved <- resolve_all(method)
  methods <- vapply(resolved, function(r) r$method, character(1))
  if (method == "auto" && length(unique(methods)) > 1) {
    resolved <- resolve_all("freedman-lane")
  }
  resampling <- resolved[[1]]$method
  # Custom statistics: label in place of the coefficients
  statfuns <- lapply(tests, function(t) specs[[t$spec]]$statfun)
  for (j in which(!vapply(statfuns, is.null, logical(1)))) {
    resolved[[j]]$coefs <- specs[[tests[[j]]$spec]]$statfun_name
    resolved[[j]]$type <- "custom"
  }
  k <- length(tests)
  labels <- vapply(tests, function(t) t$label, character(1))
  if (anyDuplicated(labels)) {
    cli::cli_abort("Test labels must be unique: {.val {labels[duplicated(labels)]}}.")
  }
  types <- vapply(resolved, function(r) r$type, character(1))
  in_family <- vapply(tests, function(t) specs[[t$spec]]$family, logical(1))
  if (sum(in_family) < 1) {
    cli::cli_abort("At least one specification must be in the family.")
  }
  if (combine == "auto") {
    combine <- if (all(types[in_family] == "t")) "max-t" else "min-p"
  }
  if (combine == "max-t" && any(types[in_family] != "t")) {
    cli::cli_abort(c(
      "With {.code combine = \"max-t\"} every tested term must have a single
       coefficient and no custom statistic.",
      "i" = "Use {.code combine = \"min-p\"} to combine statistics on
             different scales."
    ))
  }
  if (resampling == "relabel") {
    vars <- unique(vapply(resolved, function(r) r$variable, character(1)))
    if (length(vars) > 1) {
      cli::cli_abort(c(
        "With relabelling, all specifications must relabel the same
         variable.",
        "x" = "Found {.val {vars}}.",
        "i" = "Use {.code method = \"freedman-lane\"} to test different
               terms."
      ))
    }
  }

  # Specifications with covariates use the orthogonalised variable (Smith)
  for (i in seq_along(specs)) {
    s <- specs[[i]]
    if (resampling == "relabel" && !is.null(s$covariates)) {
      adj <- smith_adjust(s$model, s$data, resolved[[which(vapply(
        tests, function(t) t$spec, integer(1)) == i)[1]]]$variable,
        s$covariates, unit)
      specs[[i]]$model <- adj$model
      specs[[i]]$data <- adj$data
    }
  }

  # Refit groups: with relabelling, all terms of a specification share the
  # resampled data and one refit; with Freedman-Lane each test resamples the
  # residuals of its own reduced model.
  spec_of <- vapply(tests, function(t) t$spec, integer(1))
  group_of <- if (resampling == "relabel") spec_of else seq_len(k)
  groups <- lapply(unique(group_of), function(g) {
    j <- which(group_of == g)
    s <- specs[[spec_of[j[1]]]]
    list(tests = j,
         engine = build_engine(s$model, s$data, tests[[j[1]]]$term,
                               resolved[[j[1]]], unit, exchange, time),
         model = s$model)
  })
  ref <- groups[[1]]$engine
  check_permutation_space(ref$space, B, exchange, unit)
  for (g in groups[-1]) {
    check_same_engine_units(ref, g$engine, labels[g$tests[1]], resampling)
  }

  observed <- vapply(seq_len(k), function(j) {
    m <- specs[[spec_of[j]]]$model
    if (types[j] == "chi2") {
      wald_chi2(m, resolved[[j]]$coefs)[[1]]
    } else if (types[j] == "custom") {
      abs(custom_stat(statfuns[[j]], m))
    } else {
      abs(coef_stats(m, resolved[[j]]$coefs)[[1]])
    }
  }, numeric(1))
  if (anyNA(observed)) {
    cli::cli_abort("The observed statistic is not available for
                    {.val {labels[is.na(observed)]}}.")
  }

  draws_ref <- with_seed(seed, ref$draw(B))
  jobs <- lapply(groups, function(g) {
    list(refit = make_refitter(g$model),
         make_data = replicate_data(g$engine$make_data,
                                    g$engine$translate(draws_ref, ref)),
         coefs = lapply(g$tests, function(j) resolved[[j]]$coefs),
         types = types[g$tests],
         statfuns = statfuns[g$tests])
  })
  order_tests <- unlist(lapply(groups, function(g) g$tests))

  use_progress <- requireNamespace("progressr", quietly = TRUE)
  p <- if (use_progress) progressr::progressor(steps = B) else NULL
  results <- future.apply::future_lapply(
    seq_len(B), maxt_worker(jobs, p),
    future.seed = FALSE,
    future.packages = do.call(refit_packages,
                              lapply(groups, function(g) g$model))
  )

  null <- matrix(NA_real_, nrow = B, ncol = k, dimnames = list(NULL, labels))
  status <- matrix(NA_character_, nrow = B, ncol = k,
                   dimnames = list(NULL, labels))
  for (b in seq_len(B)) {
    st <- results[[b]]$stat
    ss <- results[[b]]$status
    status[b, order_tests] <- ss
    keep <- !ss %in% c("failed", "nonconverged")
    null[b, order_tests[keep]] <- abs(st[keep])
  }
  complete <- stats::complete.cases(null[, in_family, drop = FALSE])
  if (sum(!complete) / B > 0.05) {
    cli::cli_warn(c(
      "{sum(!complete)} of {B} permutations ({round(100 * sum(!complete) / B)}%)
       had at least one failed or non-convergent refit and were excluded.",
      "i" = "Consider simplifying the random-effects structure."
    ))
  }

  p_unadj <- vapply(seq_len(k), function(j) {
    ok <- if (in_family[j]) complete else !is.na(null[, j])
    perm_pvalue(observed[j], null[ok, j], "greater")
  }, numeric(1))
  null_used <- null[complete, in_family, drop = FALSE]
  p_adj <- rep(NA_real_, k)
  p_adj[in_family] <- if (combine == "max-t") {
    maxt_adjust(observed[in_family], null_used, adjust)
  } else {
    minp_adjust(observed[in_family], null_used, adjust)
  }

  structure(
    list(
      results = data.frame(
        test = labels,
        term = vapply(tests, function(t) t$term, character(1)),
        coef = vapply(resolved, function(t) paste(t$coefs, collapse = ", "),
                      character(1)),
        stat = vapply(seq_len(k), function(j) {
          switch(types[j],
                 chi2 = paste0("chi2(", length(resolved[[j]]$coefs), ")"),
                 custom = paste0("|", resolved[[j]]$coefs, "|"),
                 "|t|")
        }, character(1)),
        statistic = unname(observed),
        p.value = p_unadj,
        p.adjusted = p_adj,
        in_family = in_family,
        row.names = NULL
      ),
      null = null,
      status = status,
      term = paste(unique(vapply(tests, function(t) t$term, character(1))),
                   collapse = ", "),
      variable = if (resampling == "relabel") resolved[[1]]$variable else NULL,
      unit = unit,
      exchange = exchange,
      method = resampling,
      adjust = adjust,
      combine = combine,
      stat_label = "t",
      n_units = ref$n_units,
      n_blocks = ref$space$n_blocks,
      B = B,
      B_used = sum(complete),
      seed = seed,
      call = call
    ),
    class = "lmmr_maxt"
  )
}

# Function run by the workers for each permutation: one refit per group,
# and the statistics of all the tests of the group from that refit. Built
# here so that its environment holds only the refit jobs (not the models).
maxt_worker <- function(jobs, progress = NULL) {
  force(jobs); force(progress)
  function(b) {
    out <- lapply(jobs, function(job) {
      res <- safe_fit(job$refit, job$make_data(b))
      st <- vapply(seq_along(job$coefs), function(i) {
        if (is.null(res$fit)) return(NA_real_)
        if (job$types[i] == "chi2") {
          wald_chi2(res$fit, job$coefs[[i]])[[1]]
        } else if (job$types[i] == "custom") {
          custom_stat(job$statfuns[[i]], res$fit)
        } else {
          coef_stats(res$fit, job$coefs[[i]])[[1]]
        }
      }, numeric(1))
      ss <- rep(res$status, length(st))
      ss[is.na(st) & ss == "ok"] <- "failed"
      list(stat = st, status = ss)
    })
    if (!is.null(progress)) progress()
    list(stat = unlist(lapply(out, `[[`, "stat")),
         status = unlist(lapply(out, `[[`, "status")))
  }
}

# All engines in a family must resample the same units with the same blocks.
check_same_engine_units <- function(ref, engine, name, resampling,
                                    call = rlang::caller_env()) {
  if (!setequal(ref$unit_ids, engine$unit_ids)) {
    cli::cli_abort(c(
      "Specification {.val {name}} does not have the same units as the
       first one.",
      "i" = "All models must be fitted to the same trials or participants."
    ), call = call)
  }
  idx <- match(ref$unit_ids, engine$unit_ids)
  if (!identical(ref$unit_blocks, engine$unit_blocks[idx])) {
    cli::cli_abort("Specification {.val {name}} assigns different blocks to
                    the same units.", call = call)
  }
  if (resampling == "relabel" &&
      !identical(ref$unit_values, engine$unit_values[idx])) {
    cli::cli_abort("Specification {.val {name}} assigns different values of
                    the tested variable to the same units.", call = call)
  }
  invisible(NULL)
}

# Westfall-Young max-t adjusted p-values (two-sided, absolute statistics).
maxt_adjust <- function(observed, null, method) {
  k <- length(observed)
  n <- nrow(null)
  if (n == 0) return(rep(NA_real_, k))
  tol <- 1e-8 * pmax(1, observed)
  if (method == "single-step") {
    max_null <- apply(null, 1, max)
    return(vapply(seq_len(k), function(j) {
      (sum(max_null >= observed[j] - tol[j]) + 1) / (n + 1)
    }, numeric(1)))
  }
  ord <- order(observed, decreasing = TRUE)
  p <- numeric(k)
  for (r in seq_len(k)) {
    j <- ord[r]
    remaining <- ord[r:k]
    max_null <- apply(null[, remaining, drop = FALSE], 1, max)
    p[j] <- (sum(max_null >= observed[j] - tol[j]) + 1) / (n + 1)
  }
  # Enforce monotonicity along the ordering
  p[ord] <- cummax(p[ord])
  p
}

# Permutation p-values of the observed statistics (row 1) and of every
# permuted statistic, each computed within its own column of
# rbind(observed, null), so that the observed data are part of the reference
# set (larger statistics are more extreme).
column_pvalues <- function(observed, null) {
  all <- rbind(observed, null)
  n <- nrow(all)
  matrix(apply(all, 2, function(v) (n - rank(v, ties.method = "min") + 1) / n),
         nrow = n)
}

# Westfall-Young min-p adjusted p-values.
minp_adjust <- function(observed, null, method) {
  k <- length(observed)
  if (nrow(null) == 0) return(rep(NA_real_, k))
  pv <- column_pvalues(observed, null)
  p_obs <- pv[1, ]
  tol <- 1e-12
  if (method == "single-step") {
    min_all <- apply(pv, 1, min)
    return(vapply(seq_len(k), function(j) {
      mean(min_all <= p_obs[j] + tol)
    }, numeric(1)))
  }
  ord <- order(p_obs)
  p <- numeric(k)
  for (r in seq_len(k)) {
    j <- ord[r]
    remaining <- ord[r:k]
    min_all <- apply(pv[, remaining, drop = FALSE], 1, min)
    p[j] <- mean(min_all <= p_obs[j] + tol)
  }
  p[ord] <- cummax(p[ord])
  p
}

check_specs <- function(specs, call = rlang::caller_env()) {
  if (length(specs) < 2) {
    cli::cli_abort("{.fn perm_maxt} needs at least two specifications.",
                   call = call)
  }
  if (!all(vapply(specs, inherits, logical(1), "lmmr_spec"))) {
    cli::cli_abort("All arguments in {.arg ...} must be created with
                    {.fn perm_spec}.", call = call)
  }
  nms <- names(specs)
  if (is.null(nms) || any(!nzchar(nms)) || anyDuplicated(nms)) {
    cli::cli_abort("Specifications must have unique names, e.g.
                    {.code perm_maxt(peak = perm_spec(...), latency =
                    perm_spec(...), ...)}.", call = call)
  }
  invisible(specs)
}

# Methods -------------------------------------------------------------------

#' @export
print.lmmr_maxt <- function(x, digits = 3, ...) {
  cat("\nFamily-wise permutation tests for `", x$term, "` (", x$combine,
      ", ", x$adjust, ")\n\n", sep = "")
  cat("Method:    ", method_label(x$method), "\n", sep = "")
  if (!is.null(x$variable)) {
    cat("Relabels:  `", x$variable, "`\n", sep = "")
  }
  cat("Exchange:  ", format(x$exchange, unit = x$unit), " (", x$n_units,
      " units", if (!is.null(x$exchange$block)) {
        paste0(" in ", x$n_blocks, " blocks")
      }, ")\n", sep = "")
  cat("Resamples: ", x$B_used, " of ", x$B, " permutations used\n\n",
      sep = "")
  res <- x$results
  tab <- data.frame(
    Test = res$test,
    Statistic = paste(res$stat, "=",
                      formatC(res$statistic, digits = digits, format = "f")),
    `p (unadjusted)` = vapply(res$p.value, format_p, character(1)),
    `p (family-wise)` = vapply(res$p.adjusted, format_p, character(1)),
    check.names = FALSE
  )
  if (!is.null(res$in_family) && !all(res$in_family)) {
    tab$`p (family-wise)`[!res$in_family] <- "(not in family)"
  }
  print(tab, row.names = FALSE, right = FALSE)
  if (x$B < 1000) {
    cat("\nNote: fewer than 1000 permutations; treat these results as",
        "exploratory.\n")
  }
  cat("\n")
  invisible(x)
}

#' Tidy family-wise permutation tests
#'
#' @param x An object of class `lmmr_maxt`.
#' @param type `"summary"` returns one row per test; `"null"` returns the
#'   permuted statistics in long format.
#' @param ... Not used.
#' @return A data frame.
#' @export
tidy.lmmr_maxt <- function(x, type = c("summary", "null"), ...) {
  type <- match.arg(type)
  if (type == "null") {
    return(data.frame(
      permutation = rep(seq_len(nrow(x$null)), ncol(x$null)),
      test = rep(colnames(x$null), each = nrow(x$null)),
      statistic = as.vector(x$null)
    ))
  }
  out <- x$results
  out$method <- paste0(x$combine, " (", x$adjust, "), ", x$method)
  out
}

#' Plot family-wise permutation tests
#'
#' Shows the permutation distribution of the maximum absolute statistic
#' (max-t) or of the minimum p-value (min-p) across tests, with the observed
#' value of each test and the critical value that controls the family-wise
#' error rate at `alpha`.
#'
#' @param x An object of class `lmmr_maxt`.
#' @param alpha Family-wise significance level for the critical value.
#' @param ... Not used.
#' @return A [ggplot2::ggplot()] object.
#' @export
plot.lmmr_maxt <- function(x, alpha = 0.05, ...) {
  rlang::check_installed("ggplot2", reason = "to plot results.")
  null <- x$null[stats::complete.cases(x$null), , drop = FALSE]
  obs <- x$results
  obs$significant <- obs$p.adjusted <= alpha
  if (identical(x$combine, "min-p")) {
    pv <- column_pvalues(obs$statistic, null)
    min_p <- apply(pv[-1, , drop = FALSE], 1, min)
    critical <- stats::quantile(min_p, alpha, names = FALSE)
    return(
      ggplot2::ggplot(data.frame(value = min_p),
                      ggplot2::aes(x = .data$value)) +
        ggplot2::geom_histogram(bins = 40, fill = "grey75", colour = "white",
                                linewidth = 0.2) +
        ggplot2::geom_vline(xintercept = critical, linetype = "dashed",
                            colour = "grey30") +
        ggplot2::geom_vline(
          data = obs,
          ggplot2::aes(xintercept = .data$p.value, colour = .data$significant),
          linewidth = 0.8
        ) +
        ggplot2::geom_text(
          data = obs,
          ggplot2::aes(x = .data$p.value, y = Inf, label = .data$test,
                       colour = .data$significant),
          angle = 90, hjust = 1.1, vjust = -0.4, size = 3.2,
          show.legend = FALSE
        ) +
        ggplot2::scale_x_log10() +
        ggplot2::scale_colour_manual(
          values = c(`TRUE` = "#C0392B", `FALSE` = "grey20"),
          labels = c(`TRUE` = "significant", `FALSE` = "not significant"),
          name = NULL
        ) +
        ggplot2::labs(
          x = "Minimum p-value across tests (log scale)", y = "Permutations",
          title = "Family-wise null distribution (min-p)",
          subtitle = paste0("Lines: unadjusted p of each test; dashed: ",
                            "critical value at family-wise alpha = ", alpha)
        ) +
        theme_lmmr() +
        ggplot2::theme(legend.position = "bottom")
    )
  }
  max_null <- apply(null, 1, max)
  critical <- stats::quantile(max_null, 1 - alpha, names = FALSE)
  ggplot2::ggplot(data.frame(value = max_null),
                  ggplot2::aes(x = .data$value)) +
    ggplot2::geom_histogram(bins = 50, fill = "grey75", colour = "white",
                            linewidth = 0.2) +
    ggplot2::geom_vline(xintercept = critical, linetype = "dashed",
                        colour = "grey30") +
    ggplot2::geom_vline(
      data = obs,
      ggplot2::aes(xintercept = .data$statistic, colour = .data$significant),
      linewidth = 0.8
    ) +
    ggplot2::geom_text(
      data = obs,
      ggplot2::aes(x = .data$statistic, y = Inf, label = .data$test,
                   colour = .data$significant),
      angle = 90, hjust = 1.1, vjust = -0.4, size = 3.2, show.legend = FALSE
    ) +
    ggplot2::scale_colour_manual(
      values = c(`TRUE` = "#C0392B", `FALSE` = "grey20"),
      labels = c(`TRUE` = "significant", `FALSE` = "not significant"),
      name = NULL
    ) +
    ggplot2::labs(
      x = "Maximum |t| across tests",
      y = "Permutations",
      title = paste0("Family-wise null distribution: ", x$term),
      subtitle = paste0("Dashed line: critical value at family-wise alpha = ",
                        alpha, " (", round(critical, 2), "); ", x$B_used,
                        " permutations")
    ) +
    theme_lmmr() +
    ggplot2::theme(legend.position = "bottom")
}
