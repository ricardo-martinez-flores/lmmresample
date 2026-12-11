# Resampling engines --------------------------------------------------------
#
# An engine knows how to build B resampled data sets for one test. Two
# engines are available:
#
# * "relabel": the values of the tested variable are permuted (or swapped
#   by block) across whole units. Exact for a main effect without nuisance
#   terms correlated with it.
# * "freedman-lane": the reduced model (without the tested term) is fitted,
#   and its residuals are permuted across whole units, or sign-flipped by
#   block, before being added back to its fitted values (Freedman & Lane,
#   1983; Winkler et al., 2014). Valid in the presence of nuisance terms and
#   for interactions and terms with several coefficients.

# Choose the method, resolve the coefficients and the type of statistic.
# For relabelling, `variable` is the data column whose values are permuted
# among units: the term itself for a main effect, or the variable of an
# interaction that is constant within units (e.g. a participant-level
# biomarker in `condition:biomarker`).
resolve_test <- function(model, data, term, coef, method, variable = NULL,
                         unit = NULL, covariates = NULL,
                         call = rlang::caller_env()) {
  info <- term_info(model, term, call = call)
  if (method == "auto") {
    simple <- info$is_column && !info$in_interaction && is.null(coef) &&
      length(info$coefs) == 1
    method <- if (!is.null(variable) || !is.null(covariates)) {
      "relabel"
    } else if (simple || (info$is_column && !info$in_interaction &&
                          !is.null(coef))) {
      "relabel"
    } else {
      "freedman-lane"
    }
  }
  if (!is.null(covariates) && method != "relabel") {
    cli::cli_abort(c(
      "{.arg covariates} is used with {.code method = \"relabel\"}.",
      "i" = "Freedman-Lane already adjusts for every other term of the
             model."
    ), call = call)
  }
  if (method == "relabel" && is.null(variable) && is.null(covariates) &&
      info$is_column && !info$in_interaction &&
      (length(info$coefs) == 1 || !is.null(coef))) {
    # Main effect of a column of the data (behaviour of version 0.1.0)
    return(list(method = "relabel", variable = term,
                coefs = resolve_coef(model, term, coef, call = call),
                type = "t"))
  }
  if (info$in_interaction && !centred_vars(model, info$others)) {
    cli::cli_abort(c(
      "{.val {term}} is contained in a higher-order term
       ({.val {info$higher}}).",
      "i" = "Test the highest-order interaction first; the meaning of a
             lower-order term depends on how the variables are coded when
             the interaction is in the model.",
      "i" = "A lower-order term can be tested when every variable it
             interacts with is numeric and centred (mean zero), e.g.
             orthogonal polynomials from {.fn poly} in growth curve
             analysis, a centred spline basis from {.fn centred_ns}, or a
             two-level condition coded -0.5/0.5; it is then the effect at
             the mean of those variables.",
      if (any(grepl("^(splines::)?(ns|bs)\\(", info$others))) {
        c("i" = "For a spline of time, replace {.code ns(time, df)} by
                 {.code centred_ns(time, df)}.")
      }
    ), call = call)
  }
  coefs <- if (is.null(coef)) info$coefs else {
    if (!all(coef %in% info$coefs)) {
      cli::cli_abort(c(
        "{.val {coef}} is not a coefficient of {.val {term}}.",
        "i" = "Available: {.val {info$coefs}}."
      ), call = call)
    }
    coef
  }
  if (method == "relabel") {
    variable <- relabel_variable(model, data, term, variable, unit,
                                 call = call)
  }
  list(method = method, variable = variable, coefs = coefs,
       type = if (length(coefs) > 1) "chi2" else "t")
}

# The variable relabelled to test `term`: `variable` if given (it must be a
# variable of the term), the term itself if it is a column of the data, or
# else the only variable of the term that is constant within units.
relabel_variable <- function(model, data, term, variable, unit,
                             call = rlang::caller_env()) {
  term_vars <- all.vars(stats::as.formula(paste("~", term)))
  if (!is.null(variable)) {
    check_column_name(variable, "variable", call = call)
    if (!variable %in% term_vars) {
      cli::cli_abort(c(
        "{.field {variable}} is not a variable of {.val {term}}.",
        "i" = "Variables of the term: {.field {term_vars}}."
      ), call = call)
    }
    return(variable)
  }
  if (term %in% names(data)) return(term)
  cand <- intersect(term_vars, names(data))
  if (!is.null(unit) && unit %in% names(data)) {
    g <- as.character(data[[unit]])
    cand <- Filter(function(v) {
      if (!is.null(dim(data[[v]]))) return(FALSE)  # e.g. a basis matrix
      all(tapply(as.character(data[[v]]), g,
                 function(z) length(unique(z)) == 1))
    }, cand)
  }
  if (length(cand) != 1) {
    cli::cli_abort(c(
      "Cannot tell which variable of {.val {term}} to relabel.",
      "i" = "Name it with {.arg variable}: the variable that is constant
             within each {.field {unit}} (e.g. a participant-level
             biomarker)."
    ), call = call)
  }
  cand
}

# TRUE if all variables are numeric and centred (mean zero) in the model
# frame, so that a lower-order term is the effect at their mean (e.g.
# orthogonal polynomial time in growth curve analysis).
centred_vars <- function(model, vars) {
  if (length(vars) == 0) return(TRUE)
  mf <- stats::model.frame(model)
  all(vapply(vars, function(v) {
    x <- mf[[v]]
    if (is.null(x) || !is.numeric(x)) return(FALSE)
    x <- as.matrix(x)
    scale <- pmax(apply(x, 2, stats::sd), 1e-12)
    all(abs(colMeans(x)) <= 1e-6 * scale)
  }, logical(1)))
}

# Coefficients of a fixed-effect term and its position in the hierarchy.
term_info <- function(model, term, call = rlang::caller_env()) {
  tt <- stats::terms(model)
  labels <- attr(tt, "term.labels")
  factors <- attr(tt, "factors")
  if (!term %in% labels) {
    cli::cli_abort(c(
      "{.val {term}} is not a fixed-effect term of the model.",
      "i" = "Fixed-effect terms: {.val {labels}}."
    ), call = call)
  }
  vars_of <- function(lab) rownames(factors)[factors[, lab] > 0]
  my_vars <- vars_of(term)
  higher <- Filter(function(lab) {
    lab != term && all(my_vars %in% vars_of(lab))
  }, labels)

  mm <- stats::model.matrix(model)
  assign <- attr(mm, "assign")
  coefs <- colnames(mm)[assign == match(term, labels)]
  est <- if (is_mixed(model)) lme4::fixef(model) else stats::coef(model)
  coefs <- intersect(coefs, names(est)[!is.na(est)])

  others <- setdiff(unique(unlist(lapply(higher, vars_of))), my_vars)
  list(coefs = coefs, higher = unlist(higher), others = others,
       in_interaction = length(higher) > 0,
       is_column = length(my_vars) == 1 && my_vars == term)
}

# Reduced model formula: the tested term is removed from the fixed effects
# and from any random-effects term in which it appears as a slope, because a
# random slope of the tested term would absorb the effect into the
# predicted random effects and leak it into the fitted values. The same
# applies to a random slope of a lower-order term contained in the tested
# term when the remaining variables of the tested term are constant within
# the grouping factor: e.g. when testing group:condition with group constant
# within participant, (condition | participant) absorbs the interaction,
# because a group difference in condition effects is a difference between
# participants' condition slopes.
reduced_formula <- function(model, term) {
  f <- stats::formula(model)
  env <- environment(f)
  drop_label <- function(rhs, label) {
    tt <- stats::terms(stats::as.formula(paste("~", rhs)))
    labs <- setdiff(attr(tt, "term.labels"), label)
    int <- attr(tt, "intercept") == 1
    if (length(labs) == 0) return(if (int) "1" else "0")
    paste(c(if (!int) "0", labs), collapse = " + ")
  }
  lhs <- deparse(f[[2]])
  if (!is_mixed(model)) {
    rhs <- drop_label(paste(deparse(f[[3]], width.cutoff = 500L),
                            collapse = " "), term)
    return(stats::as.formula(paste(lhs, "~", rhs), env = env))
  }
  fixed <- reformulas::nobars(f)
  fixed_rhs <- drop_label(paste(deparse(fixed[[3]], width.cutoff = 500L),
                                collapse = " "), term)
  mf <- stats::model.frame(model)
  bars <- vapply(reformulas::findbars(f), function(bar) {
    bar_lhs <- paste(deparse(bar[[2]], width.cutoff = 500L), collapse = " ")
    group <- paste(deparse(bar[[3]], width.cutoff = 500L), collapse = " ")
    slopes <- attr(stats::terms(stats::as.formula(paste("~", bar_lhs))),
                   "term.labels")
    absorbing <- Filter(function(lab) {
      absorbs_term(lab, term, all.vars(bar[[3]]), mf)
    }, slopes)
    new_lhs <- drop_label(bar_lhs, c(term, absorbing))
    # A random-effects term left without any effect is dropped entirely
    if (new_lhs == "0") return(NA_character_)
    paste0("(", new_lhs, " | ", group, ")")
  }, character(1))
  bars <- bars[!is.na(bars)]
  stats::as.formula(paste(lhs, "~", paste(c(fixed_rhs, bars),
                                          collapse = " + ")), env = env)
}

# TRUE if the random slope `slope` (grouped by `group_vars`) can absorb the
# fixed effect `term`: every variable of the slope is a variable of `term`,
# and every other variable of `term` is constant within the groups.
absorbs_term <- function(slope, term, group_vars, mf) {
  if (identical(slope, term)) return(TRUE)
  vars_of <- function(lab) all.vars(stats::as.formula(paste("~", lab)))
  slope_vars <- vars_of(slope)
  term_vars <- vars_of(term)
  if (length(slope_vars) == 0 || !all(slope_vars %in% term_vars)) return(FALSE)
  others <- setdiff(term_vars, slope_vars)
  if (length(others) == 0 || !all(c(others, group_vars) %in% names(mf))) {
    return(FALSE)
  }
  g <- interaction(mf[group_vars], drop = TRUE)
  all(vapply(others, function(v) {
    x <- mf[[v]]
    all(tapply(as.character(x), g, function(z) length(unique(z)) == 1))
  }, logical(1)))
}

# Random-effects terms of a fitted reduced model whose grouping factor is
# constant within each exchangeability block (i.e. strictly above the
# resampled units). Only these can be kept in the fitted values used by
# Freedman-Lane: predicted random effects at or below the units would absorb
# the tested effect.
re_form_above_units <- function(fit, data, block) {
  if (!is_mixed(fit)) return(NULL)
  bars <- reformulas::findbars(stats::formula(fit))
  keep <- vapply(bars, function(bar) {
    vars <- all.vars(bar[[3]])
    if (!all(vars %in% names(data))) return(FALSE)
    g <- interaction(data[vars], drop = TRUE)
    n_per_block <- tapply(as.character(g), block,
                          function(x) length(unique(x)))
    all(n_per_block == 1)
  }, logical(1))
  if (!any(keep)) return(NA)
  terms <- vapply(bars[keep], function(bar) {
    paste0("(", paste(deparse(bar, width.cutoff = 500L), collapse = " "), ")")
  }, character(1))
  stats::as.formula(paste("~", paste(terms, collapse = " + ")))
}

# Build an engine for one data set -----------------------------------------

# `reduced`: refitter of the reduced model, built beforehand when the engine
# is built in a parallel worker (where the arguments of the model call may not
# be found).
build_engine <- function(model, data, term, test, unit, exchange,
                         time = NULL, reduced = NULL,
                         call = rlang::caller_env()) {
  if (test$method == "relabel") {
    relabel_engine(data, if (is.null(test$variable)) term else test$variable,
                   unit, exchange, call = call)
  } else {
    fl_engine(model, data, term, unit, exchange, time = time,
              reduced = reduced, call = call)
  }
}

relabel_engine <- function(data, term, unit, exchange,
                           call = rlang::caller_env()) {
  ub <- build_units(data, term, unit, exchange, call = call)
  values <- data[[term]][ub$units$value_row]
  enc <- encode_values(values, exchange, call = call)
  space <- count_permutations(values, ub$units$block, exchange$type)
  unit_ids <- ub$units$unit
  # `call` (the caller's environment, for error messages) would carry the
  # caller's fitted model to the parallel workers with the functions below
  rm(call)
  list(
    space = space,
    n_units = nrow(ub$units),
    unit_ids = unit_ids,
    unit_blocks = ub$units$block,
    unit_values = as.character(values),
    # Express draws of another engine (`ref`) in this engine's ordering of
    # units and coding of values.
    translate = function(draws, ref) {
      map <- match(unit_ids, ref$unit_ids)
      code_map <- match(as.character(ref$distinct), as.character(enc$distinct))
      matrix(code_map[draws[map, , drop = FALSE]], nrow = length(unit_ids))
    },
    distinct = enc$distinct,
    draw = function(B) {
      generate_relabels(enc$codes, ub$units$block, exchange$type, B)
    },
    make_data = function(draws, b) {
      newdata <- data
      newdata[[term]] <- enc$distinct[draws[, b]][ub$row_unit]
      newdata
    }
  )
}

fl_engine <- function(model, data, term, unit, exchange, time = NULL,
                      reduced = NULL, call = rlang::caller_env()) {
  force(term)
  response <- response_name(model, call = call)
  ub <- build_units(data, NULL, unit, exchange, call = call)
  units <- ub$units
  row_unit <- ub$row_unit

  # Reduced model fitted to these data
  if (is.null(reduced)) {
    reduced <- make_refitter(model, formula = reduced_formula(model, term),
                             call = call)
  }
  fit_r <- suppressWarnings(suppressMessages(
    tryCatch(reduced(data), error = function(e) e)
  ))
  if (inherits(fit_r, "error")) {
    cli::cli_abort(c(
      "The reduced model (without {.val {term}}) could not be fitted.",
      "x" = conditionMessage(fit_r)
    ), call = call)
  }
  # Fitted values keep only random effects above the resampled units
  block_of_unit_row <- units$block[row_unit]
  fitted_r <- if (is_mixed(fit_r)) {
    re_form <- re_form_above_units(fit_r, data, block_of_unit_row)
    as.vector(stats::predict(fit_r, re.form = re_form))
  } else {
    as.vector(stats::fitted(fit_r))
  }
  resid_r <- data[[response]] - fitted_r

  # Position of each row within its unit (ordered by `time` if supplied)
  sizes <- tabulate(row_unit, nbins = nrow(units))
  if (exchange$type != "signflip") {
    if (any(sizes > 1) && is.null(time)) {
      cli::cli_abort(c(
        "Permuting residuals between units with several rows requires
         {.arg time}, so that samples are matched by their time within the
         unit.",
        "i" = "Supply the column giving the order of samples within units
               (e.g. {.code time = \"time\"}), or use {.fn exch_signflip},
               which does not move residuals between units."
      ), call = call)
    }
    same_size <- tapply(sizes, units$block, function(x) length(unique(x)) == 1)
    if (!all(same_size)) {
      cli::cli_abort(c(
        "Permuting residuals between units requires units of equal size
         within each {if (exchange$type == 'free') 'stratum' else 'block'}.",
        "x" = "Units of {.field {unit}} have different numbers of rows.",
        "i" = "Use {.fn exch_signflip}, which flips whole blocks and accepts
               units of any size, or make units the same length."
      ), call = call)
    }
  }
  tvals <- if (is.null(time)) seq_along(row_unit) else {
    check_column_name(time, "time", call = call)
    if (!time %in% names(data)) {
      cli::cli_abort("Column {.field {time}} not found in the data.",
                     call = call)
    }
    data[[time]]
  }
  ord <- order(row_unit, tvals)
  offsets <- c(0, cumsum(sizes))[seq_len(nrow(units))]
  pos <- integer(length(row_unit))
  pos[ord] <- sequence(sizes)
  if (exchange$type != "signflip" && !is.null(time) && any(sizes > 1)) {
    grid <- split(tvals[ord], row_unit[ord])
    same_grid <- tapply(seq_along(grid), units$block, function(i) {
      all(vapply(grid[i], function(g) isTRUE(all.equal(g, grid[[i[1]]])),
                 logical(1)))
    })
    if (!all(same_grid)) {
      cli::cli_abort(c(
        "Units exchanged within the same block have different time points.",
        "i" = "Residuals can only be permuted between units sampled at the
               same times; use {.fn exch_signflip} otherwise."
      ), call = call)
    }
  }

  block_of_row <- match(units$block[row_unit], unique(units$block))
  space <- count_permutations(units$unit, units$block, exchange$type)
  if (exchange$type == "signflip") space$uninformative <- 0L
  unit_ids <- units$unit
  block_ids <- unique(units$block)
  # The functions returned below are sent to parallel workers with this
  # environment: drop the fitted models, which are no longer needed.
  rm(model, fit_r, reduced, ub, tvals, call, block_of_unit_row)
  if (exists("re_form", inherits = FALSE)) rm(re_form)
  if (exists("grid", inherits = FALSE)) rm(grid)

  list(
    space = space,
    n_units = nrow(units),
    unit_ids = unit_ids,
    unit_blocks = units$block,
    block_ids = block_ids,
    # Express draws generated by another engine (`ref`) on the same units in
    # this engine's own ordering of units and blocks.
    translate = function(draws, ref) {
      if (exchange$type == "signflip") {
        draws[match(block_ids, ref$block_ids), , drop = FALSE]
      } else {
        map <- match(unit_ids, ref$unit_ids)
        inv <- match(ref$unit_ids, unit_ids)
        matrix(inv[draws[map, , drop = FALSE]], nrow = length(unit_ids))
      }
    },
    draw = function(B) {
      if (exchange$type == "signflip") {
        n_blocks <- length(block_ids)
        matrix(sample(c(-1L, 1L), n_blocks * B, replace = TRUE),
               nrow = n_blocks)
      } else {
        generate_permutations(units$block, B)
      }
    },
    make_data = function(draws, b) {
      newdata <- data
      if (exchange$type == "signflip") {
        e <- resid_r * draws[block_of_row, b]
      } else {
        source_unit <- draws[row_unit, b]
        e <- resid_r[ord[offsets[source_unit] + pos]]
      }
      newdata[[response]] <- fitted_r + e
      newdata
    }
  )
}
