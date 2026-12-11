# Covariates for relabelled variables (Smith procedure) ---------------------
#
# When the relabelled variable (e.g. a participant-level biomarker) is
# correlated with covariates in the model (e.g. age and sex), permuting it
# breaks that correlation and the test is no longer exact. The Smith
# procedure (Winkler et al., 2014) orthogonalises the variable with respect to
# the covariates at the level of the units, and permutes the residual: the
# covariates keep their values and their association with the response.

# Replace `variable` by its residual on `covariates` (computed on one row per
# unit) and refit the model. Returns the new data and model.
smith_adjust <- function(model, data, variable, covariates, unit,
                         call = rlang::caller_env()) {
  if (!inherits(covariates, "formula") || length(covariates) != 2) {
    cli::cli_abort("{.arg covariates} must be a one-sided formula, e.g.
                    {.code ~ age + sex}.", call = call)
  }
  cov_vars <- all.vars(covariates)
  if (length(cov_vars) == 0) {
    cli::cli_abort("{.arg covariates} names no variable.", call = call)
  }
  if (variable %in% cov_vars) {
    cli::cli_abort("{.field {variable}} cannot be one of its own covariates.",
                   call = call)
  }
  missing <- setdiff(c(cov_vars, unit), names(data))
  if (length(missing) > 0) {
    cli::cli_abort("Column{?s} {.field {missing}} not found in the data.",
                   call = call)
  }
  fixed_vars <- all.vars(reformulas::nobars(stats::formula(model))[[3]])
  absent <- setdiff(cov_vars, fixed_vars)
  if (length(absent) > 0) {
    cli::cli_abort(c(
      "Covariate{?s} {.field {absent}} {?is/are} not in the fixed effects of
       the model.",
      "i" = "The Smith procedure adjusts for covariates that are in the
             model; add them to the model formula."
    ), call = call)
  }
  if (!is.numeric(data[[variable]])) {
    cli::cli_abort(c(
      "{.arg covariates} requires a numeric {.field {variable}}.",
      "i" = "Code a two-level variable as numeric (e.g. 0/1) to orthogonalise
             it."
    ), call = call)
  }
  g <- as.character(data[[unit]])
  for (v in c(variable, cov_vars)) {
    const <- all(tapply(as.character(data[[v]]), g,
                        function(z) length(unique(z)) == 1))
    if (!const) {
      cli::cli_abort(c(
        "{.field {v}} must be constant within each {.field {unit}}.",
        "i" = "The Smith procedure orthogonalises a unit-level variable with
               respect to unit-level covariates."
      ), call = call)
    }
  }
  # Units in sorted order, so that the residuals are identical (to the last
  # bit) for every data set with the same units, e.g. the models of a
  # family in perm_maxt()
  units <- sort(unique(g))
  first <- match(units, g)
  unit_data <- data[first, c(variable, cov_vars), drop = FALSE]
  f <- stats::reformulate(attr(stats::terms(covariates), "term.labels"),
                          response = variable)
  r <- stats::resid(stats::lm(f, data = unit_data))
  r <- r - mean(r)
  newdata <- data
  newdata[[variable]] <- unname(r)[match(g, units)]
  refit <- make_refitter(model, call = call)
  new_model <- suppressMessages(refit(newdata))
  list(model = new_model, data = newdata, covariates = covariates,
       r2 = 1 - stats::var(r) / stats::var(unit_data[[variable]]))
}

# Inform when a relabelled variable is correlated (|r| >= 0.2 at the unit
# level) with another numeric unit-level variable of the model and no
# covariates were given: relabelling it alone is then not exact.
check_unit_confounds <- function(model, data, variable, unit) {
  if (is.null(unit) || !unit %in% names(data) ||
      !is.numeric(data[[variable]])) {
    return(invisible(NULL))
  }
  fixed_vars <- setdiff(all.vars(reformulas::nobars(stats::formula(model))[[3]]),
                        c(variable, unit))
  fixed_vars <- intersect(fixed_vars, names(data))
  g <- as.character(data[[unit]])
  first <- match(unique(g), g)
  x <- data[[variable]][first]
  if (stats::sd(x) == 0) return(invisible(NULL))
  flagged <- Filter(function(v) {
    z <- data[[v]]
    if (!is.numeric(z) || !is.null(dim(z))) return(FALSE)
    const <- all(tapply(z, g, function(w) length(unique(w)) == 1))
    if (!const || stats::sd(z[first]) == 0) return(FALSE)
    abs(stats::cor(x, z[first])) >= 0.2
  }, fixed_vars)
  if (length(flagged) > 0) {
    cli::cli_inform(c(
      "!" = "{.field {variable}} is correlated with {.field {flagged}} across
             units.",
      "i" = "Relabelling {.field {variable}} alone also breaks that correlation.
             If {.field {flagged}} {?is a covariate/are covariates}, pass
             {.code covariates = ~ {paste(flagged, collapse = ' + ')}} (Smith
             procedure)."
    ))
  }
  invisible(NULL)
}
