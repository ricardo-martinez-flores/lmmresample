#' Centred natural spline basis
#'
#' A natural cubic spline basis ([splines::ns()]) whose columns are centred
#' to mean zero. In a model such as `y ~ condition * centred_ns(time, 4)`,
#' the condition term is then the condition effect at the average of the
#' time course, and it can be tested with [perm_test()] while the
#' condition-by-time interaction is in the model, as with orthogonal
#' polynomials from [poly()] in growth curve analysis. With an uncentred
#' basis, the condition term is the effect at the first time point and
#' lower-order terms are refused.
#'
#' @details
#' The basis can be used directly in a model formula. The knots and the
#' centring are stored with the basis, so [predict()] on new data uses the
#' same basis.
#'
#' With bootstrap resampling ([boot_ci()]) a basis written in the formula is
#' recomputed on every resampled data set, so its knots and centring change
#' slightly between replicates. To keep exactly the same basis, compute it
#' once and store it as a column of the data:
#' `d$time_basis <- centred_ns(d$time, 4)` and then
#' `y ~ condition * time_basis`.
#'
#' @param x Numeric vector (e.g. time within trial).
#' @param df Degrees of freedom (number of columns), as in [splines::ns()].
#' @param knots,Boundary.knots,intercept As in [splines::ns()].
#' @param centre Column means to subtract. By default, the column means of
#'   the basis evaluated at `x`; supplied by [predict()] for new data.
#'
#' @return A numeric matrix with one column per basis function, each with
#'   mean zero over `x`, of class `"centred_ns"`.
#' @seealso [splines::ns()], [perm_test()]
#' @examples
#' t <- seq(0, 2, length.out = 50)
#' b <- centred_ns(t, df = 4)
#' round(colMeans(b), 12)
#'
#' d <- sim_blocks("within", n_participants = 8, n_trials = 6, n_time = 20,
#'                 effect_condition = 0.4, seed = 1)
#' d$cond <- ifelse(d$condition == "B", 0.5, -0.5)
#' if (requireNamespace("lme4", quietly = TRUE)) {
#'   m <- lme4::lmer(y ~ cond * centred_ns(time, 3) + (1 | participant),
#'                   data = d)
#'   # The condition term can be tested with the interaction in the model
#'   perm_test(m, "cond", unit = "trial",
#'             exchange = exch_signflip("participant"), B = 49, seed = 1)
#' }
#' @export
centred_ns <- function(x, df = NULL, knots = NULL, intercept = FALSE,
                       Boundary.knots = range(x), centre = NULL) {
  if (!is.numeric(x)) {
    cli::cli_abort("{.arg x} must be numeric.")
  }
  basis <- splines::ns(x, df = df, knots = knots, intercept = intercept,
                       Boundary.knots = Boundary.knots)
  mat <- unclass(basis)[, seq_len(ncol(basis)), drop = FALSE]
  if (is.null(centre)) centre <- colMeans(mat, na.rm = TRUE)
  if (length(centre) != ncol(mat)) {
    cli::cli_abort("{.arg centre} must have one value per column
                    ({ncol(mat)}).")
  }
  out <- sweep(mat, 2, centre)
  dimnames(out) <- list(names(x), as.character(seq_len(ncol(out))))
  attr(out, "knots") <- attr(basis, "knots")
  attr(out, "Boundary.knots") <- attr(basis, "Boundary.knots")
  attr(out, "intercept") <- attr(basis, "intercept")
  attr(out, "centre") <- unname(centre)
  class(out) <- c("centred_ns", "matrix", "array")
  out
}

#' @export
predict.centred_ns <- function(object, newx, ...) {
  if (missing(newx)) return(object)
  centred_ns(newx, knots = attr(object, "knots"),
             Boundary.knots = attr(object, "Boundary.knots"),
             intercept = attr(object, "intercept"),
             centre = attr(object, "centre"))
}

# Safe prediction: predict() on a model with centred_ns() in its formula
# evaluates the basis at new data with the knots and centring of the fit.
#' @exportS3Method stats::makepredictcall
makepredictcall.centred_ns <- function(var, call) {
  # A basis stored as a column of the data is used as it is
  if (!is.call(call)) return(call)
  if (as.character(call)[1L] != "centred_ns" &&
      !identical(eval(call[[1L]]), centred_ns)) {
    return(call)
  }
  at <- attributes(var)[c("knots", "Boundary.knots", "intercept", "centre")]
  out <- call[1L:2L]
  out[names(at)] <- at
  out
}
