#' Simulate block-structured repeated measurements
#'
#' Generates data with a known effect structure in which densely sampled
#' series (e.g. pupil size over time) are recorded in trials nested within
#' participants, optionally in several sessions per participant. The data can be returned at three levels of aggregation: the
#' full time series, one row per trial, or one row per participant (and
#' condition). Used in examples, tests and vignettes, and useful for power
#' analysis and for checking an analysis pipeline before applying it to real
#' data.
#'
#' @section Generative model:
#' For participant \eqn{i}, trial \eqn{j} and sample \eqn{t},
#' \deqn{y_{ijt} = s(t) + w(t) (\beta_c c_{ij} + \beta_{cg} c_{ij} g_i
#'   + b_{1i} c_{ij}) + \beta_g g_i + b_{0i} + u_{ij} + e_{ijt},}
#' where \eqn{s(t)} is a smooth response curve common to all trials,
#' \eqn{c_{ij}} and \eqn{g_i} are 0/1 indicators for the second level of
#' `condition` and `group`, \eqn{b_{0i} \sim N(0, \sigma_p^2)} and
#' \eqn{b_{1i} \sim N(0, \sigma_s^2)} are participant random intercepts and
#' condition slopes, \eqn{u_{ij}} is a trial random intercept with standard
#' deviation \eqn{\sigma_t} (optionally following an AR(1) process across
#' consecutive trials, `ar1_trials`), and \eqn{e_{ijt}} follows a stationary
#' AR(1) process within each trial with coefficient `ar1` and marginal
#' standard deviation `sd_residual`. The weight \eqn{w(t)} is 1 at all times
#' by default; with `effect_onset > 0` it rises smoothly from 0 to 1 around
#' the onset, so condition effects appear only later in the trial.
#'
#' With `n_sessions > 1`, each participant completes `n_trials` trials in
#' each of `n_sessions` sessions, and a session random intercept
#' \eqn{v_{ik} \sim N(0, \sigma_v^2)} (`sd_session`) is added to every
#' trial of session \eqn{k}; trial intercepts with `ar1_trials` restart at
#' the beginning of each session. With `sd_group > 0`, the group effect
#' varies between participants of the second group: \eqn{\beta_g} is
#' replaced by \eqn{\beta_g + d_i}, with \eqn{d_i \sim N(0, \sigma_g^2)},
#' to simulate heterogeneous treatment effects in between-group designs.
#' With `effect_from_session = k`, all group-dependent effects
#' (`effect_group`, `sd_group` and `effect_interaction`) apply only from
#' session \eqn{k} onwards, so earlier sessions are baseline measurements
#' in which the groups differ only by chance (pre/post or longitudinal
#' trials, in which the effect of interest is the group-by-session
#' interaction).
#'
#' With the default constant weight, in a model containing `condition`
#' (and/or `group`) the corresponding fixed-effect coefficient estimates
#' `effect_condition` (and/or `effect_group`) directly.
#'
#' @param design Design of the study. `"within"`: every participant completes
#'   trials in both conditions. `"between"`: participants belong to one of two
#'   groups and there is no condition factor. `"mixed"`: both.
#' @param level Level of aggregation of the returned data. `"timeseries"`: one
#'   row per sample. `"trial"`: one row per trial, with the mean (`y`) and the
#'   maximum (`peak`) of each series. `"participant"`: trial-level values
#'   averaged within each participant (and session and condition, if
#'   present).
#' @param n_participants Number of participants. In `"between"` and `"mixed"`
#'   designs they are split as evenly as possible between the two groups.
#' @param n_sessions Number of sessions per participant. With more than one,
#'   the data gain a `session` column and `n_trials` is the number of trials
#'   per session.
#' @param n_trials Number of trials per participant (per session, with
#'   `n_sessions > 1`): a single number, or a
#'   vector with one value per participant to simulate participants with
#'   different numbers of trials (e.g. after trial rejection). In `"within"` and
#'   `"mixed"` designs, a proportion `prop_condition` of them is assigned to
#'   condition `"B"` in random order; with balanced conditions (the default)
#'   `n_trials` must be even.
#' @param n_time Number of samples per trial.
#' @param sampling_rate Sampling rate in Hz, used to express `time` in
#'   seconds.
#' @param effect_condition Difference between the second and first level of
#'   `condition` (`"B"` minus `"A"`).
#' @param effect_group Difference between the second and first level of
#'   `group` (`"treatment"` minus `"control"`).
#' @param effect_interaction Additional effect of condition `"B"` in group
#'   `"treatment"` (mixed designs only).
#' @param sd_participant Standard deviation of participant random intercepts.
#' @param sd_slope Standard deviation of participant random slopes for
#'   `condition`. Values greater than zero mean that participants differ in
#'   their condition effect.
#' @param sd_group Standard deviation, across participants of the second
#'   group, of their individual group effect (`"between"` and `"mixed"`
#'   designs). Values greater than zero give heterogeneous treatment effects
#'   with mean `effect_group`; e.g. a coefficient of variation of 1.2 is
#'   `sd_group = 1.2 * effect_group`.
#' @param effect_from_session First session in which the group-dependent
#'   effects (`effect_group`, `sd_group`, `effect_interaction`) are present.
#'   The default, 1, applies them in every session; e.g. 2 makes session 1 a
#'   baseline measurement taken before the intervention.
#' @param sd_session Standard deviation of session random intercepts within
#'   participants (used when `n_sessions > 1`).
#' @param sd_trial Standard deviation of trial random intercepts.
#' @param sd_residual Marginal standard deviation of the within-trial
#'   residuals.
#' @param ar1 Lag-1 autocorrelation of the within-trial residuals, in
#'   \eqn{[0, 1)}.
#' @param prop_condition Proportion of each participant's trials assigned to
#'   condition `"B"` (`"within"` and `"mixed"` designs). The default, 0.5,
#'   gives balanced conditions; e.g. 0.2 mimics an oddball design with 20%
#'   targets. The number of `"B"` trials is rounded to the nearest integer and
#'   kept between 1 and `n_trials - 1`.
#' @param effect_onset Time (in seconds from trial onset) at which condition
#'   effects (`effect_condition`, `effect_interaction` and the random slopes)
#'   appear. The default, 0, gives effects that are constant over the trial;
#'   positive values give a time-varying effect, as in pupil responses that
#'   diverge only some hundreds of milliseconds after the stimulus.
#' @param ar1_trials Correlation between the random intercepts of consecutive
#'   trials of the same participant (and session), in \eqn{[0, 1)}, to simulate dependence
#'   between trials (e.g. slow drifts or carry-over).
#' @param residual_df Degrees of freedom of a Student t distribution for the
#'   innovations of the within-trial residuals. `Inf` (the default) gives
#'   normal residuals; small values (e.g. 4 or 5) give heavy-tailed
#'   residuals. Residuals are rescaled so that their marginal standard
#'   deviation is `sd_residual`.
#' @param seed Optional integer seed. If supplied, the simulation is
#'   reproducible and the global random number generator state is left
#'   unchanged.
#'
#' @return A data frame. Columns depend on `design` and `level`:
#'   * `participant`: participant identifier (factor).
#'   * `group`: `"control"` or `"treatment"` (`"between"` and `"mixed"`).
#'   * `session`: `"s1"`, `"s2"`, ... (only with `n_sessions > 1`).
#'   * `trial`: unique trial identifier (factor; `"timeseries"` and
#'     `"trial"` levels).
#'   * `trial_index`: position of the trial within the participant's session.
#'   * `condition`: `"A"` or `"B"` (`"within"` and `"mixed"`).
#'   * `time`: time from trial onset in seconds (`"timeseries"` level).
#'   * `y`: the signal (`"timeseries"`) or its mean over the trial.
#'   * `peak`: maximum of the series within the trial (`"trial"` and
#'     `"participant"` levels).
#'
#'   The simulation parameters are stored in the attribute `"params"`.
#'
#' @examples
#' # Full time series, within-participant design
#' d <- sim_blocks("within", n_participants = 10, n_trials = 20,
#'                 effect_condition = 0.3, seed = 1)
#' head(d)
#'
#' # One row per trial
#' d_trial <- sim_blocks("within", level = "trial", seed = 1)
#'
#' # One row per participant, between-group design
#' d_part <- sim_blocks("between", level = "participant",
#'                      effect_group = 0.5, seed = 1)
#' aggregate(y ~ group, data = d_part, FUN = mean)
#'
#' # Three sessions per participant and heterogeneous group effects
#' d_sess <- sim_blocks("between", level = "trial", n_participants = 20,
#'                      n_sessions = 3, n_trials = 10, sd_session = 0.5,
#'                      effect_group = 0.4, sd_group = 0.5, seed = 1)
#' head(d_sess)
#'
#' # Pre/post trial: session 1 is a baseline before the intervention
#' d_pp <- sim_blocks("between", level = "participant", n_participants = 40,
#'                    n_sessions = 2, n_trials = 10, sd_session = 0.5,
#'                    effect_group = 0.5, effect_from_session = 2, seed = 1)
#' aggregate(y ~ group + session, data = d_pp, FUN = mean)
#' @export
sim_blocks <- function(design = c("within", "between", "mixed"),
                       level = c("timeseries", "trial", "participant"),
                       n_participants = 30,
                       n_trials = 40,
                       n_sessions = 1,
                       n_time = 100,
                       sampling_rate = 50,
                       effect_condition = 0,
                       effect_group = 0,
                       effect_interaction = 0,
                       sd_participant = 1,
                       sd_slope = 0,
                       sd_group = 0,
                       sd_session = 0,
                       effect_from_session = 1,
                       sd_trial = 0.5,
                       sd_residual = 1,
                       ar1 = 0.9,
                       prop_condition = 0.5,
                       effect_onset = 0,
                       ar1_trials = 0,
                       residual_df = Inf,
                       seed = NULL) {
  design <- match.arg(design)
  level <- match.arg(level)

  check_count(n_participants, "n_participants", min = 2)
  if (!is.numeric(n_trials) || anyNA(n_trials) ||
      any(n_trials != round(n_trials)) || any(n_trials < 1)) {
    cli::cli_abort("{.arg n_trials} must contain whole numbers of at least 1.")
  }
  if (length(n_trials) != 1 && length(n_trials) != n_participants) {
    cli::cli_abort(c(
      "{.arg n_trials} must have length 1 or {.arg n_participants}
       ({n_participants}).",
      "x" = "It has length {length(n_trials)}."
    ))
  }
  check_count(n_sessions, "n_sessions", min = 1)
  check_count(n_time, "n_time", min = 1)
  check_count(effect_from_session, "effect_from_session", min = 1)
  if (effect_from_session > n_sessions) {
    cli::cli_abort(
      "{.arg effect_from_session} ({effect_from_session}) cannot be larger
       than {.arg n_sessions} ({n_sessions})."
    )
  }
  check_number(sampling_rate, "sampling_rate", min = 0, min_inclusive = FALSE)
  check_number(effect_condition, "effect_condition")
  check_number(effect_group, "effect_group")
  check_number(effect_interaction, "effect_interaction")
  check_number(sd_participant, "sd_participant", min = 0)
  check_number(sd_slope, "sd_slope", min = 0)
  check_number(sd_group, "sd_group", min = 0)
  check_number(sd_session, "sd_session", min = 0)
  check_number(sd_trial, "sd_trial", min = 0)
  check_number(sd_residual, "sd_residual", min = 0)
  check_number(ar1, "ar1", min = 0)
  if (ar1 >= 1) {
    cli::cli_abort("{.arg ar1} must be smaller than 1, not {ar1}.")
  }
  check_number(effect_onset, "effect_onset", min = 0)
  check_number(ar1_trials, "ar1_trials", min = 0)
  if (ar1_trials >= 1) {
    cli::cli_abort("{.arg ar1_trials} must be smaller than 1.")
  }
  check_number(prop_condition, "prop_condition", min = 0, max = 1,
               min_inclusive = FALSE)
  if (prop_condition >= 1) {
    cli::cli_abort("{.arg prop_condition} must be smaller than 1.")
  }
  if (!is.numeric(residual_df) || length(residual_df) != 1 ||
      is.na(residual_df) || residual_df <= 2) {
    cli::cli_abort("{.arg residual_df} must be a single number greater than 2
                    (use {.code Inf} for normal residuals).")
  }

  has_condition <- design %in% c("within", "mixed")
  has_group <- design %in% c("between", "mixed")

  if (has_condition && any(n_trials < 2)) {
    cli::cli_abort(
      "{.arg n_trials} must be at least 2 in a {.val {design}} design."
    )
  }
  if (has_condition && prop_condition == 0.5 && any(n_trials %% 2 != 0)) {
    cli::cli_abort(c(
      "{.arg n_trials} must be even in a {.val {design}} design with balanced
       conditions.",
      "i" = "Half of the trials are assigned to each condition."
    ))
  }
  if (!has_condition && (effect_condition != 0 || sd_slope != 0)) {
    cli::cli_warn(
      "{.arg effect_condition} and {.arg sd_slope} are ignored in a
       {.val between} design, which has no condition factor."
    )
  }
  if (!has_group && (effect_group != 0 || sd_group != 0)) {
    cli::cli_warn(
      "{.arg effect_group} and {.arg sd_group} are ignored in a {.val within}
       design, which has no group factor."
    )
  }
  if (n_sessions == 1 && sd_session != 0) {
    cli::cli_warn(
      "{.arg sd_session} is ignored with a single session
       ({.code n_sessions = 1})."
    )
  }
  if (design != "mixed" && effect_interaction != 0) {
    cli::cli_warn(
      "{.arg effect_interaction} is only used in a {.val mixed} design."
    )
  }

  params <- list(
    design = design, level = level, n_participants = n_participants,
    n_trials = n_trials, n_sessions = n_sessions, n_time = n_time, sampling_rate = sampling_rate,
    effect_condition = effect_condition, effect_group = effect_group,
    effect_interaction = effect_interaction, sd_participant = sd_participant,
    sd_slope = sd_slope, sd_group = sd_group, sd_session = sd_session,
    effect_from_session = effect_from_session,
    sd_trial = sd_trial, sd_residual = sd_residual,
    ar1 = ar1, prop_condition = prop_condition, effect_onset = effect_onset,
    ar1_trials = ar1_trials, residual_df = residual_df,
    seed = seed
  )

  data <- with_seed(seed, simulate_series(params, has_condition, has_group))
  data <- aggregate_level(data, level, has_condition, has_group)
  rownames(data) <- NULL
  attr(data, "params") <- params
  data
}

# Generate the full time series -------------------------------------------

simulate_series <- function(p, has_condition, has_group) {
  n_p <- p$n_participants
  n_s <- p$n_sessions
  k <- rep_len(p$n_trials, n_p)
  # Blocks of consecutive trials: one per participant and session
  kb <- rep(k, each = n_s)
  n_tr <- sum(kb)
  n_t <- p$n_time

  pid_width <- nchar(n_p)
  tid_width <- nchar(max(k))
  participant <- sprintf(paste0("p%0", pid_width, "d"), seq_len(n_p))
  session_labels <- sprintf(paste0("s%0", nchar(n_s), "d"), seq_len(n_s))

  # Participant-level quantities
  group01 <- if (has_group) sample(rep_len(0:1, n_p)) else rep(0L, n_p)
  b0 <- stats::rnorm(n_p, 0, p$sd_participant)
  b1 <- if (has_condition) stats::rnorm(n_p, 0, p$sd_slope) else rep(0, n_p)

  # Trial-level quantities
  trial_p <- rep(seq_len(n_p), times = k * n_s)
  trial_s <- rep(rep(seq_len(n_s), times = n_p), times = kb)
  trial_index <- sequence(kb)
  cond01 <- if (has_condition) {
    unlist(lapply(kb, function(n_k) {
      n_b <- min(max(round(n_k * p$prop_condition), 1), n_k - 1)
      sample(rep(0:1, c(n_k - n_b, n_b)))
    }))
  } else {
    rep(0L, n_tr)
  }
  u <- trial_intercepts(kb, p$sd_trial, p$ar1_trials)

  # Group-dependent effects are present only from effect_from_session on
  treated <- group01[trial_p] * (trial_s >= p$effect_from_session)
  trial_mean <- p$effect_group * treated + b0[trial_p] + u
  trial_effect <- p$effect_condition * cond01 +
    p$effect_interaction * cond01 * treated +
    b1[trial_p] * cond01

  # Within-trial series: common response curve + AR(1) residuals
  time <- (seq_len(n_t) - 1) / p$sampling_rate
  curve <- response_curve(n_t)
  weight <- effect_weight(time, p$effect_onset)
  resid <- ar1_matrix(n_t, n_tr, p$ar1, p$sd_residual, p$residual_df)

  # Drawn last, so that the other components are the same as without them
  # for a given seed
  if (n_s > 1 && p$sd_session > 0) {
    v <- stats::rnorm(n_p * n_s, 0, p$sd_session)
    trial_mean <- trial_mean + v[(trial_p - 1) * n_s + trial_s]
  }
  if (has_group && p$sd_group > 0) {
    d <- stats::rnorm(n_p, 0, p$sd_group)
    trial_mean <- trial_mean + d[trial_p] * treated
  }

  y <- as.vector(resid) + rep(curve, times = n_tr) +
    rep(trial_mean, each = n_t) +
    rep(trial_effect, each = n_t) * rep(weight, times = n_tr)

  row_trial <- rep(seq_len(n_tr), each = n_t)
  out <- data.frame(
    participant = factor(participant[trial_p[row_trial]], levels = participant),
    trial = factor(trial_ids(participant[trial_p],
                             if (n_s > 1) session_labels[trial_s],
                             trial_index, tid_width)[row_trial]),
    trial_index = trial_index[row_trial],
    time = rep(time, times = n_tr),
    y = y
  )
  if (has_group) {
    out$group <- factor(c("control", "treatment")[group01[trial_p[row_trial]] + 1],
                        levels = c("control", "treatment"))
  }
  if (n_s > 1) {
    out$session <- factor(session_labels[trial_s[row_trial]],
                          levels = session_labels)
  }
  if (has_condition) {
    out$condition <- factor(c("A", "B")[cond01[row_trial] + 1],
                            levels = c("A", "B"))
  }
  out$trial <- factor(out$trial, levels = unique(out$trial))
  order_columns(out)
}

trial_ids <- function(participant, session, index, width) {
  prefix <- if (is.null(session)) participant else
    paste(participant, session, sep = "_")
  sprintf(paste0("%s_t%0", width, "d"), prefix, index)
}

# Trial random intercepts, optionally AR(1) across consecutive trials of the
# same participant (stationary, marginal sd `sd`).
trial_intercepts <- function(k, sd, phi) {
  z <- stats::rnorm(sum(k))
  if (phi > 0) {
    innov <- sqrt(1 - phi^2)
    is_start <- seq_along(z) %in% cumsum(c(1, k[-length(k)]))
    for (i in seq_along(z)[!is_start]) {
      z[i] <- phi * z[i - 1] + innov * z[i]
    }
  }
  sd * z
}

# Weight of condition effects over time: 1 everywhere, or a smooth logistic
# rise centred at `onset` seconds.
effect_weight <- function(time, onset) {
  if (onset <= 0) return(rep(1, length(time)))
  span <- max(time) - min(time)
  scale <- if (span > 0) span / 20 else 1
  stats::plogis((time - onset) / scale)
}

# Smooth, pupil-like response normalised to a peak of 1 (Erlang kernel).
response_curve <- function(n_t) {
  x <- seq(0, 1, length.out = n_t)
  shape <- x^3 * exp(-6 * x)
  if (max(shape) > 0) shape / max(shape) else shape
}

# Matrix (n_t x n_series) of stationary AR(1) series with marginal sd `sd`.
# Innovations are standard normal, or Student t rescaled to unit variance.
ar1_matrix <- function(n_t, n_series, phi, sd, df = Inf) {
  z <- if (is.finite(df)) {
    stats::rt(n_t * n_series, df) * sqrt((df - 2) / df)
  } else {
    stats::rnorm(n_t * n_series)
  }
  z <- matrix(z, nrow = n_t)
  e <- z
  e[1, ] <- z[1, ]
  if (n_t > 1 && phi > 0) {
    innov <- sqrt(1 - phi^2)
    for (t in 2:n_t) e[t, ] <- phi * e[t - 1, ] + innov * z[t, ]
  }
  sd * e
}

# Aggregation -------------------------------------------------------------

aggregate_level <- function(data, level, has_condition, has_group) {
  if (level == "timeseries") return(data)

  has_session <- "session" %in% names(data)
  keys <- c("participant", if (has_group) "group",
            if (has_session) "session", "trial", "trial_index",
            if (has_condition) "condition")
  trial_id <- data$trial
  first <- !duplicated(trial_id)
  trials <- data[first, keys, drop = FALSE]
  trials$y <- as.vector(tapply(data$y, trial_id, mean))[as.integer(trials$trial)]
  trials$peak <- as.vector(tapply(data$y, trial_id, max))[as.integer(trials$trial)]
  if (level == "trial") return(trials)

  by <- c("participant", if (has_group) "group", if (has_session) "session",
          if (has_condition) "condition")
  agg <- stats::aggregate(trials[c("y", "peak")], by = trials[by], FUN = mean)
  agg[do.call(order, unname(as.list(agg[by]))), , drop = FALSE]
}

order_columns <- function(data) {
  first <- c("participant", "group", "session", "trial", "trial_index", "condition",
             "time", "y", "peak")
  data[c(intersect(first, names(data)), setdiff(names(data), first))]
}
