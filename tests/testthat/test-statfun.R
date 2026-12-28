# Custom statistics (statfun) in perm_test() and perm_maxt()

coef_t <- function(fit) {
  b <- lme4::fixef(fit)
  se <- sqrt(diag(as.matrix(stats::vcov(fit))))
  unname(b["conditionB:time"] / se["conditionB:time"])
}

# Condition effect on the predicted values in the second half of the trial
late_effect <- function(fit) {
  d <- stats::model.frame(fit)
  pred <- stats::predict(fit, re.form = NA)
  late <- d$time >= stats::median(d$time)
  mean(pred[late & d$condition == "B"]) - mean(pred[late & d$condition == "A"])
}

broken <- function(fit) stop("not available")

ts_data <- function() {
  sim_blocks("within", "timeseries", n_participants = 6, n_trials = 4,
             n_time = 8, effect_condition = 0.6, effect_onset = 0.4, seed = 3)
}

test_that("a statfun returning the Wald t reproduces the default test", {
  skip_if_not_installed("lme4")
  d <- ts_data()
  m <- lme4::lmer(y ~ condition * time + (1 | participant), data = d)
  ex <- exch_signflip("participant")
  a <- perm_test(m, "condition:time", "trial", ex, B = 19, seed = 4)
  b <- perm_test(m, "condition:time", "trial", ex, B = 19, seed = 4,
                 statfun = coef_t)
  expect_equal(b$null, a$null, tolerance = 1e-8)
  expect_equal(b$p.value, a$p.value)
  expect_equal(b$stat_type, "custom")
  expect_equal(b$stat_label, "coef_t")
  expect_equal(b$coef, "coef_t")
  expect_output(print(b), "custom statistic `coef_t`")
})

test_that("statfun works on predictions with relabelling", {
  skip_if_not_installed("lme4")
  d <- sim_blocks("between", "timeseries", n_participants = 10, n_trials = 3,
                  n_time = 6, effect_group = 0.5, seed = 5)
  m <- lme4::lmer(y ~ group * time + (1 | participant), data = d)
  late_group <- function(fit) {
    p <- stats::predict(fit, re.form = NA)
    g <- stats::model.frame(fit)$group
    mean(p[g == "treatment"]) - mean(p[g == "control"])
  }
  r <- perm_test(m, "group:time", "participant", exch_free(),
                 method = "relabel", B = 19, seed = 1, statfun = late_group)
  expect_true(is.finite(r$statistic))
  expect_equal(r$B_used, 19)
  # Relabelled refits carry the relabelled data
  expect_false(all(r$null == r$statistic))
})

test_that("a failing statfun is reported", {
  skip_if_not_installed("lme4")
  d <- ts_data()
  m <- lme4::lmer(y ~ condition * time + (1 | participant), data = d)
  expect_error(perm_test(m, "condition:time", "trial",
                         exch_signflip("participant"), B = 9, statfun = broken),
               "statfun")
  expect_error(perm_test(m, "condition:time", "trial",
                         exch_signflip("participant"), B = 9, coef = "x",
                         statfun = coef_t), "cannot be used together")
})

test_that("perm_maxt mixes Wald and custom statistics", {
  skip_if_not_installed("lme4")
  d <- ts_data()
  m <- lme4::lmer(y ~ condition * time + (1 | participant), data = d)
  ex <- exch_signflip("participant")
  plain <- perm_test(m, "condition:time", "trial", ex, B = 19, seed = 5)
  res <- perm_maxt(
    wald = perm_spec(m, "condition:time"),
    same_t = perm_spec(m, "condition:time", statfun = coef_t),
    late = perm_spec(m, "condition:time", statfun = late_effect),
    unit = "trial", exchange = ex, B = 19, seed = 5
  )
  expect_equal(res$combine, "min-p")
  expect_equal(unname(res$null[, "same_t"]), unname(res$null[, "wald"]),
               tolerance = 1e-8)
  expect_equal(unname(res$null[, "wald"]), abs(plain$null))
  tab <- res$results
  expect_equal(tab$stat[tab$test == "same_t"], "|coef_t|")
  expect_equal(tab$coef[tab$test == "late"], "late_effect")
  expect_equal(tab$p.value[1], tab$p.value[2])
  expect_error(perm_maxt(wald = perm_spec(m, "condition:time"),
                         late = perm_spec(m, "condition:time",
                                          statfun = late_effect),
                         unit = "trial", exchange = ex, B = 9,
                         combine = "max-t"), "custom statistic")
})

test_that("perm_spec validates statfun", {
  skip_if_not_installed("lme4")
  d <- ts_data()
  m <- lme4::lmer(y ~ condition * time + (1 | participant), data = d)
  expect_error(perm_spec(m, c("condition", "condition:time"),
                         statfun = coef_t), "single term")
  expect_error(perm_spec(m, "condition:time", statfun = 3), "function")
  expect_error(perm_spec(m, "condition:time", coef = "x", statfun = coef_t),
               "cannot be used together")
  expect_equal(perm_spec(m, "condition:time", statfun = function(f) 1)$statfun_name,
               "statfun")
})

# boot_ci() ------------------------------------------------------------------

boot_data <- function() {
  sim_blocks("within", level = "trial", n_participants = 10, n_trials = 6,
             effect_condition = 0.5, seed = 8)
}
cond_b <- function(fit) unname(lme4::fixef(fit)["conditionB"])
two_values <- function(fit) {
  b <- unname(lme4::fixef(fit)["conditionB"])
  c(slope = b, double = 2 * b)
}

test_that("a statfun returning a coefficient reproduces boot_ci", {
  skip_if_not_installed("lme4")
  m <- lme4::lmer(y ~ condition + (1 | participant), data = boot_data())
  for (rs in c("case", "wild")) {
    a <- boot_ci(m, "participant", resample = rs, terms = "conditionB",
                 B = 29, seed = 3)
    b <- boot_ci(m, "participant", resample = rs, B = 29, seed = 3,
                 statfun = cond_b)
    expect_equal(unname(b$boot[, 1]), unname(a$boot[, 1]), tolerance = 1e-8)
    expect_equal(b$intervals$term, "cond_b")
    expect_equal(b$intervals$conf.low, a$intervals$conf.low, tolerance = 1e-8)
    expect_equal(b$intervals$conf.high, a$intervals$conf.high,
                 tolerance = 1e-8)
  }
  expect_output(print(b), "Statistic")
})

test_that("statfun gives named intervals, also with BCa", {
  skip_if_not_installed("lme4")
  m <- lme4::lmer(y ~ condition + (1 | participant), data = boot_data())
  r <- boot_ci(m, "participant", ci = "bca", B = 29, seed = 1,
               statfun = two_values)
  expect_equal(r$intervals$term, c("slope", "double"))
  expect_equal(r$intervals$conf.low[2], 2 * r$intervals$conf.low[1],
               tolerance = 1e-8)
  expect_equal(ncol(r$jackknife), 2)
})

test_that("bootstrap refits carry their data", {
  skip_if_not_installed("lme4")
  m <- lme4::lmer(y ~ condition + (1 | participant), data = boot_data())
  n_cl <- function(fit) length(unique(stats::model.frame(fit)$participant))
  r <- boot_ci(m, "participant", ci = "percentile", B = 9, seed = 1,
               statfun = n_cl)
  expect_true(all(r$boot[, 1] == 10))
})

test_that("boot_ci validates statfun", {
  skip_if_not_installed("lme4")
  m <- lme4::lmer(y ~ condition + (1 | participant), data = boot_data())
  expect_error(boot_ci(m, "participant", terms = "conditionB",
                       statfun = cond_b, B = 5), "cannot be used together")
  expect_error(boot_ci(m, "participant", statfun = broken, B = 5),
               "failed on the fitted model")
})
