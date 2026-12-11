# Participant-level variable in interactions, Smith covariates, families of
# several terms per model, sequential stopping, centred_ns(), Monte Carlo
# error of bootstrap limits, and size of the objects sent to workers.

make_lcr_data <- function(n_part = 14, seed = 1) {
  set.seed(seed)
  d <- sim_blocks("within", n_participants = n_part, n_trials = 6,
                  n_time = 12, effect_condition = 0.3, seed = seed)
  ids <- sort(unique(as.character(d$participant)))
  age <- stats::rnorm(n_part)
  bio <- 0.6 * age + stats::rnorm(n_part, sd = 0.8)
  idx <- match(as.character(d$participant), ids)
  d$age <- age[idx]
  d$bio <- bio[idx]
  d$cond <- ifelse(d$condition == "B", 0.5, -0.5)
  d$y2 <- d$y + stats::rnorm(nrow(d))
  d
}

test_that("a participant-level variable is relabelled to test its interaction", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m <- lme4::lmer(y ~ cond * bio + (1 | participant), data = d)
  res <- perm_test(m, "cond:bio", unit = "participant", exchange = exch_free(),
                   method = "relabel", B = 19, seed = 1)
  expect_equal(res$method, "relabel")
  expect_equal(res$variable, "bio")
  expect_equal(res$statistic,
               unname(lme4::fixef(m)["cond:bio"] /
                        sqrt(diag(as.matrix(stats::vcov(m))))["cond:bio"]))
  # Each permuted statistic is the refit with permuted participant values
  draws <- with_seed(1, {
    eng <- build_engine(m, d, "cond:bio",
                        resolve_test(m, d, "cond:bio", NULL, "relabel",
                                     unit = "participant"),
                        "participant", exch_free())
    eng$draw(19)
  })
  nd <- eng$make_data(draws, 3)
  expect_equal(nrow(unique(nd[c("participant", "bio")])),
               length(unique(d$participant)))
  m3 <- stats::update(m, data = nd)
  expect_equal(res$null[3], unname(coef_stats(m3, "cond:bio")), tolerance = 1e-5)
})

test_that("relabelling a term with several coefficients gives a chi-square", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  d$Bt <- centred_ns(d$time, 3)
  m <- lme4::lmer(y ~ cond * Bt * bio + (1 | participant), data = d)
  res <- perm_test(m, "Bt:bio", unit = "participant", exchange = exch_free(),
                   method = "relabel", B = 9, seed = 1)
  expect_equal(res$stat_type, "chi2")
  expect_equal(res$df, 3)
  # Lower-order term with centred partners
  res2 <- perm_test(m, "bio", unit = "participant", exchange = exch_free(),
                    method = "relabel", B = 9, seed = 1)
  expect_equal(res2$variable, "bio")
})

test_that("an ambiguous relabelled variable must be named", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m <- lme4::lmer(y ~ age * bio + (1 | participant), data = d)
  expect_error(perm_test(m, "age:bio", unit = "participant",
                         exchange = exch_free(), method = "relabel", B = 9),
               "variable")
  res <- perm_test(m, "age:bio", unit = "participant", exchange = exch_free(),
                   method = "relabel", variable = "bio", B = 9, seed = 1)
  expect_equal(res$variable, "bio")
  expect_error(perm_test(m, "age:bio", unit = "participant",
                         exchange = exch_free(), method = "relabel",
                         variable = "cond", B = 9), "not a variable")
})

test_that("the default method is unchanged for interactions", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m <- lme4::lmer(y ~ cond * bio + (1 | participant), data = d)
  t1 <- resolve_test(m, d, "cond:bio", NULL, "auto", unit = "participant")
  expect_equal(t1$method, "freedman-lane")
  t2 <- resolve_test(m, d, "cond:bio", NULL, "auto", variable = "bio",
                     unit = "participant")
  expect_equal(t2$method, "relabel")
})

test_that("Smith procedure orthogonalises the variable to the covariates", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m <- lme4::lmer(y ~ cond * bio + cond * age + (1 | participant), data = d)
  adj <- smith_adjust(m, d, "bio", ~ age, "participant")
  first <- !duplicated(d$participant)
  expect_lt(abs(stats::cor(adj$data$bio[first], d$age[first])), 1e-10)
  expect_equal(mean(adj$data$bio[first]), 0, tolerance = 1e-12)
  # Same interactions for the covariate: identical statistic
  res <- perm_test(m, "cond:bio", unit = "participant", exchange = exch_free(),
                   covariates = ~ age, B = 9, seed = 1)
  expect_equal(res$method, "relabel")
  expect_equal(res$statistic, unname(coef_stats(m, "cond:bio")),
               tolerance = 1e-5)
  expect_equal(res$covariates, ~ age)
})

test_that("Smith procedure checks its inputs", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m <- lme4::lmer(y ~ cond * bio + (1 | participant), data = d)
  expect_error(perm_test(m, "cond:bio", unit = "participant",
                         exchange = exch_free(), covariates = ~ age, B = 9),
               "not in the fixed effects")
  expect_error(perm_test(m, "cond:bio", unit = "participant",
                         exchange = exch_free(), method = "freedman-lane",
                         covariates = ~ age, B = 9), "relabel")
  m2 <- lme4::lmer(y ~ cond * bio + age + (1 | participant), data = d)
  expect_message(perm_test(m2, "cond:bio", unit = "participant",
                           exchange = exch_free(), method = "relabel", B = 9,
                           seed = 1), "correlated")
})

test_that("several terms of one model share one refit in perm_maxt", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m1 <- lme4::lmer(y ~ cond * bio + (1 | participant), data = d)
  m2 <- lme4::lmer(y2 ~ cond * bio + (1 | participant), data = d)
  joint <- perm_maxt(a = perm_spec(m1, c("bio", "cond:bio")),
                     b = perm_spec(m2, c("bio", "cond:bio")),
                     unit = "participant", exchange = exch_free(),
                     method = "relabel", B = 19, seed = 4)
  sep <- perm_maxt(a1 = perm_spec(m1, "bio"), a2 = perm_spec(m1, "cond:bio"),
                   b1 = perm_spec(m2, "bio"), b2 = perm_spec(m2, "cond:bio"),
                   unit = "participant", exchange = exch_free(),
                   method = "relabel", B = 19, seed = 4)
  expect_equal(unname(joint$null), unname(sep$null))
  expect_equal(joint$results$test, c("a/bio", "a/cond:bio", "b/bio",
                                     "b/cond:bio"))
  expect_equal(joint$results$p.adjusted, sep$results$p.adjusted)
  expect_equal(joint$variable, "bio")
})

test_that("min-p combines statistics on different scales with relabelling", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  d$Bt <- centred_ns(d$time, 3)
  m1 <- lme4::lmer(y ~ cond * Bt * bio + (1 | participant), data = d)
  m2 <- lme4::lmer(y2 ~ cond * bio + (1 | participant), data = d)
  res <- perm_maxt(curve = perm_spec(m1, c("cond:bio", "cond:Bt:bio")),
                   peak = perm_spec(m2, "cond:bio"),
                   unit = "participant", exchange = exch_free(),
                   method = "relabel", B = 19, seed = 1)
  expect_equal(res$combine, "min-p")
  expect_equal(res$results$stat, c("|t|", "chi2(3)", "|t|"))
  expect_true(all(res$results$p.adjusted >= res$results$p.value))
})

test_that("tests outside the family share permutations but are not adjusted", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m1 <- lme4::lmer(y ~ cond * bio + (1 | participant), data = d)
  m2 <- lme4::lmer(y2 ~ cond * bio + (1 | participant), data = d)
  res <- perm_maxt(a = perm_spec(m1, "cond:bio"),
                   b = perm_spec(m1, "bio"),
                   c = perm_spec(m2, "cond:bio", family = FALSE),
                   unit = "participant", exchange = exch_free(),
                   method = "relabel", B = 19, seed = 1)
  expect_equal(res$results$in_family, c(TRUE, TRUE, FALSE))
  expect_true(is.na(res$results$p.adjusted[3]))
  expect_false(is.na(res$results$p.value[3]))
})

test_that("Smith covariates work in perm_maxt", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m1 <- lme4::lmer(y ~ cond * bio + cond * age + (1 | participant), data = d)
  m2 <- lme4::lmer(y2 ~ cond * bio + cond * age + (1 | participant),
                   data = d)
  res <- perm_maxt(a = perm_spec(m1, "cond:bio", covariates = ~ age),
                   b = perm_spec(m2, "cond:bio", covariates = ~ age),
                   unit = "participant", exchange = exch_free(),
                   method = "relabel", B = 19, seed = 1)
  expect_equal(nrow(res$results), 2)
  expect_equal(res$B_used, 19)
})

test_that("sequential stopping gives the Besag-Clifford p-value", {
  d <- sim_blocks("within", level = "trial", n_participants = 10,
                  n_trials = 8, effect_condition = 0, seed = 3)
  m <- lm(y ~ condition + participant, data = d)
  full <- perm_test(m, "condition", unit = "trial",
                    exchange = exch_within("participant"), B = 499, seed = 2)
  seq_res <- perm_test(m, "condition", unit = "trial",
                       exchange = exch_within("participant"), B = 499,
                       seed = 2, sequential = 5)
  # Same permutations, in the same order, up to the stopping point
  n <- length(seq_res$null)
  expect_equal(seq_res$null, full$null[seq_len(n)])
  if (seq_res$stopped_early) {
    expect_equal(sum(abs(seq_res$null) >= abs(seq_res$statistic) - 1e-8), 5)
    expect_equal(seq_res$p.value, 5 / n)
    expect_lt(n, 499)
  }
  # Strong effect: no early stop, usual p-value
  d2 <- sim_blocks("within", level = "trial", n_participants = 10,
                   n_trials = 8, effect_condition = 2, seed = 3)
  m2 <- lm(y ~ condition + participant, data = d2)
  s2 <- perm_test(m2, "condition", unit = "trial",
                  exchange = exch_within("participant"), B = 199, seed = 2,
                  sequential = 10)
  expect_false(s2$stopped_early)
  expect_equal(length(s2$null), 199)
  expect_error(perm_test(m2, "condition", unit = "trial",
                         exchange = exch_within("participant"), B = 9,
                         sequential = 0), "sequential")
})

test_that("centred_ns() is centred and predicts with the same basis", {
  x <- seq(0, 2, length.out = 41)
  b <- centred_ns(x, df = 4)
  expect_equal(unname(colMeans(b)), rep(0, 4), tolerance = 1e-12)
  expect_s3_class(b, "centred_ns")
  expect_equal(unclass(predict(b, x))[, 1:4], unclass(b)[, 1:4],
               ignore_attr = TRUE)
  raw <- splines::ns(x, df = 4)
  expect_equal(unclass(b)[, 1:4], sweep(unclass(raw)[, 1:4], 2,
                                        colMeans(raw[, 1:4])),
               ignore_attr = TRUE)
  expect_error(centred_ns("a"), "numeric")
})

test_that("centred_ns() in a formula allows lower-order tests and prediction", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m <- lme4::lmer(y ~ cond * centred_ns(time, 3) + (1 | participant),
                  data = d)
  res <- perm_test(m, "cond", unit = "trial",
                   exchange = exch_signflip("participant"), B = 9, seed = 1)
  expect_equal(res$method, "freedman-lane")
  nd <- d[1:5, ]
  expect_equal(unname(stats::predict(m, newdata = nd, re.form = NA)),
               unname(stats::predict(m, re.form = NA)[1:5]))
  expect_true("lmmresample" %in% refit_packages(m))
})

test_that("the error for lower-order terms suggests centred_ns()", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  m <- lme4::lmer(y ~ cond * splines::ns(time, 3) + (1 | participant),
                  data = d)
  expect_error(perm_test(m, "cond", unit = "trial",
                         exchange = exch_signflip("participant"), B = 9),
               "centred_ns")
})

test_that("boot_ci reports the Monte Carlo error of the limits", {
  d <- sim_blocks("within", level = "trial", n_participants = 12,
                  n_trials = 8, effect_condition = 0.5, seed = 1)
  m <- lm(y ~ condition + participant, data = d)
  bt <- boot_ci(m, cluster = "participant", terms = "conditionB", B = 199,
                seed = 1)
  expect_true(all(c("mc.se.low", "mc.se.high", "relative") %in%
                    names(bt$mc_error)))
  expect_true(all(bt$mc_error$relative > 0 & bt$mc_error$relative < 0.5))
  expect_output(print(bt), "Monte Carlo error")
  expect_error(boot_ci(m, cluster = "participant", ci = "bca", mc_tol = 0.05,
                       B = 99), "BCa")
})

test_that("mc_tol stops the bootstrap early with the same replicates", {
  d <- sim_blocks("within", level = "trial", n_participants = 12,
                  n_trials = 8, effect_condition = 0.5, seed = 1)
  m <- lm(y ~ condition + participant, data = d)
  full <- boot_ci(m, cluster = "participant", terms = "conditionB", B = 3000,
                  seed = 1)
  ad <- boot_ci(m, cluster = "participant", terms = "conditionB", B = 3000,
                seed = 1, mc_tol = 0.05)
  expect_true(ad$B_run %in% c(1000, 1500, 2000, 2500, 3000))
  expect_equal(ad$boot, full$boot[seq_len(ad$B_run), , drop = FALSE])
  expect_lt(ad$B_run, 3000)
})

test_that("objects sent to parallel workers do not carry the fitted model", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data(n_part = 20)
  fit_in_frame <- function(dd) {
    junk <- stats::rnorm(2e6)  # 16 MB that must not reach the workers
    lme4::lmer(y ~ cond * time + (1 | participant), data = dd)
  }
  m <- fit_in_frame(d)
  size <- function(x) length(serialize(x, NULL))
  # (with load_all(), functions carry source references of a few hundred KB)
  expect_lt(size(make_refitter(m)), 2e6)
  test <- resolve_test(m, d, "cond:time", NULL, "freedman-lane")
  eng <- build_engine(m, d, "cond:time", test, "trial",
                      exch_signflip("participant"))
  expect_lt(size(replicate_data(eng$make_data, matrix(1L, 2, 2))),
            2e6 + 3 * size(d))
})

test_that("a factor main effect with several levels can be relabelled", {
  skip_if_not_installed("lme4")
  d <- make_lcr_data()
  ids <- sort(unique(as.character(d$participant)))
  d$grp3 <- c("A", "B", "C")[(match(as.character(d$participant), ids) %% 3) + 1]
  m <- lme4::lmer(y ~ grp3 + cond + (1 | participant), data = d)
  res <- perm_test(m, "grp3", unit = "participant", exchange = exch_free(),
                   method = "relabel", B = 9, seed = 1)
  expect_equal(res$stat_type, "chi2")
  expect_equal(res$df, 2)
})
