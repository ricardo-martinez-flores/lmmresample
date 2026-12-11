# Validation of the procedures added in lmmresample 0.2.0 that are not exact
# by construction (type I error under the null, 5% level):
#
#   A. Relabelling a participant-level variable (bio) to test its interaction
#      with a within-participant condition (cond:bio), when bio has a main
#      effect (the null of the interaction is true, the joint null is not).
#   B. Smith procedure: bio is correlated with a covariate (age, r ~ 0.6)
#      that has a main effect and an interaction with condition; bio has no
#      effect. Test cond:bio with and without covariates = ~ age.
#   C. As B with strong confounding: r ~ 0.85 between bio and age, and large
#      effects of age and condition x age.
#
# Usage: Rscript validation/validation_v020.R [n_sim] [B] [workers] [scenarios]
#
# Run: Rscript validation/validation_v020.R [n_sim] [B] [workers]
suppressPackageStartupMessages({
  library(lmmresample); library(lme4); library(future); library(future.apply)
})
a <- commandArgs(TRUE)
n_sim <- if (length(a) >= 1) as.integer(a[1]) else 500
B <- if (length(a) >= 2) as.integer(a[2]) else 199
workers <- if (length(a) >= 3) as.integer(a[3]) else 2
scenarios <- if (length(a) >= 4) strsplit(a[4], ",")[[1]] else c("A", "B", "C")
plan(multisession, workers = workers)

sim_data <- function(scenario, n_part = 24, n_trials = 16) {
  id <- rep(seq_len(n_part), each = n_trials)
  age <- rnorm(n_part)
  bio <- switch(scenario,
    A = rnorm(n_part),
    B = 0.6 * age + rnorm(n_part, sd = 0.8),
    C = 0.85 * age + rnorm(n_part, sd = 0.5))
  cond <- rep(c(-0.5, 0.5), length.out = n_part * n_trials)
  u0 <- rnorm(n_part, sd = 0.7); u1 <- rnorm(n_part, sd = 0.3)
  eff <- switch(scenario,
    A = 0.5 * bio[id],
    B = 0.5 * age[id] + 0.4 * cond * age[id],
    C = 1.0 * age[id] + 1.0 * cond * age[id])
  if (scenario == "C") u1 <- rnorm(n_part, sd = 0.1)  # A and B unchanged
  y <- 0.3 * cond + eff + u0[id] + u1[id] * cond + rnorm(length(id))
  data.frame(participant = factor(id), cond = cond, bio = bio[id],
             age = age[id], y = y)
}

one <- function(i, scenario) {
  set.seed(1000 * match(scenario, c("A", "B", "C")) + i)
  d <- sim_data(scenario)
  plan(sequential)
  if (scenario == "A") {
    m <- lmer(y ~ cond * bio + (1 + cond | participant), data = d)
    p <- suppressMessages(perm_test(m, "cond:bio", unit = "participant",
      exchange = exch_free(), method = "relabel", B = B, seed = i)$p.value)
    data.frame(scenario = "A: cond:bio, bio main effect present",
               method = "relabel", p = p)
  } else {
    m <- lmer(y ~ cond * bio + cond * age + (1 + cond | participant), data = d)
    p0 <- suppressMessages(perm_test(m, "cond:bio", unit = "participant",
      exchange = exch_free(), method = "relabel", B = B, seed = i)$p.value)
    p1 <- perm_test(m, "cond:bio", unit = "participant",
      exchange = exch_free(), covariates = ~ age, B = B, seed = i)$p.value
    data.frame(scenario = if (scenario == "B") "B: cond:bio, bio correlated with age (r ~ 0.6)"
                          else "C: cond:bio, strong confounding with age (r ~ 0.85)",
               method = c("relabel, no covariates", "relabel + Smith (~ age)"),
               p = c(p0, p1))
  }
}

t0 <- Sys.time()
res <- do.call(rbind, lapply(scenarios, function(s) {
  do.call(rbind, future_lapply(seq_len(n_sim), one, scenario = s,
                               future.seed = TRUE))
}))
summ <- do.call(rbind, lapply(split(res, list(res$scenario, res$method),
                                    drop = TRUE), function(x) {
  r <- mean(x$p <= 0.05, na.rm = TRUE); n <- sum(!is.na(x$p))
  data.frame(scenario = x$scenario[1], method = x$method[1], n_sim = n,
             rejection_5pct = round(r, 3),
             mc_95 = sprintf("[%.3f, %.3f]", r - 1.96 * sqrt(r * (1 - r) / n),
                             r + 1.96 * sqrt(r * (1 - r) / n)))
}))
rownames(summ) <- NULL
print(summ)
cat("B =", B, "| minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
tag <- paste(scenarios, collapse = "")
write.csv(res, paste0("validation_v020_pvalues_", tag, ".csv"), row.names = FALSE)
write.csv(summ, paste0("validation_v020_summary_", tag, ".csv"), row.names = FALSE)
