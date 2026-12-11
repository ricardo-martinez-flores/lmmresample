# Validation of lmmresample 0.2.0

`validation_v020.R` checks the type I error (5% level) of the procedures
added in version 0.2.0 that are not exact by construction. Each scenario has
400 simulated data sets of 24 participants with 16 trials (two conditions),
a linear mixed model with random intercepts and condition slopes, and 99
permutations per test. The 95% Monte Carlo interval of a correct 5% rate is
about [2.9%, 7.1%].

| Scenario | Method | Rejection at 5% |
|---|---|---|
| A. `cond:bio` tested by relabelling `bio`, which has a main effect | relabel | 2.8% |
| B. `bio` correlated with age (r ~ 0.6); age has main and `cond:age` effects; `bio` has none | relabel + Smith (`~ age`) | 6.0% |
| | relabel without covariates | 6.2% |
| C. As B with strong confounding (r ~ 0.85, large age effects) | relabel + Smith (`~ age`) | 4.5% |
| | relabel without covariates | 3.8% |

Relabelling a participant-level variable to test its interaction kept the
level (slightly conservative when the variable has a main effect). With the
covariates in the model, the Smith procedure kept the nominal level and
relabelling without it was not inflated in these scenarios, but more
conservative under strong confounding.

Results: `results/summary_*.csv` and `results/pvalues_*.csv`.
Run: `Rscript validation/validation_v020.R 400 99 <workers> A,B` (and `C`).
