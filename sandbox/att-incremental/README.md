# Two-decision TMLE simulation

Run from the root of the `att_incremental` checkout with `targets`, `tarchetypes`, `crew`, `pkgload` and the package dependencies installed. The pipeline loads the local R code and tracks changes to it.

```r
setwd("sandbox/att-incremental")
library(targets)

# Run one analysis at a time
tar_make(outcome_risk_among_initiators_summary)
tar_read(outcome_risk_among_initiators_summary)

tar_make(baseline_summary)
tar_read(baseline_summary)

tar_make(followup_summary)
tar_read(followup_summary)

tar_make(dual_summary)
tar_read(dual_summary)
tar_make(dual_boxplots)
tar_read(dual_boxplots)

# Append _normal to run the corresponding analysis with normal covariates
tar_make(followup_summary_normal)
tar_read(followup_summary_normal)

# Run all four analyses in both settings and write results.csv
tar_make()
tar_read(results)
```

## Parallel execution

Run `tar_make()` as usual. The local `crew` controller defaults to eight workers. Edit `workers` in `_targets.R` to change that count, or use `tar_make(use_crew = FALSE)` for a serial run.

Each fit is dispatched and cached separately. Rerunning the same command after an interruption reuses completed fits. Cohorts are seeded individually and shared across the three single-treatment analyses.

Each setting uses 2,000 repetitions of 1,000 people and an independent reference sample of 2,000,000. Edit `n`, `repetitions` and `n_truth` directly in `_targets.R` to change the study size.

## Estimands

| Summary target | Population | Reference | Contrast |
| --- | --- | --- | --- |
| `outcome_risk_among_initiators_summary` | Observed initiators, A₀ = 1 | Never treated (0, 0) | Always treated (1, 1) minus never treated |
| `baseline_summary` | Full cohort | Observed treatment at both decisions | Shift the odds of non-initiation and subsequent discontinuation by the same multiplier |
| `followup_summary` | Full cohort | Set A₀ = 1 and draw A₁ from its conditional law | Set A₀ = 1 and shift the odds of discontinuation at the second decision |
| `dual_summary` | Full cohort | Calibrated DPP4 only | Calibrated SGLT2 only minus calibrated DPP4 only |

The two single-treatment incremental analyses report two risk differences relative to the corresponding reference with δ = 1. `RD_fixed` uses δ = 0.5. `RD_calibrated` uses the multiplier that reduces the observed departure risk by 20%. Edit `policy` in `_targets.R` to change those values.

- With baseline scaling, the observed benchmark counts everyone who does not initiate at baseline and everyone who initiates, survives to time 1 and stops treatment. After non-initiation, survivors follow the observed treatment law.
- With follow-up scaling only, the intervention assigns A₀ = 1. Departure occurs if the person survives to time 1 and stops treatment. The observed benchmark counts switches in either direction among survivors, divided by the size of the full baseline cohort.

## Two-drug comparison

At baseline everyone initiates exactly one drug. At follow-up, SGLT2 only, DPP4 only, both and neither are possible. Switching, adding the second drug and stopping both count as deviations. Each plan sets initiation and calibrates the follow-up odds of deviation to an absolute risk of 20% in the baseline cohort. Death before the second decision precludes deviation. Change the two thresholds separately in `dual_policy` in `_targets.R`.

The two plans use the same censored cohort. Both follow-up drug indicators affect censoring and the outcome. The fitted risk difference uses the paired influence curves. For survivors who deviate, the generator samples one of the three other combinations in proportion to its observed probability. The simulated drug effects are illustrative.

## Data and reference values

Each analysis has two settings. The original targets use L₀ uniform on [−1, 1] and binary L₁ with success probability expit(η), where η = −0.1 + 0.7 L₀ − 0.6 A₀. Targets ending in `_normal` use standard normal L₀ and draw L₁ from a normal distribution with mean η and variance 1 among survivors. The `covariates` column in `results` identifies the setting.

The time order in `simulation.R` is L₀, A₀, C₁, Y₁, L₁, A₁, C₂, Y₂. The probability of death in the first interval is expit(−2.5 + 0.6 L₀ − 0.35 A₀), where A₀ indicates SGLT2 initiation in the two-drug scenario. Only uncensored survivors have a second treatment decision. A₀ affects L₁, which in turn affects A₁ and the outcome. The propensity model for A₁ includes L₁.

Loss to follow-up depends on treatment and covariates in each interval and hides death in that interval. Reference values assume no censoring. Mortality by time 2 includes deaths in the first interval and deaths among those who survive to the second interval.

For each intervention, the reference risk is the proportion who die in a simulated cohort without censoring. For risks among initiators, we simulate observed, never-treated and always-treated cohorts with the same draws. We average mortality in each counterfactual cohort over the rows with `observed$A_0 == 1`.

```r
source("simulation.R")
population <- draw_population(10000)
observed <- data_generating_mechanism(population = population)
always <- data_generating_mechanism(population = population, intervention = "always")
mortality(always, observed$A_0 == 1)
```

For calibration, each simulated treatment draw gives the smallest odds multiplier that would cause departure. Death before a decision gives an infinite cutoff at that decision. With baseline scaling we take the smaller of the two cutoffs. The empirical quantile at the target departure probability gives the calibrated multiplier. The single-treatment policies reuse the same random draws to reduce Monte Carlo error in risk differences.

Increasing `n_truth` updates reference values and summaries without refitting the models.

## Reading the results

`outcome_risk_among_initiators_fit`, `baseline_fit`, `followup_fit` and `dual_fit` retain the replicate estimates, standard errors and 95% confidence limits. The corresponding `*_truth` targets contain the reference values. All risks and risk differences are on the proportion scale.

- `abs_bias` is the absolute difference between the mean estimate and the reference value.
- `mean_se` averages the estimated standard errors. `empirical_se` is the sample standard deviation of the estimates.
- `coverage` is the fraction of intervals containing the reference value. `coverage_mcse` is the plug-in binomial Monte Carlo standard error conditional on the reference value.
- Risk and contrast intervals come from `summary.rtmle`. The calibrated multiplier, benchmark and calibration target use normal intervals based on their influence curves.
- Summaries use finite results and report `n_success` and `n_failed`. A failed `run_rtmle()` call counts as a failure for the whole analysis in that replicate. Inspect errors with `subset(tar_read(baseline_fit), !is.na(error))`, for example.

## Boxplots

Run `tar_make(outcome_risk_among_initiators_boxplots)` and display the plot with `tar_read(outcome_risk_among_initiators_boxplots)`.
Use `baseline_boxplots`, `followup_boxplots` or `dual_boxplots` for the incremental analyses.
Each panel shows the replicate estimates for one parameter and a dashed line
at its reference value. Panels have separate y-scales.
