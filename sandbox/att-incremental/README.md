# Two-decision TMLE simulation

Run from the root of the `att_incremental` checkout with `targets`, `crew`, `pkgload` and the package dependencies installed. The pipeline loads the local R code and tracks changes to it.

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

# Run all four and write results.csv
tar_make()
tar_read(results)
```

## Parallel execution

Run `tar_make()` as usual. The local `crew` controller defaults to eight workers. Edit `workers` in `_targets.R` to change that count, or use `tar_make(use_crew = FALSE)` for a serial run.

Each fit is dispatched and cached separately. Rerunning the same command after an interruption reuses completed fits. Cohorts are seeded individually and shared across the three single-treatment analyses.

Edit `n`, `repetitions` and `n_truth` directly in `_targets.R` to change the study size.

## Estimands

| Summary target | Population | Reference | Contrast |
| --- | --- | --- | --- |
| `outcome_risk_among_initiators_summary` | Observed initiators, A₀ = 1 | Never treated (0, 0) | Always treated (1, 1) minus never treated |
| `baseline_summary` | Full cohort | Observed treatment at both decisions | Shift the odds of non-initiation and subsequent discontinuation by the same multiplier |
| `followup_summary` | Full cohort | Set A₀ = 1 and draw A₁ from its conditional law | Set A₀ = 1 and shift the odds of discontinuation at the second decision |
| `dual_summary` | Full cohort | Calibrated DPP4 only | Calibrated SGLT2 only minus calibrated DPP4 only |

The two single-treatment incremental analyses report two risk differences relative to the corresponding reference with δ = 1. `RD_fixed` uses δ = 0.5. `RD_calibrated` uses the multiplier that reduces the observed departure risk by 20%. Edit `policy` in `_targets.R` to change those values.

- With baseline scaling, departure means A₀ = 0 or A₁ = 0. After non-initiation, A₁ follows its observed conditional distribution. The observed benchmark is P(A₀ = 0 or A₁ = 0).
- With follow-up scaling only, the intervention assigns A₀ = 1 and departure means A₁ = 0. The observed benchmark is P(A₁ ≠ A₀), using each person's observed initial treatment. This benchmark can differ from the departure risk under forced initiation with δ = 1.

## Two-drug comparison

At baseline everyone initiates exactly one drug. At follow-up, SGLT2 only, DPP4 only, both and neither are possible. Switching, adding the second drug and stopping both count as deviations. Each plan sets initiation and calibrates the follow-up odds of deviation to an absolute risk of 20%. Change the two thresholds separately in `dual_policy` in `_targets.R`.

The two plans use the same censored cohort. Both follow-up drug indicators affect censoring and the outcome. The fitted risk difference uses the paired influence curves. The reference calculation in `dual.R` averages over the baseline sample and sums over both values of L₁ and all four follow-up combinations without censoring. The simulated drug effects are illustrative.

## Data and reference values

The `dgm` target provides the baseline sampler and six conditional Bernoulli probabilities, defined in `simulation.R`. The time order is L₀, A₀, C₁, L₁, A₁, C₂, Y₂. Baseline L₀ is uniform on [−1, 1]. A₀ affects L₁, which in turn affects A₁ and the outcome. The outcome occurs only after the second decision. Loss to follow-up depends on the treatment just assigned in both intervals and on observed covariates. Loss after A₀ hides the second decision, and loss after A₁ hides Y₂. Reference values, including the observed-treatment departure benchmark, are computed under continued follow-up. There is no competing event. The propensity model for A₁ explicitly includes L₁ because it is measured before treatment.

The `truth_population` target samples L₀ independently. The truth functions average over the binary variables using their known probabilities. For risks among initiators, weighting by P(A₀ = 1 | L₀) gives the initiators' baseline distribution. The calibrated multiplier is solved separately for each policy using the known treatment laws. Increasing `n_truth` updates reference values and summaries without refitting the models.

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
