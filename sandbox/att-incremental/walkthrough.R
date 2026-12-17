# Run from sandbox/att-incremental with Rscript walkthrough.R,
# or evaluate these blocks one at a time in R.
source("simulation.R")
pkgload::load_all("../..", export_all = FALSE, helpers = FALSE,
                  attach_testthat = FALSE, quiet = TRUE)

# Shared inputs for all three scenarios
set.seed(20261214)
dgm <- data_generating_mechanism()
policy <- list(delta = 0.5, reduction = 0.2)
truth_population <- dgm$baseline(20000L)
cohort <- simulate_cohort_data(rep_id = 1L, n = 1000L, dgm = dgm)
d <- cohort$data

prepared <- rtmle::rtmle_init(0:2, "id", name_outcome = "Y", name_censoring = "C")
prepared <- rtmle::add_wide_data(
    prepared,
    outcome_data = d[c("id", "Y_1", "Y_2", "C_1", "C_2")],
    timevar_data = list(A = d[c("id", "A_0", "A_1")],
                        L = d[c("id", "L_0", "L_1")])
)
prepared <- rtmle::prepare_rtmle_data(prepared)

# L_1 is measured before the second treatment decision.
inclusion <- list("^A_1$" = "L_1")

# 1. Outcome risks among observed initiators
outcome_risk_among_initiators_truth <- true_initiator_risks(truth_population, dgm)
initiators <- data.table::copy(prepared)
initiators <- rtmle::regime(initiators, "never", 0, "A")
initiators <- rtmle::regime(initiators, "always", 1, "A")
initiators <- rtmle::target(initiators, "outcome_risk_among_initiators", c("never", "always"), treatment_group = 1)
initiators <- rtmle::model_formula(initiators, inclusion_rules = inclusion)
outcome_risk_among_initiators_fit <- rtmle::run_rtmle(initiators, time_horizon = 2, learner = "learn_glm")
print(outcome_risk_among_initiators_truth)
print(summary(outcome_risk_among_initiators_fit))

# 2. Incremental intervention at both decisions, averaged over the full cohort
baseline_truth <- true_incremental(truth_population, dgm, policy, include_baseline = TRUE)
baseline <- data.table::copy(prepared)
baseline <- rtmle::regime(baseline, "usual", 1, "A", delta = 1, include_baseline = TRUE)
baseline <- rtmle::regime(baseline, "fixed", 1, "A",
                          delta = policy$delta, include_baseline = TRUE)
baseline <- rtmle::regime(baseline, "calibrated", 1, "A", include_baseline = TRUE,
                          calibrate = TRUE, calibration_type = "relative",
                          calibration_reference = "observed", calibration_target = policy$reduction)
baseline <- rtmle::target(baseline, "baseline", c("usual", "fixed", "calibrated"))
baseline <- rtmle::model_formula(baseline, inclusion_rules = inclusion)
baseline_fit <- rtmle::run_rtmle(baseline, time_horizon = 2, learner = "learn_glm")
print(baseline_truth)
print(summary(baseline_fit))

# 3. Set A_0 = 1, then intervene incrementally at follow-up.
# The resulting risks are averaged over the full cohort.
followup_truth <- true_incremental(truth_population, dgm, policy, include_baseline = FALSE)
followup <- data.table::copy(prepared)
followup <- rtmle::regime(followup, "usual", 1, "A", delta = 1, include_baseline = FALSE)
followup <- rtmle::regime(followup, "fixed", 1, "A",
                          delta = policy$delta, include_baseline = FALSE)
followup <- rtmle::regime(followup, "calibrated", 1, "A", include_baseline = FALSE,
                          calibrate = TRUE, calibration_type = "relative",
                          calibration_reference = "observed", calibration_target = policy$reduction)
followup <- rtmle::target(followup, "followup", c("usual", "fixed", "calibrated"))
followup <- rtmle::model_formula(followup, inclusion_rules = inclusion)
followup_fit <- rtmle::run_rtmle(followup, time_horizon = 2, learner = "learn_glm")
print(followup_truth)
print(summary(followup_fit))

# 4. Compare separately calibrated SGLT2-only and DPP4-only plans.
source("dual.R")
dual_dgm <- dual_mechanism(dgm)
dual_policy <- c(SGLT2 = .2, DPP4 = .2)
dual_truth <- true_dual(truth_population, dual_dgm, dual_policy)
d <- simulate_dual(1L, 1000L, dual_dgm)$data
x <- rtmle::rtmle_init(0:2, "id", name_outcome = "Y", name_censoring = "C")
x <- rtmle::add_wide_data(x, outcome_data = d[c("id", "Y_1", "Y_2", "C_1", "C_2")],
    timevar_data = list(SGLT2 = d[c("id", "SGLT2_0", "SGLT2_1")],
                        DPP4 = d[c("id", "DPP4_0", "DPP4_1")],
                        L = d[c("id", "L_0", "L_1")]))
x <- rtmle::prepare_rtmle_data(x)
drugs <- c("SGLT2", "DPP4")
x <- rtmle::regime(x, "SGLT2_only", c(1, 0), drugs)
x <- rtmle::regime(x, "DPP4_only", c(0, 1), drugs)
x <- rtmle::regime(x, "SGLT2", intervention = "SGLT2_only",
                   calibrate = TRUE, calibration_target = dual_policy[["SGLT2"]])
x <- rtmle::regime(x, "DPP4", intervention = "DPP4_only",
                   calibrate = TRUE, calibration_target = dual_policy[["DPP4"]])
x <- rtmle::target(x, "dual", c("DPP4", "SGLT2"))
x <- rtmle::model_formula(x, inclusion_rules = list("^SGLT2_1 DPP4_1$" = "L_1"))
dual_fit <- rtmle::run_rtmle(x, time_horizon = 2, learner = "learn_glm")
print(dual_truth)
print(summary(dual_fit))
