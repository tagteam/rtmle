# Continuous-time fitting examples for rtmle.
# From the continuous-time source checkout, run the next line or use
# library(rtmle) if that version of the package is already installed.
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)

# 1. Set up one analysis to reuse in the examples ----------------------------

set.seed(34)
d <- simulate_continuous_time_data(
    n = 800, static_intervention_baseline = NULL,
    baseline_rate_list = list(A = .005, L = .001, C = .0004,
                              Y = .0001, D = .00015)
)

x <- rtmle_init(time_grid = c(0, 180, 720), name_id = "id", name_time = "time",
                name_outcome = "Y", name_competing = "D", name_censoring = "C")
x <- add_baseline_data(x, d$baseline_data)
x <- add_long_data(x, event_data = d$timevarying_data, time_covariates = "L")
x <- prepare_rtmle_data(x, continuous_time = TRUE)
x <- regime(x, "Always_A", intervention = 1, treatment_variables = "A")
x <- regime(x, "Never_A", intervention = 0, treatment_variables = "A")
x <- target(x, "risk", regimes = c("Always_A", "Never_A"))
x <- model_formula(x, verbose = FALSE)

# 2. Fit and inspect ICE-IPCW, one-step and TMLE ------------------------------

# time_horizon selects nodes 1 and 2, which are days 180 and 720 in this example.
# A marginal Cox model uses the follow-up clock and baseline predictors.
cox_marginal <- list(name = "cox_baseline", fun = "learn_coxph",
                     marginal_censoring_formula = ~ age + A_0)

ice_ipcw <- run_rtmle(x, estimator = "sequential_regression", time_horizon = 1:2,
                      learner = list(
                          outcome = "learn_oipcw",
                          propensity = "learn_glm",
                          censoring = cox_marginal))
one_step <- run_rtmle(x, estimator = "one-step", time_horizon = 1:2,
                      learner = list(
                          outcome = "learn_oipcw",
                          propensity = "learn_glm",
                          censoring = cox_marginal), save_fitted_objects = TRUE)
tmle <- run_rtmle(x, estimator = "tmle", time_horizon = 1:2,
                  learner = list(
                      outcome = "learn_oipcw",
                      propensity = "learn_glm",
                      censoring = cox_marginal), save_fitted_objects = TRUE)

ice_ipcw$estimate$Main_analysis
one_step$estimate$Main_analysis
summary(tmle, reference = list(risk = "Never_A"), digits = 3)

# Inspect the backward regressions and the baseline targeting update.
q <- tmle$sequential_outcome_regression$risk$Always_A$time_horizon_2
vapply(q, function(model) model$formula, character(1))
q$event_1$fit_summary    # coefficients before targeting
q$event_1$epsilon        # targeting update
q$event_1$fit$coefficients

# Inspect treatment and censoring fits and subject-level influence values.
nuisance <- tmle$regimes$Always_A$nuisance_cache
names(nuisance$models$treatment)
nuisance$models$treatment$A_0$fit_summary
summary(nuisance$models$censoring$marginal$fit)
head(nuisance$data[, c("id", "propensity_0", "survival_censoring_1")])
head(tmle$IC$risk$Always_A$time_horizon_2)

# 3. Change the censoring model and keep the other models fixed --------------

# Fit a separate Cox model for each event index on time since the prior event.
cox_gap <- list(name = "cox_gap", fun = "learn_coxph", marginal_censoring = FALSE)
one_step_gap <- run_rtmle(x, estimator = "one-step", time_horizon = 2,
                          learner = list(
                              outcome = "learn_oipcw",
                              propensity = "learn_glm",
                              censoring = cox_gap), save_fitted_objects = TRUE)
names(one_step_gap$models$censoring)

# Fit one start-stop Cox model on absolute follow-up time.
# A and L are the values in force at the start of each interval.
cox_current <- list(name = "cox_current", fun = "learn_coxph",
                    time_varying = TRUE, censoring_formula = ~ A + L + age)
one_step_cox <- run_rtmle(x, estimator = "one-step", time_horizon = 2,
                          learner = list(
                              outcome = "learn_oipcw",
                              propensity = "learn_glm",
                              censoring = cox_current),
                          save_fitted_objects = TRUE)

cox_model <- one_step_cox$models$censoring$time_varying$fit
coef(cox_model)
head(cox_model$y)  # Surv(start, stop, status) used to fit the Cox model
head(cox_model$x)  # covariates used for those intervals

# Compare the three 720-day analyses side by side.
fits <- list(marginal = one_step, gap = one_step_gap, start_stop = one_step_cox)
lapply(fits, function(fit) {
    subset(fit$estimate$Main_analysis, Time_horizon == 2,
           select = c(Regime, Estimate, Standard_error, IPW))
})

# A baseline-only Weibull model on the absolute follow-up clock.
weibull_marginal <- list(name = "weibull_baseline", fun = "learn_weibull",
                         marginal_censoring_formula = ~ age + A_0)
one_step_weibull <- run_rtmle(x, estimator = "one-step", time_horizon = 2,
                              learner = list(
                                  outcome = "learn_oipcw",
                                  propensity = "learn_glm",
                                  censoring = weibull_marginal),
                              save_fitted_objects = TRUE)
one_step_weibull$estimate$Main_analysis

# Optional additive hazard models (requires timereg).
# factor(A) gives each current treatment value its own additive baseline.
# prop(age) adds a proportional age effect in the Cox-Aalen model.
if (requireNamespace("timereg", quietly = TRUE)) {
    aalen_current <- list(name = "aalen", fun = "learn_aalen", time_varying = TRUE,
                          censoring_formula = ~ 0 + factor(A))
    cox_aalen_current <- list(name = "cox_aalen", fun = "learn_cox_aalen",
                              time_varying = TRUE,
                              censoring_formula = ~ 0 + factor(A) + prop(age))

    one_step_aalen <- run_rtmle(x, estimator = "one-step", time_horizon = 2,
                                learner = list(
                                    outcome = "learn_oipcw",
                                    propensity = "learn_glm",
                                    censoring = aalen_current),
                                save_fitted_objects = TRUE)
    one_step_cox_aalen <- run_rtmle(x, estimator = "one-step", time_horizon = 2,
                                    learner = list(
                                        outcome = "learn_oipcw",
                                        propensity = "learn_glm",
                                        censoring = cox_aalen_current),
                                    save_fitted_objects = TRUE)

    aalen_model <- one_step_aalen$models$censoring$time_varying$fit
    cox_aalen_model <-
        one_step_cox_aalen$models$censoring$time_varying$fit
    print(head(aalen_model$cum))
    print(cox_aalen_model$gamma)
}

# 4. Predict directly from the censoring learners ----------------------------

# For a baseline censoring model, each person contributes their terminal time.
# The event indicator is TRUE for dropout. Y, D and tauend end observation.
terminal <- subset(d$timevarying_data, event %in% c("C", "Y", "D", "tauend"))
censoring_data <- merge(terminal[, c("id", "time", "event")],
                        d$baseline_data[, c("id", "age", "A_0")], by = "id")
censoring_data$censored <- censoring_data$event == "C"
censor_formula <- "survival::Surv(time, censored) ~ age + A_0"

# Estimate G(360 | 180) for two baseline treatment values at age 65.
newdata <- data.frame(start = 180, time = 360, age = 65, A_0 = 0:1)
cox <- learn_coxph(censor_formula, censoring_data, newdata, time_ref = "start")
weibull <- learn_weibull(censor_formula, censoring_data, newdata, time_ref = "start")
data.frame(newdata, cox = cox$predicted_values, weibull = weibull$predicted_values)
coef(cox$fit)
head(cox$baseline_hazard)
summary(weibull$fit)

# Predict over another interval using the same fitted Cox model.
later <- transform(newdata, start = 360, time = 720)
learn_coxph(censor_formula, censoring_data, later, time_ref = "start",
            reuse_fit = cox)$predicted_values

# 5. Try the experimental non-conservative one-step estimator ----------------
#
# Compare it with the 720-day one-step fit from section 2.
# event_learner fits survival to the next non-dropout event given history.
# ipcw_glm fits IPCW-weighted logistic regressions at the interior grid times.
one_step_corrected <- run_rtmle(x, estimator = "one-step", time_horizon = 2,
                                learner = list(
                                    outcome = "learn_oipcw",
                                    propensity = "learn_glm",
                                    censoring = cox_marginal,
                                    event = "learn_coxph",
                                    grid = "ipcw_glm",
                                    integration_grid_size = 20L),
                                conservative = FALSE)
subset(one_step$estimate$Main_analysis, Time_horizon == 2)
one_step_corrected$estimate$Main_analysis

# 6. Look up the implementation from an R session ----------------------------
# ?run_rtmle
# ?learn_coxph
# ?learn_aalen
# ?learn_cox_aalen
# ?learn_weibull
# getAnywhere("run_rtmle_continuous")
# getAnywhere("continuous_sequential_regression")
# getAnywhere("continuous_censoring_intervals")
# getAnywhere("continuous_predict_censoring")


