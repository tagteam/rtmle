continuous_workflow_fixture <- function() {
    baseline <- data.frame(subject = c(4, 1, 3, 2), A = c(0, 1, 1, 0), L = c(0, 0, 1, 1),
                           index_date = as.Date("2026-01-01") + 0:3)
    records <- data.frame(
        subject = c(1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4),
        visit = c(1, 2, 3, 4, 1, 2, 3.5, 2, 2, 4, 5),
        event = c("decision", "lab", "contact", "Y", "lab", "decision", "C",
                  "decision", "lab", "Y", "tauend"),
        A = c(1, NA, NA, 1, 0, 0, 0, 0, NA, 0, 0),
        L = c(0, 2, NA, 2, 3, 3, 3, NA, 4, 4, 0)
    )
    x <- rtmle_init(c(0, 2, 5), name_id = "subject", name_time = "visit",
                   name_outcome = "Y", name_censoring = "C")
    x <- add_baseline_data(x, baseline)
    add_long_data(x, event_data = records)
}

test_that("continuous preparation infers sparse event labels and keeps full plotting histories", {
    raw <- continuous_workflow_fixture()
    expect_false(isTRUE(raw$continuous_time))
    x <- prepare_rtmle_data(raw, continuous_time = TRUE, treatment_decision_times = "decision",
                            last_non_terminal_event = 1L)
    expect_identical(x$prepared_data$subject, raw$data$baseline_data$subject)
    expect_identical(x$prepared_data$subject, x$followup$subject)
    expect_null(x$continuous_data$wide_data)
    timeline <- plot_event_history(x, subjects = c(1, 3, 4), baseline_date = "index_date")
    expect_s3_class(timeline$data$time, "Date")
    expect_true(all(c("Treatment change", "Treatment decision", "Registration") %in% timeline$data$kind))
    expect_equal(sum(timeline$data$registration == "lab"), 2)
    expect_equal(sum(timeline$data$registration == "contact"), 1)
    expect_s3_class(ggplot2::ggplot_build(timeline), "ggplot_built")
    counts <- plot_event_counts(x)$data
    expect_equal(counts[counts$registration == "All non-terminal events", ]$count, c(0, 3, 1, 2))

    # When a decision has no treatment value it is still an event.
    raw$long_data$event_data[subject == 1 & event == "decision", A := NA_real_]
    expect_error(prepare_rtmle_data(raw, continuous_time = TRUE,
                    treatment_decision_times = "decision"), "observed binary")
    carried <- prepare_rtmle_data(raw, continuous_time = TRUE,
        treatment_decision_times = "decision", carry_forward_treatment = TRUE, min_events = 0)
    expect_equal(carried$prepared_data[subject == 1]$A_1, 1)
})

test_that("continuous model blocks store formulas and support fitted diagnostics", {
    x <- prepare_rtmle_data(continuous_workflow_fixture(), continuous_time = TRUE,
                            treatment_decision_times = "decision", min_events = 0)
    x <- regime(x, "Always_A", intervention = 1)
    x <- target(x, "risk", regimes = "Always_A")
    x <- model_formula(x, lag = 1, exclude_variables = "index_date")
    expect_true(is.character(x$models$time_0$Always_A$A_0$formula))
    expect_true(is.character(x$models$time_0$censoring$C_1$formula))
    predictors <- all.vars(stats::as.formula(x$models$time_3$outcome$Y_4$formula)[[3L]])
    expect_false(any(c("L_1", "L_2") %in% predictors))

    learner <- list(outcome = "learn_oipcw", propensity = "glm",
                    censoring = list(name = "cox", fun = "learn_coxph",
                                     marginal_censoring_formula = ~ 1))
    fit <- run_rtmle(x, learner = learner, estimator = "one-step", weight_truncation = c(.2, .8))
    expect_null(fit$models$time_0$Always_A$A_0[["fit", exact = TRUE]])
    expect_true(length(fit$models$time_0$Always_A$A_0$fit_summary) > 0L)
    expect_true(length(fit$models$time_0$outcome$Y_1$fit$Always_A$sequence_time_2$fit_summary) > 0L)
    expect_true(nrow(stats::coef(fit, time_horizon = 2)) > 0L)
    expect_s3_class(plot_model_coefficients(fit, time_horizon = 2, include_intercept = TRUE,
                                          plot_style = "by_outcome")$plot,
                    "ggplot")
    expect_s3_class(ggplot2::ggplot_build(plot_IPW(fit)), "ggplot_built")
    departures <- adherence(fit)
    expect_equal(departures[departures$subject == 3]$time_nonadherence, 2)
    expect_equal(departures[departures$subject == 3]$event_nonadherence, 1)
    expect_s3_class(ggplot2::ggplot_build(plot_adherence(fit)), "ggplot_built")
    expect_s3_class(ggplot2::ggplot_build(plot_treatment_trajectories(fit)), "ggplot_built")
    expect_setequal(plot(fit)$data$Time_horizon, c(0, 5))
})

test_that("continuous weight bounds apply to cumulative probabilities without propagating clipping", {
    data <- data.table::data.table(
        A_0 = c(1, 0), A_1 = 1, A_2 = 1, event_1 = "A", event_2 = "A",
        propensity_0 = .8, propensity_1 = .8, propensity_2 = .1,
        survival_censoring_1 = 1, survival_censoring_2 = .5
    )
    weights <- continuous_weights(data, 1, 3, weight_truncation = c(.2, .7))
    expect_equal(weights[1, ], 1 / c(.7, .64, .2))
    expect_equal(weights[2, ], c(0, 0, 0))
})

test_that("adherence works with the default id and multiple regimes", {
    x <- continuous_analysis()
    departures <- adherence(x)
    expect_setequal(as.character(departures$regime), names(x$regimes))
    expect_equal(nrow(departures), nrow(x$prepared_data))
    expect_s3_class(ggplot2::ggplot_build(plot_adherence(x)), "ggplot_built")
})

test_that("continuous time uses the preparation and learner interfaces", {
    expect_error(rtmle_init(c(0, 1), name_id = "id", name_outcome = "Y",
                            continuous_time = TRUE), "unused argument")
    x <- continuous_analysis()
    expect_error(run_rtmle(x, propensity_learner = "learn_glm"), "Unused.*propensity_learner")
    expect_error(run_rtmle(x, learner = "learn_oipcw"), "named list")
})

test_that("printing continuous-time data shows the remaining workflow steps", {
    data <- continuous_example()
    x <- rtmle_init(c(0, 2), name_id = "id", name_outcome = "Y", name_time = "time")
    x <- continuous_add_example_data(x, data)
    x <- prepare_rtmle_data(x, continuous_time = TRUE)
    expect_output(print(x), "TODO: .*regime")
    expect_output(print(x), "TODO: .*target")
    expect_output(print(x), "TODO: .*model_formula")
    expect_output(print(x), "TODO: .*run_rtmle")

    x <- regime(x, "Always_A", intervention = 1)
    x <- target(x, "risk", regimes = "Always_A")
    output <- capture.output(print(x))
    expect_false(any(grepl("TODO: .*regime", output)))
    expect_true(any(grepl("Target: risk [Always_A]", output, fixed = TRUE)))

    x <- model_formula(x, verbose = FALSE)
    expect_match(capture.output(print(x)), "^TODO: .*run_rtmle", all = FALSE)
    fit <- run_rtmle(x, estimator = "one-step")
    output <- capture.output(print(fit))
    expect_false(any(grepl("^TODO:", output)))
    expect_true(any(grepl("^Results:", output)))

    x <- continuous_add_example_events(x, data)
    expect_output(print(x), "TODO: .*prepare_rtmle_data")
})
