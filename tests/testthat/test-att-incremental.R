test_that("group-specific risks and ATT have the full-cohort influence curves", {
    id <- seq_len(400)
    a <- rep(0:1, each = 200)
    l <- rep(c(0, 1, 0, 1), c(150, 50, 50, 150))
    y <- rep(rep(0:1, 4), c(120, 30, 20, 30, 30, 20, 30, 120))
    x <- rtmle_init(0:1, "id", name_outcome = "Y")
    x <- add_wide_data(x, outcome_data = data.frame(id, Y_1 = y),
                       timevar_data = list(A = data.frame(id, A_0 = a)))
    x <- add_baseline_data(x, data.frame(id, L = l))
    x <- prepare_rtmle_data(x)
    x <- regime(x, "off", 0, "A")
    x <- regime(x, "on", 1, "A")
    x <- target(x, "ATT", c("off", "on"), treatment_group = 1)
    x <- target(x, "ATU", c("off", "on"), treatment_group = 0)
    x <- target(x, "population", c("off", "on"))
    x <- model_formula(x)
    fit <- run_rtmle(x)
    e <- summary(fit)
    expect_equal(e[Regime == "off" & Target_parameter == "Risk", Estimate], c(.5, .3, .4),
                 tolerance = 1e-7)
    propensity <- .25 + .5 * l
    m0 <- .2 + .4 * l
    d0 <- 2 * (a * (m0 - .5) + (1 - a) * propensity / (1 - propensity) * (y - m0))
    d1 <- 2 * a * (y - .7)
    expect_equal(fit$IC$ATT$off[[1]], d0, tolerance = 1e-7)
    expect_equal(fit$IC$ATT$on[[1]], d1, tolerance = 1e-7)
    expect_equal(e[Target == "ATT" & Target_parameter == "Risk_difference", Standard_error],
                 sd(d1 - d0) / sqrt(400), tolerance = 1e-7)
    g <- run_rtmle(x, targets = "ATT", estimator = "g-formula")
    expect_equal(g$estimate$Main_analysis$Estimate, c(.5, .7), tolerance = 1e-7)
    expect_true(all(is.na(g$IC$ATT$off[[1]])))
})

test_that("one follow-up decision gives the analytic calibrated risks and gradients", {
    id <- seq_len(400)
    a <- rep(0:1, each = 200)
    b <- rep(c(0, 1, 0, 1), c(150, 50, 100, 100))
    y <- rep(rep(0:1, 4), c(120, 30, 20, 30, 80, 20, 40, 60))
    x <- rtmle_init(0:2, "id", name_outcome = "Y")
    x <- add_wide_data(x, outcome_data = data.frame(id, Y_1 = 0, Y_2 = y),
                       timevar_data = list(A = data.frame(id, A_0 = a, A_1 = b)))
    x <- prepare_rtmle_data(x)
    x <- regime(x, "usual", 1, "A", delta = 1)
    x <- regime(x, "half", 1, "A", delta = .5)
    x <- regime(x, "absolute", 1, "A", calibrate = TRUE, calibration_target = .2)
    x <- regime(x, "relative", 1, "A", calibrate = TRUE, calibration_target = .2,
                calibration_type = "relative")
    x <- regime(x, "initiated", 1, "A", calibrate = TRUE, calibration_target = .2,
                calibration_type = "relative", calibration_reference = "initiated")
    x <- target(x, "risk", names(x$regimes))
    x <- target(x, "group", "relative", treatment_group = 1)
    x <- model_formula(x)
    fit <- run_rtmle(x)
    risk <- summary(fit, targets = "risk")[Target_parameter == "Risk"]
    expect_equal(risk$Estimate, c(.4, .6 - .4 / 3, .52, .48, .44), tolerance = 1e-6)
    expect_equal(risk$delta, c(1, .5, .25, 3 / 7, 2 / 3), tolerance = 1e-6)
    expect_equal(fit$incremental$group$relative[[1]]$benchmark, .5)
    expect_equal(fit$IC$risk$usual[[1]], 2 * a * (y - .4), tolerance = 1e-6)

    # Conditional mean contributions for each action among initiators.
    d0 <- 4 * a * (1 - b) * (y - .2)
    d1 <- 4 * a * b * (y - .6)
    dp <- 2 * a * (1 - b - .5)
    dz <- (a != b) - .375
    expect_equal(fit$IC$risk$half[[1]], (d0 + 2 * d1) / 3 - .4 * 8 / 9 * dp,
                 tolerance = 1e-6)
    expect_equal(fit$IC$risk$absolute[[1]], .2 * d0 + .8 * d1, tolerance = 1e-6)
    expect_equal(fit$IC$risk$relative[[1]], .3 * d0 + .7 * d1 - .4 * .8 * dz,
                 tolerance = 1e-6)
    expect_equal(fit$incremental$risk$absolute[[1]]$delta_ic, -dp, tolerance = 1e-6)
    expect_equal(fit$incremental$risk$relative[[1]]$delta_ic,
                 (3 / 7) * (.8 * dz / (.3 * .7) - 4 * dp), tolerance = 1e-6)
    expect_equal(fit$IC$risk$initiated[[1]], .4 * d0 + .6 * d1 - .4 * .8 * dp,
                 tolerance = 1e-6)
    # Truncation acts on the baseline propensity (.5), leaving the
    # conditional odds multiplier unchanged.
    x <- target(x, "bounded", "half")
    bounded <- run_rtmle(x, targets = "bounded", weight_truncation = c(.8, 1))
    expect_equal(bounded$IC$bounded$half[[1]], (.5 / .8) * fit$IC$risk$half[[1]], tolerance = 1e-6)
    expect_error(run_rtmle(x, time_horizon = 1), "post-baseline")
    expect_error(run_rtmle(x, estimator = "g-formula"), "require estimator")
})

test_that("the odds shift stops after first departure and allows restart", {
    d <- expand.grid(A_0 = c("off", "on"), A_1 = c("off", "on"),
                     A_2 = c("off", "on"), i = 1:50)
    d$id <- seq_len(nrow(d))
    y <- as.numeric(d$i <= ifelse(d$A_2 == "on", 40, 10))
    x <- rtmle_init(0:3, "id", name_outcome = "Y")
    x <- add_wide_data(x, outcome_data = data.frame(id = d$id, Y_1 = 0, Y_2 = 0, Y_3 = y),
                       timevar_data = list(A = d[c("id", "A_0", "A_1", "A_2")]))
    x <- prepare_rtmle_data(x)
    plan <- data.frame(time = 0:2, A = factor("on", levels = c("off", "on")))
    x <- regime(x, "shift", plan, delta = 4, odds = "adherence")
    x <- regime(x, "cal", plan, calibrate = TRUE, calibration_target = .36)
    x <- target(x, "treated", c("shift", "cal"), treatment_group = "on")
    fit <- run_rtmle(model_formula(x), time_horizon = 2:3)
    # P(on at t=2) = .8 * .8 + .2 * .5. The second term counts restarts.
    expect_equal(fit$estimate$Main_analysis[Time_horizon == 3, Estimate],
                 rep(.2 + .6 * .74, 2), tolerance = 1e-6)
    expect_equal(fit$incremental$treated$cal$time_horizon_3$delta, .25, tolerance = 1e-6)
    expect_equal(fit$incremental$treated$cal$time_horizon_2$delta, .36 / .64, tolerance = 1e-6)
})

test_that("invalid incremental plans are rejected", {
    x <- rtmle_init(0:2, "id", name_outcome = "Y")
    expect_error(regime(x, "bad", 1, "A", delta = 0), "positive")
    expect_error(regime(x, "bad", 1, "A", delta = 1, calibrate = TRUE), "Omit delta")
    expect_error(regime(x, "bad", 1, "A", calibrate = TRUE, calibration_target = 20),
                 "between 0 and 1")
    expect_error(regime(x, "bad", 1, "A", calibration_target = .2), "calibrate = TRUE")
    expect_error(regime(x, "bad", 1, "A", delta = 1, intervene_function = intervene),
                 "static plan")
})

test_that("departure precedes censoring at a decision and is precluded by earlier death", {
    # In each arm 1/5 die before the follow-up decision. Censoring at
    # either visit is independent of death, treatment and outcome.
    d <- expand.grid(A_0 = 0:1, A_1 = 0:1, i = 1:5, j = 1:5, l = 1:5, m = 1:5)
    d$id <- seq_len(nrow(d))
    d$D_1 <- as.integer(d$i == 1)
    d$Y_1 <- 0
    d$Y_2 <- as.integer(d$i != 1 & d$j <= ifelse(d$A_1 == 1, 4, 1))
    d$C_1 <- ifelse(d$l == 1, "censored", "uncensored")
    d$C_2 <- ifelse(d$m == 1, "censored", "uncensored")
    d$Y_2[d$m == 1] <- NA
    x <- rtmle_init(0:2, "id", name_outcome = "Y", name_competing = "D",
                    name_censoring = "C")
    x <- add_wide_data(x, outcome_data = d[c("id", "D_1", "Y_1", "Y_2", "C_1", "C_2")],
                       timevar_data = list(A = d[c("id", "A_0", "A_1")]))
    x <- prepare_rtmle_data(x)
    x <- regime(x, "reduced", 1, "A", calibrate = TRUE, calibration_target = .5,
                calibration_type = "relative", odds = "adherence")
    x <- target(x, "risk", "reduced")
    x <- model_formula(x)
    fit <- run_rtmle(x)
    info <- fit$incremental$risk$reduced[[1]]
    expect_equal(info$benchmark, .4, tolerance = 1e-6)
    expect_equal(info$departure_risk, .2, tolerance = 1e-6)
    expect_equal(info$delta, 3, tolerance = 1e-6)
    expect_equal(fit$estimate$Main_analysis$Estimate, .8 * (.75 * .8 + .25 * .2),
                 tolerance = 1e-6)
    expect_lt(max(abs(c(info$departure_scores, info$outcome_scores, info$residual))), 1e-7)
    expect_true(all(is.finite(fit$IC$risk$reduced[[1]])))
    # Censoring after the decision does not change the benchmark gradient.
    expect_equal(info$benchmark_ic, (d$l != 1) / .8 * ((d$i != 1 & d$A_0 != d$A_1) - .4),
                 tolerance = 1e-6)

    # Non-initiation is known even if censoring occurs in interval one.
    x <- regime(x, "baseline", 1, "A", calibrate = TRUE, include_baseline = TRUE,
                calibration_type = "relative", calibration_target = 17 / 63)
    x <- target(x, "both", "baseline")
    fit <- run_rtmle(model_formula(x), targets = "both")
    info <- fit$incremental$both$baseline[[1]]
    expect_equal(info$benchmark, .5 + .5 * .4, tolerance = 1e-6)
    expect_equal(info$benchmark_ic, 1 - d$A_0 + d$A_0 *
                 (.4 + (d$l != 1) / .8 * ((d$i != 1 & d$A_1 == 0) - .4)) - .7,
                 tolerance = 1e-6)
    expect_equal(info$departure_risk, 1 / 3 + 2 / 3 * .8 / 3, tolerance = 1e-6)
    expect_equal(info$delta, .5, tolerance = 1e-6)
    expect_equal(fit$estimate$Main_analysis[Target == "both", Estimate],
                 .8 * (.5 / 3 + 2 / 3 * (.2 / 3 + 2 * .8 / 3)), tolerance = 1e-6)
    expect_lt(max(abs(c(info$departure_scores, info$outcome_scores, info$residual))), 1e-7)
})

test_that("ranger estimates the probability of one even if the first subject is uncensored", {
    skip_if_not_installed("ranger")
    d <- data.table::data.table(x = rep(0:1, each = 4), y = rep(c(1, 1, 1, 0), 2))
    fit <- learn_ranger("y ~ x", d, d, replace = FALSE, sample.fraction = 1,
                        num.trees = 2, num.threads = 1)
    expect_equal(fit$predicted_values, rep(.75, 8))
})

test_that("a common multiplier shifts initiation and continuation until first departure", {
    id <- seq_len(400)
    a <- rep(0:1, each = 200)
    b <- rep(c(0, 1, 0, 1), c(150, 50, 100, 100))
    y <- rep(rep(0:1, 4), c(120, 30, 20, 30, 80, 20, 40, 60))
    x <- rtmle_init(0:2, "id", name_outcome = "Y")
    x <- add_wide_data(x, outcome_data = data.frame(id, Y_1 = 0, Y_2 = y),
                       timevar_data = list(A = data.frame(id, A_0 = a, A_1 = b)))
    x <- prepare_rtmle_data(x)
    x <- protocol(x, "usual", 1, "A", delta = 1, include_baseline = TRUE)
    x <- regime(x, "half", 1, "A", delta = .5, include_baseline = TRUE)
    x <- regime(x, "absolute", 1, "A", calibrate = TRUE, include_baseline = TRUE,
                calibration_target = 5 / 9, odds = "adherence")
    x <- regime(x, "relative", 1, "A", calibrate = TRUE, include_baseline = TRUE,
                calibration_type = "relative", calibration_target = 7 / 27)
    x <- target(x, "risk", names(x$regimes))
    x <- target(x, "group", "relative", treatment_group = 1)
    fit <- run_rtmle(model_formula(x))
    # Departure probability is 1/3 at each decision while still adherent.
    # Among non-initiators the probability of later treatment stays at 1/4.
    m1 <- (.2 + 2 * .6) / 3
    risk <- summary(fit, targets = "risk")[Target_parameter == "Risk"]
    expect_equal(risk$Estimate, c(mean(y), rep((.3 + 2 * m1) / 3, 3)), tolerance = 1e-6)
    expect_equal(risk$delta, c(1, .5, 2, .5), tolerance = 1e-6)
    expect_equal(fit$IC$risk$usual[[1]], y - mean(y), tolerance = 1e-6)
    info <- fit$incremental$risk$relative[[1]]
    expect_equal(info$benchmark, .75)
    expect_equal(info$benchmark_ic, (1 - a * b) - .75)
    expect_equal(info$departure_risk, 5 / 9, tolerance = 1e-6)
    expect_equal(fit$incremental$group$relative[[1]]$benchmark, .5)

    # Gradients of the two shifted departure probabilities at fixed delta.
    dq0 <- 8 / 9 * (.5 - a)
    dq1 <- 8 / 9 * 2 * a * (.5 - b)
    dz <- 2 / 3 * (dq0 + dq1)
    dy <- 2 / 3 * (1 - a) * (y - .3) +
        2 / 3 * (4 * a * (1 + b) / 3 * (y - .2 - .4 * b)) +
        (.3 - m1) * dq0 - 2 / 3 * .4 * dq1
    dlog <- (20 / 27 * info$benchmark_ic - dz) / (8 / 27)
    slope <- 2 / 9 * (.3 - m1 - 2 / 3 * .4)
    expect_equal(fit$IC$risk$half[[1]], dy, tolerance = 1e-6)
    expect_equal(info$delta_ic, .5 * dlog, tolerance = 1e-6)
    expect_equal(fit$IC$risk$relative[[1]], dy + slope * dlog, tolerance = 1e-6)
    expect_equal(fit$incremental$risk$absolute[[1]]$delta_ic, 2 * dz / (8 / 27),
                 tolerance = 1e-6)
})

test_that("baseline alone can be calibrated, including within a treatment group", {
    id <- seq_len(400)
    a <- rep(0:1, each = 200)
    y <- rep(c(0, 1, 0, 1), c(160, 40, 80, 120))
    x <- rtmle_init(0:1, "id", name_outcome = "Y")
    x <- add_wide_data(x, outcome_data = data.frame(id, Y_1 = y),
                       timevar_data = list(A = data.frame(id, A_0 = a)))
    x <- prepare_rtmle_data(x)
    x <- regime(x, "off", 0, "A", calibrate = TRUE, include_baseline = TRUE,
                calibration_type = "relative", calibration_target = .5)
    x <- target(x, "all", "off")
    x <- target(x, "treated", "off", treatment_group = 1)
    fit <- run_rtmle(model_formula(x))
    info <- fit$incremental$all$off[[1]]
    expect_equal(info$benchmark, .5)
    expect_equal(info$delta, 1 / 3, tolerance = 1e-6)
    expect_equal(info$departure_risk, .25, tolerance = 1e-6)
    expect_equal(fit$incremental$treated$off[[1]]$benchmark, 1)
    expect_equal(fit$incremental$treated$off[[1]]$delta, 1, tolerance = 1e-6)
    d0 <- 2 * (1 - a) * (y - .2)
    d1 <- 2 * a * (y - .6)
    expect_equal(fit$IC$all$off[[1]], .75 * d0 + .25 * d1 + .2 * (a - .5),
                 tolerance = 1e-6)
    expect_equal(fit$IC$treated$off[[1]], (d0 + d1) / 2, tolerance = 1e-6)
    expect_error(regime(x, "bad", 1, "A", include_baseline = TRUE), "requires delta")
    expect_error(regime(x, "bad", 1, "A", delta = 1, include_baseline = NA), "TRUE or FALSE")
})
