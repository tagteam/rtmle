test_that("a named dynamic plan determines the prescribed action for each person", {
    d <- expand.grid(A_0 = 0:1, A_1 = 0:1, group = 1:4, u = 1:5, v = 1:5)
    d$id <- seq_len(nrow(d))
    d$bleeding_0 <- 0L
    d$bleeding_1 <- as.integer(d$group == 1)
    d$Y_1 <- 0L
    d$Y_2 <- as.integer(d$u <= 1 + 3 * d$A_1)
    d$C_1 <- "uncensored"
    d$C_2 <- ifelse(d$v <= 1 + d$A_1, "censored", "uncensored")
    d$Y_2[d$C_2 == "censored"] <- NA
    x <- rtmle_init(0:2, "id", name_outcome = "Y", name_censoring = "C")
    x <- add_wide_data(x, outcome_data = d[c("id", "Y_1", "Y_2", "C_1", "C_2")],
                       timevar_data = list(A = d[c("id", "A_0", "A_1")],
                                           bleeding = d[c("id", "bleeding_0", "bleeding_1")]))
    x <- prepare_rtmle_data(x)
    x <- regime(x, "plan", 1, "A",
                intervene_function = treat_unless(contra_indication = "bleeding", action = 0),
                adherence_model_strata = "bleeding")
    x <- regime(x, "fixed", intervention = "plan", delta = .25)
    x <- regime(x, "cal", intervention = "plan", calibrate = TRUE, calibration_target = .2)
    x <- target(x, "risk", c("fixed", "cal"))
    fit <- run_rtmle(model_formula(x), time_horizon = 2)
    # P(A_1 = 1) = .75 * .8 + .25 * .2 under either intervention.
    expect_equal(fit$estimate$Main_analysis$Estimate, rep(.2 + .6 * .65, 2), tolerance = 1e-6)
    expect_equal(fit$incremental$risk$cal[[1]]$delta, .25, tolerance = 1e-6)
    expect_equal(fit$regimes$cal$intervention_probs[, "C_2"],
                 ifelse(d$bleeding_1 == 1L, .8, .6), tolerance = 1e-6)
    expect_identical(fit$regimes$cal$adherence_model_strata, "bleeding")
    expect_null(fit$regimes$plan$incremental)
})

test_that("a registered static plan gives the same estimate and influence curve", {
    data(rtmle_object)
    x <- regime(rtmle_object, "named", "Always_A", delta = .5, include_baseline = TRUE)
    x <- regime(x, "direct", 1, "A", delta = .5, include_baseline = TRUE)
    x <- target(x, "risk", c("named", "direct"))
    fit <- run_rtmle(model_formula(x), targets = "risk", time_horizon = 2)
    risks <- summary(fit, targets = "risk")[Target_parameter == "Risk"]
    expect_equal(risks[Regime == "named", Estimate], risks[Regime == "direct", Estimate])
    expect_length(fit$IC$risk$named, 1L)
    expect_equal(fit$IC$risk$named, fit$IC$risk$direct)
    expect_error(regime(x, "bad", "unknown", delta = 1), "Unknown treatment regime")
    expect_error(regime(x, "bad", "named", delta = 1), "non-incremental")
})
