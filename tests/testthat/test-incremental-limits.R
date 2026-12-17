test_that("follow-up odds shifts recover ITT and approach per-protocol risks under censoring", {
    # In either arm P(A_1 = A_0) = 3/4. Risk is .2 off treatment and .8 on.
    d <- expand.grid(A_0 = 0:1, u = 1:4, v = 1:5, c1 = 1:5, c2 = 1:5)
    d$id <- seq_len(nrow(d))
    d$A_1 <- ifelse(d$u == 1, 1 - d$A_0, d$A_0)
    d$C_1 <- ifelse(d$c1 == 1, "censored", "uncensored")
    d$C_2 <- ifelse(d$c2 <= 1 + d$A_1, "censored", "uncensored")
    d$Y_1 <- 0L
    d$Y_2 <- as.integer(d$v <= 1 + 3 * d$A_1)
    d$Y_2[d$C_2 == "censored"] <- NA
    d[d$C_1 == "censored", c("Y_1", "A_1", "C_2", "Y_2")] <- NA
    x <- rtmle_init(0:2, "id", name_outcome = "Y", name_censoring = "C")
    x <- add_wide_data(x, outcome_data = d[c("id", "Y_1", "Y_2", "C_1", "C_2")],
                       timevar_data = list(A = d[c("id", "A_0", "A_1")]))
    x <- prepare_rtmle_data(x)
    for (a in 0:1) {
        plan <- paste0("pp", a)
        x <- regime(x, plan, a, "A")
        x <- regime(x, paste0("itt", a),
                    data.frame(time_node = 0:1, A = factor(c(a, NA), levels = 0:1)))
        x <- regime(x, paste0("usual", a), plan, delta = 1)
        x <- regime(x, paste0("near_pp", a), plan, delta = 1e-8)
        x <- regime(x, paste0("cal", a), plan, calibrate = TRUE, calibration_target = .1)
        x <- regime(x, paste0("cal_near_pp", a), plan, calibrate = TRUE, calibration_target = 1e-5)
    }
    x <- regime(x, "natural", "pp1", delta = 1, include_baseline = TRUE)
    x <- regime(x, "both_near_pp", "pp1", delta = 1e-8, include_baseline = TRUE)
    x <- target(x, "risks", names(x$regimes))
    fit <- run_rtmle(model_formula(x), time_horizon = 2)
    tab <- fit$estimate$Main_analysis
    risk <- setNames(tab$Estimate, tab$Regime)
    pair <- function(prefix) unname(risk[paste0(prefix, 0:1)])
    expect_equal(pair("itt"), c(.35, .65), tolerance = 1e-6)
    expect_equal(pair("pp"), c(.2, .8), tolerance = 1e-6)
    expect_equal(pair("usual"), pair("itt"), tolerance = 1e-6)
    expect_equal(pair("near_pp"), pair("pp"), tolerance = 1e-6)
    expect_equal(pair("cal"), c(.26, .74), tolerance = 1e-6)
    expect_equal(pair("cal_near_pp"), c(.200006, .799994), tolerance = 1e-6)
    rd <- function(prefix) diff(pair(prefix))
    expect_lt(rd("itt"), rd("cal"))
    expect_lt(rd("cal"), rd("pp"))
    expect_equal(unname(risk[c("natural", "both_near_pp")]), c(.5, .8), tolerance = 1e-6)
})
