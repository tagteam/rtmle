test_that("transported and calibrated TMLEs agree with the two-decision cell formula", {
    set.seed(12)
    n <- 1800L
    id <- seq_len(n)
    S <- rbinom(n, 1, 0.4)
    A_0 <- rbinom(n, 1, 0.5)
    C1 <- rbinom(n, 1, 0.12 + 0.10 * A_0)
    Y1 <- rbinom(n, 1, 0.12)
    D1 <- (1L - Y1) * rbinom(n, 1, 0.08)
    A1 <- rbinom(n, 1, 0.2 + 0.20 * S + 0.22 * A_0)
    C2 <- rbinom(n, 1, 0.2 - 0.08 * A1)
    Y2 <- rbinom(n, 1, 0.45 - 0.20 * A1)
    risk <- C1 + Y1 + D1 == 0L
    C_1 <- ifelse(C1 == 1, "censored", "uncensored")
    C_2 <- ifelse(risk, ifelse(C2 == 1, "censored", "uncensored"), NA)
    Y_1 <- ifelse(C1 == 0, Y1, NA)
    D_1 <- ifelse(C1 == 0, D1, NA)
    Y_2 <- ifelse(C1 == 1 | (risk & C2 == 1), NA, ifelse(risk, Y2, Y1))
    A_1 <- ifelse(risk, A1, NA)
    x <- rtmle_init(0:2, "id", name_outcome = "Y", name_competing = "D",
                    name_censoring = "C", minority_threshold = 0)
    x <- add_baseline_data(x, data.frame(id, S))
    x <- add_wide_data(x, data.frame(id, C_1, Y_1, D_1, C_2, Y_2),
                       data.frame(id, A_0, A_1))
    x <- prepare_rtmle_data(x)
    x <- regime(x, "Always", intervention = 1, treatment_variables = "A")
    x <- model_formula(x, exclude_variables = "S", verbose = FALSE)
    x$models$time_1$outcome$Y_2$formula <- "Y_2 ~ A_0 * A_1"
    x$models$time_1$censoring$C_2$formula <- "C_2 ~ A_0 * A_1"

    target <- S == 0
    baseline <- target & A_0 == 1 & C1 == 0
    second <- baseline & risk & C2 == 0
    cell_formula <- function(w) {
        average <- function(value, rows) stats::weighted.mean(value[rows], w[rows])
        continuation <- average(risk, baseline)
        benchmark <- sum(vapply(0:1, function(a) {
            average(A_0 == a, target) *
                average(risk & A1 == 0, target & A_0 == a & C1 == 0)
        }, numeric(1)))
        p <- average(A1 == 0, !target & risk & A_0 == 1)
        q <- 0.8 * benchmark / continuation
        early <- average(Y1, baseline)
        y0 <- average(Y2, second & A1 == 0)
        y1 <- average(Y2, second & A1 == 1)
        c(transported = early + continuation * (p * y0 + (1 - p) * y1),
          calibrated = early + continuation * (q * y0 + (1 - q) * y1),
          benchmark = benchmark,
          delta = (q / (1 - q)) / (p / (1 - p)))
    }

    fit <- run_transport_tmle(x, "S", "A", alpha = 20)
    weights <- rep(1 / n, n)
    plugin <- cell_formula(weights)
    expect_identical(rownames(fit$estimate), c("transported", "calibrated"))
    expect_identical(rownames(fit$benchmark), "benchmark")
    estimates <- rbind(fit$estimate, fit$benchmark, fit$delta)
    expect_equal(stats::setNames(estimates$estimate, rownames(estimates)),
                 plugin, tolerance = 1e-6)
    uncalibrated <- run_transport_tmle(x, "S", "A")
    expect_identical(rownames(uncalibrated$estimate), "transported")
    expect_null(uncalibrated$benchmark)
    expect_null(uncalibrated$delta)
    expect_equal(uncalibrated$estimate["transported", "estimate"],
                 unname(plugin["transported"]), tolerance = 1e-6)
    expect_lt(max(abs(unlist(fit$scores))), 1e-7)
    expect_lt(abs(fit$calibration_residual), 1e-7)

    risk_estimates <- rbind(fit$estimate, fit$benchmark)
    margin <- qnorm(0.975) * risk_estimates$standard_error
    expect_equal(risk_estimates$lower, pmax(0, risk_estimates$estimate - margin))
    expect_equal(risk_estimates$upper, pmin(1, risk_estimates$estimate + margin))
    delta <- fit$delta$estimate
    delta_margin <- qnorm(0.975) * fit$delta$standard_error / delta
    expect_equal(unlist(fit$delta[c("lower", "upper")], use.names = FALSE),
                 delta * exp(c(-1, 1) * delta_margin))

    # Check target, source and censored observations by perturbing their masses.
    for (i in c(which(second & A1 == 0)[1], which(!target & risk & A_0 == 1)[1],
                which(target & C1 == 1)[1], which(target & A_0 == 0)[1])) {
        perturbed <- (1 - 1e-6) * weights
        perturbed[i] <- perturbed[i] + 1e-6
        expect_equal(fit$eif[i, ], (cell_formula(perturbed) - plugin) / 1e-6,
                     tolerance = 1e-4)
    }
})

test_that("the odds multiplier stops after the first dropout", {
    set.seed(19)
    n <- 900L
    S <- rbinom(n, 1, 0.4)
    A_1 <- rbinom(n, 1, 0.4 + 0.25 * S)
    A_2 <- rbinom(n, 1, 0.35 + 0.2 * S + 0.2 * A_1)
    Y_3 <- rbinom(n, 1, 0.45 - 0.1 * A_1 - 0.2 * A_2)
    d <- rbind(data.frame(S, A_1, A_2, Y_3, A_0 = 0),
               data.frame(S, A_1, A_2, Y_3, A_0 = 1))
    d$id <- seq_len(nrow(d))
    d$Y_1 <- d$Y_2 <- 0L
    x <- rtmle_init(0:3, "id", name_outcome = "Y", minority_threshold = 0)
    x <- add_baseline_data(x, d[c("id", "S")])
    x <- add_wide_data(x, d[c("id", "Y_1", "Y_2", "Y_3")],
                       d[c("id", "A_0", "A_1", "A_2")])
    x <- prepare_rtmle_data(x)
    x <- regime(x, "Always", intervention = 1, treatment_variables = "A")
    x <- model_formula(x, exclude_variables = "S", verbose = FALSE)
    x$models$time_2$outcome$Y_3$formula <- "Y_3 ~ A_1 * A_2"

    fit <- run_transport_tmle(x, "S", "A", alpha = 25)
    benchmark <- mean((A_1 * A_2 == 0)[S == 0])
    p1 <- mean(A_1[S == 1] == 0)
    p2 <- vapply(0:1, function(a) mean(A_2[S == 1 & A_1 == a] == 0), numeric(1))
    q <- function(p, delta) plogis(qlogis(p) + log(delta))
    dropout <- function(delta) 1 - (1 - q(p1, delta)) * (1 - q(p2[2], delta))
    delta <- uniroot(function(d) dropout(d) - 0.75 * benchmark, c(0.001, 10),
                     tol = 1e-10)$root
    outcome <- tapply(Y_3[S == 0], list(A_1[S == 0], A_2[S == 0]), mean)
    risk <- function(delta) {
        q1 <- q(p1, delta)
        q2 <- q(p2[2], delta)
        q1 * sum(outcome[1, ] * c(p2[1], 1 - p2[1])) +
            (1 - q1) * sum(outcome[2, ] * c(q2, 1 - q2))
    }
    expect_equal(c(fit$estimate$estimate, fit$benchmark$estimate, fit$delta$estimate),
                 c(risk(1), risk(delta), benchmark, delta), tolerance = 1e-6)
})
