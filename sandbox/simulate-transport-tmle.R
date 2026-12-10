# Run from the package root with Rscript sandbox/simulate-transport-tmle.R.
if (file.exists("R/run_transport_tmle.R")) {
    pkgload::load_all(quiet = TRUE)
} else {
    library(rtmle)
}

p_source <- function(l0) plogis(-0.15 + 0.75 * l0)
p_a0 <- function(l0) plogis(-0.35 + 0.7 * l0)
p_y1 <- function(l0, a0) plogis(-3 + 0.6 * l0 - 0.3 * a0)
p_d1 <- function(l0, a0) plogis(-3.2 + 0.5 * l0 + 0.4 * a0)
p_l1 <- function(l0, a0) plogis(-0.6 + 0.8 * l0 + 0.7 * a0)
p_stop <- function(s, l0, a0, l1) {
    plogis(0.7 - 1.0 * s + 0.35 * l0 - 0.5 * a0 + (0.7 - 0.4 * s) * l1)
}
p_y2 <- function(l0, a0, l1, a1) plogis(-1.5 + 0.35 * l0 - 0.35 * a0 + 0.55 * l1 - 0.85 * a1)

truth <- function(alpha) {
    h <- expand.grid(l0 = 0:1, a0 = 0:1, l1 = 0:1)
    with(h, {
        w0 <- (1 - p_source(l0)) / (2 * mean(1 - p_source(0:1)))
        w1 <- dbinom(l1, 1, p_l1(l0, a0))
        continuation <- (1 - p_y1(l0, a0)) * (1 - p_d1(l0, a0))
        w <- w0 * w1 * continuation
        benchmark <- sum(w * dbinom(a0, 1, p_a0(l0)) * p_stop(0, l0, a0, l1))
        transported <- a0 == 1
        q <- function(delta) plogis(qlogis(p_stop(1, l0, a0, l1)) + log(delta))
        dropout <- function(delta) sum((w * q(delta))[transported])
        delta <- uniroot(function(d) dropout(d) - (1 - alpha / 100) * benchmark,
                         c(1e-8, 1e4), tol = 1e-12)$root
        risk <- function(delta) sum((w0 * w1 * p_y1(l0, a0) +
            w * (q(delta) * p_y2(l0, a0, l1, 0) +
            (1 - q(delta)) * p_y2(l0, a0, l1, 1)))[transported])
        c(transported = risk(1), calibrated = risk(delta), benchmark = benchmark, delta = delta)
    })
}

simulate_data <- function(n) {
    L0 <- rbinom(n, 1, 0.5)
    S <- rbinom(n, 1, p_source(L0))
    A_0 <- rbinom(n, 1, p_a0(L0))
    C1 <- rbinom(n, 1, plogis(-2 + 0.8 * L0 - 0.5 * A_0))
    Y1 <- rbinom(n, 1, p_y1(L0, A_0))
    D1 <- (1L - Y1) * rbinom(n, 1, p_d1(L0, A_0))
    L_1 <- rbinom(n, 1, p_l1(L0, A_0))
    A_1 <- 1L - rbinom(n, 1, p_stop(S, L0, A_0, L_1))
    C2 <- rbinom(n, 1, plogis(-1.9 + 0.4 * L0 + 0.6 * L_1 - 0.4 * A_1))
    Y2 <- rbinom(n, 1, p_y2(L0, A_0, L_1, A_1))
    at_risk <- C1 + Y1 + D1 == 0
    Y_1 <- ifelse(C1 == 1, NA, Y1)
    D_1 <- ifelse(C1 == 1, NA, D1)
    Y_2 <- ifelse(C1 == 1 | (at_risk & C2 == 1), NA, ifelse(at_risk, Y2, Y1))
    C_1 <- ifelse(C1 == 1, "censored", "uncensored")
    C_2 <- ifelse(at_risk, ifelse(C2 == 1, "censored", "uncensored"), NA)
    A_1[!at_risk] <- L_1[!at_risk] <- NA_integer_
    id <- seq_len(n)
    x <- rtmle_init(0:2, "id", name_outcome = "Y", name_competing = "D",
                    name_censoring = "C")
    x <- add_baseline_data(x, data.frame(id, S, L0))
    x <- add_wide_data(x, data.frame(id, C_1, Y_1, D_1, C_2, Y_2),
                       data.frame(id, A_0, L_1, A_1))
    x <- prepare_rtmle_data(x)
    x <- regime(x, "Always", intervention = 1, treatment_variables = "A")
    x <- model_formula(x, exclude_variables = "S", verbose = FALSE)
    x$models$time_0$outcome$Y_1$formula <- "Y_1 ~ L0 * A_0"
    x
}

run_simulation <- function(reps = 500L, n = 1500L, alpha = 20, seed = 1208L) {
    set.seed(seed)
    actual <- truth(alpha)
    results <- lapply(seq_len(reps), function(i) {
        if (i %% 50L == 0L) message(i, "/", reps)
        tryCatch({
            fit <- run_transport_tmle(simulate_data(n), "S", "A", alpha = alpha)
            data.frame(rbind(fit$estimate, fit$benchmark, fit$delta),
                       score = max(abs(unlist(fit$scores))),
                       residual = fit$calibration_residual)
        }, error = function(e) conditionMessage(e))
    })
    success <- vapply(results, is.data.frame, logical(1))
    if (any(!success)) print(sort(table(unlist(results[!success])), decreasing = TRUE))
    results <- results[success]
    if (!length(results)) stop("All replicates failed.")
    summary <- do.call(rbind, lapply(names(actual), function(parameter) {
        estimate <- vapply(results, function(x) x[parameter, "estimate"], numeric(1))
        se <- vapply(results, function(x) x[parameter, "standard_error"], numeric(1))
        covered <- vapply(results, function(x) {
            actual[[parameter]] >= x[parameter, "lower"] &&
                actual[[parameter]] <= x[parameter, "upper"]
        }, logical(1))
        error <- estimate - actual[[parameter]]
        c(truth = actual[[parameter]], bias = mean(error), empirical_sd = sd(estimate),
          mean_se = mean(se), rmse = sqrt(mean(error^2)),
          coverage = mean(covered))
    }))
    rownames(summary) <- names(actual)
    cat(sum(success), "of", reps, "successful fits at n =", n, "and alpha =", alpha, "\n")
    print(round(summary, 5))
    cat("Maximum absolute score:", max(vapply(results, function(x) x$score[1], numeric(1))), "\n")
    cat("Maximum absolute calibration residual:",
        max(abs(vapply(results, function(x) x$residual[1], numeric(1)))), "\n")
    invisible(summary)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    run_simulation(reps = if (length(args)) as.integer(args[1L]) else 500L)
}
