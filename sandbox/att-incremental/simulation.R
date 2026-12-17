# The order within a cohort is L_0, A_0, C_1, L_1, A_1, C_2, Y_2.
# L_1 is affected by A_0 and confounds the effect of A_1 on Y_2.
data_generating_mechanism <- function() {
    list(
        baseline = function(n) runif(n, -1, 1),
        g0 = function(l0) plogis(-0.2 + 0.9 * l0),
        l1 = function(l0, a0) plogis(-0.1 + 0.7 * l0 - 0.6 * a0),
        g1 = function(l0, a0, l1) plogis(-0.9 + 0.5 * l0 + 1.6 * a0 + 0.6 * l1),
        censor1 = function(l0, a0) plogis(-2 + 0.6 * l0 + 0.8 * a0),
        censor2 = function(l0, a0, l1, a1) {
            plogis(-2.2 + 0.4 * l0 + 0.3 * a0 + 0.6 * l1 + 0.8 * a1)
        },
        outcome = function(l0, a0, l1, a1) {
            plogis(-1 + 0.8 * l0 - 0.4 * a0 + 0.9 * l1 - 0.6 * a1)
        }
    )
}

simulate_cohort_data <- function(rep_id, n, dgm) {
    L_0 <- dgm$baseline(n)
    A_0 <- rbinom(n, 1, dgm$g0(L_0))
    L_1 <- rbinom(n, 1, dgm$l1(L_0, A_0))
    A_1 <- rbinom(n, 1, dgm$g1(L_0, A_0, L_1))
    Y_2 <- rbinom(n, 1, dgm$outcome(L_0, A_0, L_1, A_1))
    lost1 <- rbinom(n, 1, dgm$censor1(L_0, A_0)) == 1
    lost2 <- rbinom(n, 1, dgm$censor2(L_0, A_0, L_1, A_1)) == 1
    C_1 <- ifelse(lost1, "censored", "uncensored")
    C_2 <- ifelse(lost1, NA_character_, ifelse(lost2, "censored", "uncensored"))

    # Apply censoring to the fully generated trajectories.
    Y_1 <- ifelse(lost1, NA_integer_, 0L)
    L_1[lost1] <- A_1[lost1] <- NA_integer_
    Y_2[lost1 | lost2] <- NA_integer_
    list(rep_id = rep_id,
         data = data.frame(id = seq_len(n), L_0, A_0, L_1, A_1, C_1, C_2, Y_1, Y_2))
}

# Integrate the binary variables exactly given the simulated L_0.
mix <- function(p, zero, one) (1 - p) * zero + p * one

true_initiator_risks <- function(l0, dgm) {
    # Weighting by g0 gives the distribution of L_0 among initiators.
    risk <- function(a) {
        y <- mix(dgm$l1(l0, a), dgm$outcome(l0, a, 0, a), dgm$outcome(l0, a, 1, a))
        weighted.mean(y, dgm$g0(l0))
    }
    never <- risk(0)
    always <- risk(1)
    c(risk_never = never, risk_always = always, RD_always_minus_never = always - never)
}

true_incremental <- function(l0, dgm, policy, include_baseline) {
    # delta multiplies the odds of A = 0 while still on the all-ones plan.
    shift <- function(g, delta) g / (g + delta * (1 - g))
    g0 <- dgm$g0(l0)
    l_off <- dgm$l1(l0, 0)
    l_on <- dgm$l1(l0, 1)
    g10 <- dgm$g1(l0, 1, 0)
    g11 <- dgm$g1(l0, 1, 1)
    initiation <- function(delta) if (include_baseline) shift(g0, delta) else 1
    departure <- function(delta) {
        continuation <- mix(l_on, shift(g10, delta), shift(g11, delta))
        mean(1 - initiation(delta) * continuation)
    }

    # The default observed benchmark counts a switch from either initial
    # treatment for follow-up only, and any departure from (1,1) otherwise.
    benchmark <- if (include_baseline) {
        departure(1)
    } else {
        start_later <- mix(l_off, dgm$g1(l0, 0, 0), dgm$g1(l0, 0, 1))
        stop_later <- 1 - mix(l_on, g10, g11)
        mean(mix(g0, start_later, stop_later))
    }
    goal <- (1 - policy$reduction) * benchmark
    root <- uniroot(function(log_delta) departure(exp(log_delta)) - goal,
                    c(-20, 20), tol = 1e-11)
    delta <- exp(root$root)
    stopifnot(abs(departure(delta) - goal) < 1e-9)

    # After non-initiation, A_1 follows the original treatment law.
    risk <- function(delta) {
        given_history <- function(a0, l1) {
            g <- dgm$g1(l0, a0, l1)
            q <- if (a0 == 1) shift(g, delta) else g
            mix(q, dgm$outcome(l0, a0, l1, 0), dgm$outcome(l0, a0, l1, 1))
        }
        on <- mix(l_on, given_history(1, 0), given_history(1, 1))
        if (!include_baseline) return(mean(on))
        off <- mix(l_off, given_history(0, 0), given_history(0, 1))
        mean(mix(initiation(delta), off, on))
    }
    usual <- risk(1)
    fixed <- risk(policy$delta)
    calibrated <- risk(delta)
    c(risk_usual = usual, risk_fixed = fixed, risk_calibrated = calibrated,
      RD_fixed = fixed - usual, RD_calibrated = calibrated - usual,
      delta = delta, benchmark = benchmark, calibration_target = goal)
}

load_local_rtmle <- function(path, compile = NA) {
    if (!pkgload::is_dev_package("rtmle")) {
        pkgload::load_all(path, export_all = FALSE, helpers = FALSE,
                          attach_testthat = FALSE, compile = compile, quiet = TRUE)
    }
    stopifnot("include_baseline" %in% names(formals(rtmle::regime)))
}

fit_replicate <- function(cohort, method, policy = NULL) {
    d <- cohort$data
    x <- rtmle::rtmle_init(0:2, "id", name_outcome = "Y", name_censoring = "C")
    x <- rtmle::add_wide_data(x, outcome_data = d[c("id", "Y_1", "Y_2", "C_1", "C_2")],
        timevar_data = list(A = d[c("id", "A_0", "A_1")], L = d[c("id", "L_0", "L_1")]))
    x <- rtmle::prepare_rtmle_data(x)
    if (method == "outcome_risk_among_initiators") {
        x <- rtmle::regime(x, "never", 0, "A")
        x <- rtmle::regime(x, "always", 1, "A")
        x <- rtmle::target(x, "outcome_risk_among_initiators", c("never", "always"), treatment_group = 1)
    } else {
        baseline <- method == "baseline"
        x <- rtmle::regime(x, "usual", 1, "A", delta = 1, include_baseline = baseline)
        x <- rtmle::regime(x, "fixed", 1, "A", delta = policy$delta, include_baseline = baseline)
        x <- rtmle::regime(x, "calibrated", 1, "A", include_baseline = baseline,
                           calibrate = TRUE, calibration_type = "relative",
                           calibration_reference = "observed", calibration_target = policy$reduction)
        x <- rtmle::target(x, method, c("usual", "fixed", "calibrated"))
    }
    # Here L_1 is measured before the second treatment decision.
    x <- rtmle::model_formula(x, inclusion_rules = list("^A_1$" = "L_1"))
    fit <- tryCatch(rtmle::run_rtmle(x, time_horizon = 2, learner = "learn_glm"),
                    error = identity)
    if (inherits(fit, "error")) {
        return(data.frame(method, rep_id = cohort$rep_id, parameter = NA_character_,
                          estimate = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_,
                          error = conditionMessage(fit)))
    }
    tab <- as.data.frame(summary(fit))
    tab <- tab[tab$Target_parameter %in% c("Risk", "Risk_difference"), ]
    parameter <- ifelse(tab$Target_parameter == "Risk", paste0("risk_", tab$Regime),
                        if (method == "outcome_risk_among_initiators") "RD_always_minus_never" else paste0("RD_", tab$Regime))
    out <- data.frame(parameter, estimate = tab$Estimate, se = tab$Standard_error,
                      lower = tab$Lower, upper = tab$Upper)
    if (method != "outcome_risk_among_initiators") {
        info <- fit$incremental[[method]]$calibrated$time_horizon_2
        stopifnot(abs(info$residual) <= 1e-7)
        estimate <- c(info$delta, info$benchmark, info$calibration_target)
        benchmark_se <- sd(info$benchmark_ic) / sqrt(nrow(d))
        se <- c(info$delta_se, benchmark_se, (1 - policy$reduction) * benchmark_se)
        out <- rbind(out, data.frame(parameter = c("delta", "benchmark", "calibration_target"),
                                    estimate, se, lower = estimate - qnorm(.975) * se,
                                    upper = estimate + qnorm(.975) * se))
    }
    data.frame(method, rep_id = cohort$rep_id, out, error = NA_character_)
}

performance <- function(fits, truth) {
    valid <- fits[is.na(fits$error), ]
    if (!nrow(valid)) stop("All fits failed. First error: ", fits$error[1])
    stopifnot(setequal(unique(valid$parameter), names(truth)),
              !anyDuplicated(valid[c("rep_id", "parameter")]))
    total <- length(unique(fits$rep_id))
    do.call(rbind, lapply(names(truth), function(key) {
        value <- truth[[key]]
        z <- valid[valid$parameter == key, ]
        z <- z[is.finite(z$estimate) & is.finite(z$se) & is.finite(z$lower) & is.finite(z$upper), ]
        coverage <- mean(z$lower <= value & value <= z$upper)
        bias <- mean(z$estimate) - value
        data.frame(method = fits$method[1], parameter = key, truth = value,
                   mean_estimate = mean(z$estimate), bias, abs_bias = abs(bias),
                   mean_se = mean(z$se), empirical_se = sd(z$estimate), coverage,
                   coverage_mcse = sqrt(coverage * (1 - coverage) / nrow(z)),
                   n_success = nrow(z), n_failed = total - nrow(z))
    }))
}

plot_estimates <- function(fits, truth, title) {
    keep <- is.na(fits$error) & is.finite(fits$estimate) & fits$parameter %in% names(truth)
    estimates <- fits[keep, ]
    estimates$parameter <- factor(estimates$parameter, levels = names(truth))
    reference <- data.frame(
        parameter = factor(names(truth), levels = names(truth)),
        truth = unname(truth)
    )

    ggplot2::ggplot(estimates, ggplot2::aes(x = "", y = estimate)) +
        ggplot2::geom_boxplot(width = 0.45) +
        ggplot2::geom_hline(data = reference, ggplot2::aes(yintercept = truth),
                            colour = "#0072B2", linetype = "dashed") +
        ggplot2::facet_wrap(ggplot2::vars(parameter), scales = "free_y") +
        ggplot2::labs(title = title, subtitle = "Dashed line shows the reference value",
                      x = NULL, y = "Estimate") +
        ggplot2::theme_minimal() +
        ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                       panel.grid.major.x = ggplot2::element_blank())
}
