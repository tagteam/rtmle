# Draw once so the same individuals can be followed under several interventions.
draw_population <- function(n, setting = "original") {
    data.frame(L_0 = if (setting == "normal") rnorm(n) else runif(n, -1, 1),
               u0 = runif(n), c1 = runif(n), y1 = runif(n),
               l1 = if (setting == "normal") rnorm(n) else runif(n),
               u1 = runif(n), combo = runif(n), c2 = runif(n), y2 = runif(n))
}

# Departure occurs when U <= delta * (1 - g) / (g + delta * (1 - g)).
departure_cutoff <- function(u, g) (u / (1 - u)) * (g / (1 - g))

data_generating_mechanism <- function(n, setting = c("original", "normal"),
                                      intervention = c("observed", "never", "always",
                                                       "baseline", "followup", "SGLT2", "DPP4"),
                                      delta = 1, calibration_target = NULL,
                                      censoring = intervention == "observed",
                                      dual = intervention %in% c("SGLT2", "DPP4"),
                                      population = draw_population(n, setting)) {
    setting <- match.arg(setting)
    intervention <- match.arg(intervention)
    n <- nrow(population)
    L_0 <- population$L_0
    cutoff0 <- departure_cutoff(population$u0, plogis(-0.2 + 0.9 * L_0))
    if (!is.null(calibration_target)) delta <- 0
    A_0 <- switch(intervention,
        observed = as.integer(cutoff0 > 1),
        baseline = as.integer(cutoff0 > delta),
        never =, DPP4 = rep(0L, n),
        rep(1L, n))

    lost <- censoring & population$c1 < plogis(-2 + 0.6 * L_0 + 0.8 * A_0)
    C_1 <- ifelse(lost, "censored", "uncensored")
    Y_1 <- as.integer(population$y1 < plogis(-2.5 + 0.6 * L_0 - 0.35 * A_0))
    Y_1[lost] <- NA_integer_

    # Only uncensored survivors reach the second treatment decision.
    i <- which(Y_1 == 0L)
    l0 <- L_0[i]
    a0 <- A_0[i]
    eta <- -0.1 + 0.7 * l0 - 0.6 * a0
    l1 <- if (setting == "normal") eta + population$l1[i] else as.integer(population$l1[i] < plogis(eta))
    L_1 <- rep(NA_real_, n)
    L_1[i] <- l1

    if (dual) {
        s <- plogis(-1.5 + 1.9 * a0 - .3 * l1)
        d <- pmin(1 - s, plogis(.25 - 1.9 * a0 + .25 * l1))
        g <- ifelse(a0 == 1, s, d)
    } else {
        g <- plogis(-0.9 + 0.5 * l0 + 1.6 * a0 + 0.6 * l1)
    }
    cutoff1 <- departure_cutoff(population$u1[i], g)
    if (!is.null(calibration_target)) {
        # Under full adherence, find the first multiplier causing departure.
        cutoff <- rep(Inf, n)
        cutoff[i] <- cutoff1
        if (intervention == "baseline") cutoff <- pmin(cutoff0, cutoff)
        multiplier <- unname(quantile(cutoff, calibration_target, type = 1))
        if (!is.finite(multiplier)) stop("Unattainable departure risk.")
        return(multiplier)
    }

    if (dual) {
        # Among departures, sample the other drug alone, both, or neither.
        adhere <- cutoff1 > delta
        other <- ifelse(a0 == 1, d, s) / (1 - g)
        u <- population$combo[i]
        both <- u >= other & u < other + (1 - other) * plogis(-.4 + .8 * l1)
        s1 <- as.integer(ifelse(adhere, a0 == 1, both | (u < other & a0 == 0)))
        d1 <- as.integer(ifelse(adhere, a0 == 0, both | (u < other & a0 == 1)))
        p_c <- plogis(-2 + .4 * l0 + .3 * a0 + .6 * l1 + .7 * s1 - .5 * d1)
        p_y <- plogis(-1 + .8 * l0 - .3 * a0 + .9 * l1 - .7 * s1 - .2 * d1)
    } else {
        # After non-initiation, treatment follows its observed conditional law.
        a1 <- switch(intervention,
            never = rep(0L, length(i)), always = rep(1L, length(i)),
            as.integer(cutoff1 > ifelse(a0 == 1, delta, 1)))
        p_c <- plogis(-2.2 + .4 * l0 + .3 * a0 + .6 * l1 + .8 * a1)
        p_y <- plogis(-1 + .8 * l0 - .4 * a0 + .9 * l1 - .6 * a1)
    }

    lost <- censoring & population$c2[i] < p_c
    C_2 <- rep(NA_character_, n)
    C_2[i] <- ifelse(lost, "censored", "uncensored")
    Y_2 <- rep(NA_integer_, n)
    Y_2[i[!lost]] <- as.integer(population$y2[i][!lost] < p_y[!lost])
    out <- data.frame(id = seq_len(n), L_0, C_1, Y_1, L_1, C_2, Y_2)
    if (dual) {
        out$SGLT2_0 <- A_0
        out$DPP4_0 <- 1L - A_0
        out$SGLT2_1 <- out$DPP4_1 <- NA_integer_
        out$SGLT2_1[i] <- s1
        out$DPP4_1[i] <- d1
    } else {
        out$A_0 <- A_0
        out$A_1 <- NA_integer_
        out$A_1[i] <- a1
    }
    out
}

mortality <- function(d, among = TRUE) {
    died <- d$Y_1 == 1 | d$Y_2 == 1
    mean(died[among])
}

true_initiator_risks <- function(population, dgm) {
    observed <- dgm(population = population)
    never <- dgm(population = population, intervention = "never")
    always <- dgm(population = population, intervention = "always")

    initiators <- observed$A_0 == 1
    risk_never <- mortality(never, initiators)
    risk_always <- mortality(always, initiators)
    c(risk_never = risk_never, risk_always = risk_always,
      RD_always_minus_never = risk_always - risk_never)
}

true_incremental <- function(population, dgm, policy, include_baseline) {
    observed <- dgm(population = population, censoring = FALSE)
    benchmark <- with(observed, if (include_baseline) {
        mean(A_0 == 0 | (Y_1 == 0 & A_1 == 0))
    } else {
        mean(Y_1 == 0 & A_1 != A_0)
    })
    goal <- (1 - policy$reduction) * benchmark
    plan <- if (include_baseline) "baseline" else "followup"
    cohort <- function(delta) dgm(population = population, intervention = plan, delta = delta)
    delta <- dgm(population = population, intervention = plan, calibration_target = goal)
    usual <- mortality(cohort(1))
    fixed <- mortality(cohort(policy$delta))
    calibrated <- mortality(cohort(delta))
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
