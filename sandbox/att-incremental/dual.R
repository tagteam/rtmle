true_dual <- function(population, dgm, policy) {
    arm <- function(drug) {
        delta <- dgm(population = population, intervention = drug, calibration_target = policy[[drug]])
        d <- dgm(population = population, intervention = drug, delta = delta)
        list(risk = mortality(d), delta = delta)
    }
    s <- arm("SGLT2")
    d <- arm("DPP4")
    c(risk_SGLT2 = s$risk, risk_DPP4 = d$risk, RD_SGLT2_minus_DPP4 = s$risk - d$risk,
      delta_SGLT2 = s$delta, delta_DPP4 = d$delta)
}

fit_dual <- function(cohort, policy) {
    d <- cohort$data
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
                       calibrate = TRUE, calibration_target = policy[["SGLT2"]])
    x <- rtmle::regime(x, "DPP4", intervention = "DPP4_only",
                       calibrate = TRUE, calibration_target = policy[["DPP4"]])
    x <- rtmle::target(x, "dual", c("DPP4", "SGLT2"))
    x <- rtmle::model_formula(x, inclusion_rules = list("^SGLT2_1 DPP4_1$" = "L_1"))
    fit <- tryCatch(rtmle::run_rtmle(x, time_horizon = 2, learner = "learn_glm"),
                    error = identity)
    if (inherits(fit, "error")) {
        return(data.frame(method = "dual", rep_id = cohort$rep_id, parameter = NA_character_,
                          estimate = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_,
                          error = conditionMessage(fit)))
    }
    # summary() uses the paired influence curves for the risk difference.
    tab <- as.data.frame(summary(fit))
    tab <- tab[tab$Target_parameter %in% c("Risk", "Risk_difference"), ]
    parameter <- ifelse(tab$Target_parameter == "Risk", paste0("risk_", tab$Regime),
                        "RD_SGLT2_minus_DPP4")
    out <- data.frame(parameter, estimate = tab$Estimate, se = tab$Standard_error,
                      lower = tab$Lower, upper = tab$Upper)
    for (drug in drugs) {
        info <- fit$incremental$dual[[drug]]$time_horizon_2
        stopifnot(abs(info$departure_risk - policy[[drug]]) <= 1e-7)
        out <- rbind(out, data.frame(parameter = paste0("delta_", drug), estimate = info$delta,
            se = info$delta_se, lower = info$delta - qnorm(.975) * info$delta_se,
            upper = info$delta + qnorm(.975) * info$delta_se))
    }
    data.frame(method = "dual", rep_id = cohort$rep_id, out, error = NA_character_)
}
