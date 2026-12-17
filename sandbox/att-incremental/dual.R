# At baseline SGLT2_0 = 1 - DPP4_0. At follow-up both drugs can vary.
dual_mechanism <- function(dgm) {
    list(
        baseline = dgm$baseline, g0 = dgm$g0, l1 = dgm$l1, censor1 = dgm$censor1,
        g1 = function(s0, l1) {
            s <- plogis(-1.5 + 1.9 * s0 - .3 * l1)
            d <- plogis(.25 - 1.9 * s0 + .25 * l1)
            both <- (1 - s - d) * plogis(-.4 + .8 * l1)
            cbind(SGLT2 = s, DPP4 = d, both = both, neither = 1 - s - d - both)
        },
        censor2 = function(l0, s0, l1, s1, d1)
            plogis(-2 + .4 * l0 + .3 * s0 + .6 * l1 + .7 * s1 - .5 * d1),
        outcome = function(l0, s0, l1, s1, d1)
            plogis(-1 + .8 * l0 - .3 * s0 + .9 * l1 - .7 * s1 - .2 * d1)
    )
}

simulate_dual <- function(rep_id, n, dgm) {
    L_0 <- dgm$baseline(n)
    SGLT2_0 <- rbinom(n, 1, dgm$g0(L_0))
    DPP4_0 <- 1L - SGLT2_0
    L_1 <- rbinom(n, 1, dgm$l1(L_0, SGLT2_0))
    g <- dgm$g1(SGLT2_0, L_1)
    u <- runif(n)
    s_only <- u < g[, "SGLT2"]
    d_only <- !s_only & u < g[, "SGLT2"] + g[, "DPP4"]
    both <- !s_only & !d_only & u < 1 - g[, "neither"]
    SGLT2_1 <- as.integer(s_only | both)
    DPP4_1 <- as.integer(d_only | both)
    Y_2 <- rbinom(n, 1, dgm$outcome(L_0, SGLT2_0, L_1, SGLT2_1, DPP4_1))
    lost1 <- runif(n) < dgm$censor1(L_0, SGLT2_0)
    lost2 <- runif(n) < dgm$censor2(L_0, SGLT2_0, L_1, SGLT2_1, DPP4_1)
    C_1 <- ifelse(lost1, "censored", "uncensored")
    C_2 <- ifelse(lost1, NA_character_, ifelse(lost2, "censored", "uncensored"))
    Y_1 <- ifelse(lost1, NA_integer_, 0L)
    L_1[lost1] <- SGLT2_1[lost1] <- DPP4_1[lost1] <- NA_integer_
    Y_2[lost1 | lost2] <- NA_integer_
    list(rep_id = rep_id, data = data.frame(id = seq_len(n), L_0, SGLT2_0, DPP4_0,
                                             C_1, Y_1, L_1, SGLT2_1, DPP4_1, C_2, Y_2))
}

# Integrate over L_1 and all four combinations under continued follow-up.
# For each L_1, the action probabilities are constant across L_0.
true_dual <- function(l0, dgm, policy) {
    arm <- function(drug) {
        s0 <- as.integer(drug == "SGLT2")
        p <- dgm$l1(l0, s0)
        mass <- c(mean(1 - p), mean(p))
        g <- dgm$g1(s0, 0:1)
        # Reweight the three deviations equally, preserving their relative odds.
        q <- function(delta) {
            tilted <- g * delta
            tilted[, drug] <- g[, drug]
            tilted / rowSums(tilted)
        }
        departure <- function(delta) sum(mass * (1 - q(delta)[, drug]))
        root <- uniroot(function(x) departure(exp(x)) - policy[[drug]], c(-20, 20), tol = 1e-11)
        delta <- exp(root$root)
        stopifnot(abs(departure(delta) - policy[[drug]]) < 1e-9)
        risk <- vapply(0:1, function(l1) {
            action_risk <- function(s, d)
                mean((if (l1 == 1) p else 1 - p) * dgm$outcome(l0, s0, l1, s, d))
            sum(q(delta)[l1 + 1L, ] * c(action_risk(1, 0), action_risk(0, 1),
                                       action_risk(1, 1), action_risk(0, 0)))
        }, numeric(1))
        list(risk = sum(risk), delta = delta)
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
