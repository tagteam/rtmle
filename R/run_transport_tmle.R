#' TMLE for a transported or calibrated treatment policy
#'
#' The intervention sets baseline treatment to `a0` in the target subgroup
#' and transports the source subgroup's subsequent treatment law. Calibration
#' multiplies the odds of first treatment dropout (the first post-baseline
#' action equal to zero) by a common factor. After dropout, treatment continues
#' to follow the source law. Both risks refer to continued follow-up.
#'
#' @param x A discrete-time RTMLE object with prepared data and model formulas.
#'   Run [prepare_rtmle_data()] and [model_formula()] first.
#' @param subgroup Name of a baseline variable coded 0 (target) and 1 (source).
#' @param treatment Name of the binary treatment, without its time suffix.
#' @param alpha Percentage reduction in dropout risk relative to usual care in
#'   the target subgroup. Use `NULL` to fit only the uncalibrated risk.
#' @param a0 Baseline action (0 or 1).
#' @param time_horizon Final outcome node, with at least two treatment decisions.
#' @param learner A single RTMLE learner specification for initial regressions.
#' @param tol Absolute tolerance for the targeting scores and calibration residual.
#' @param maxit Maximum number of targeting sweeps per candidate multiplier.
#' @param delta Multiplier on the source policy's odds of first treatment dropout.
#' @details Outcome and censoring fits use the formulas in `x` with the subgroup
#'   variable removed. Treatment and subgroup models use baseline and time-varying
#'   covariates through the current decision, excluding current treatment.
#'   Current-node covariates must be measured before treatment. The estimator
#'   fits nuisances and targets them in the same sample.
#' @return An object of class `transport_tmle`. The table in `estimate` reports
#'   the target-subgroup outcome risks.
#'
#'   - `transported` is the risk under the transported source policy with
#'     `delta = 1`.
#'   - `calibrated` is the risk under the calibrated policy.
#'
#'   The table in `benchmark` reports the target-subgroup risk of first treatment
#'   dropout under usual care. The table in `delta` reports the multiplier on the
#'   source policy's odds of first treatment dropout needed to reduce that risk
#'   by `alpha` percent. When `alpha = NULL`, `estimate` contains only
#'   `transported`, and `benchmark` and `delta` are `NULL`.
#'
#'   The fit also contains the influence-function matrix `eif` in prepared-data
#'   row order, the targeting scores, and the calibration residual when
#'   requested. Standard errors and
#'   95% Wald confidence intervals are based on the influence functions. Risk
#'   interval bounds are restricted to 0 and 1. The interval for `delta` is
#'   computed on the log scale and transformed back. The dropout targeting
#'   scores are evaluated with the selected multiplier held fixed.
#' @seealso [print.transport_tmle()]
#' @examples
#' set.seed(1208)
#' n <- 1500
#' id <- seq_len(n)
#' L0 <- rbinom(n, 1, 0.5)
#' S <- rbinom(n, 1, plogis(-0.15 + 0.75 * L0))
#' A_0 <- rbinom(n, 1, plogis(-0.35 + 0.7 * L0))
#' censored_1 <- rbinom(n, 1, plogis(-2 + 0.8 * L0 - 0.5 * A_0)) == 1
#'
#' # L_1 is affected by A_0 and measured before A_1.
#' L_1 <- rbinom(n, 1, plogis(-0.6 + 0.8 * L0 + 0.7 * A_0))
#' A_1 <- rbinom(n, 1, plogis(-0.7 + S - 0.35 * L0 + 0.5 * A_0 - 0.7 * L_1))
#' censored_2 <- rbinom(n, 1, plogis(-1.9 + 0.6 * L_1 - 0.4 * A_1)) == 1
#' Y_2 <- rbinom(n, 1, plogis(-1.5 + 0.35 * L0 + 0.55 * L_1 - 0.85 * A_1))
#'
#' # There are no outcome events before the second decision.
#' # Measurements after censoring are missing.
#' C_1 <- ifelse(censored_1, "censored", "uncensored")
#' C_2 <- ifelse(censored_1, NA, ifelse(censored_2, "censored", "uncensored"))
#' Y_1 <- ifelse(censored_1, NA, 0L)
#' Y_2[censored_1 | censored_2] <- NA
#' L_1[censored_1] <- A_1[censored_1] <- NA
#'
#' x <- rtmle_init(0:2, name_id = "id", name_outcome = "Y", name_censoring = "C")
#' x <- add_baseline_data(x, data.frame(id, S, L0))
#' x <- add_wide_data(x, outcome_data = data.frame(id, C_1, Y_1, C_2, Y_2),
#'                    timevar_data = data.frame(id, A_0, L_1, A_1))
#' x <- prepare_rtmle_data(x)
#' x <- regime(x, "Always_A", intervention = 1, treatment_variables = "A")
#' x <- model_formula(x, exclude_variables = "S", verbose = FALSE)
#'
#' # Omit alpha to estimate only the transported outcome risk.
#' fit <- run_transport_tmle(x, subgroup = "S", treatment = "A")
#' print(fit)
#' @md
#' @export
run_transport_tmle <- function(x, subgroup, treatment, alpha = NULL, a0 = 1,
                               time_horizon = max(x$time_grid), learner = "learn_glm",
                               delta,
                               tol = 1e-7, maxit = 100L) {
    d <- x$prepared_data
    n <- NROW(d)
    if (!n || !length(x$models)) stop("Run prepare_rtmle_data() and model_formula() first.")
    K <- time_horizon
    stopifnot(length(K) == 1L, K %in% x$time_grid, K >= 2L,
              length(a0) == 1L, a0 %in% 0:1, length(tol) == 1L, is.finite(tol), tol > 0,
              length(maxit) == 1L, is.finite(maxit), maxit >= 1)
    if (!is.null(alpha)) {
        stopifnot(length(alpha) == 1L, is.finite(alpha), alpha > 0, alpha < 100)
    }
    s <- d[[subgroup]]
    if (length(s) != n || !all(s %in% 0:1) || length(unique(s)) != 2L) {
        stop("The subgroup column must contain both 0 (target) and 1 (source).")
    }
    if (missing(delta)) {
        delta <- 1
    }
    target <- s %in% 0
    rho <- mean(target)
    learner <- parse_learners(learner)
    if (learner$name == "superlearn") stop("Supply a single learner.")
    bounds <- x$tuning_parameters$prediction_range
    bound <- function(p) pmin(bounds[2L], pmax(bounds[1L], p))
    fit <- function(formula, data, predict_in, y) {
        if (!NROW(data)) stop("A required model has no eligible observations.")
        data <- data.table::copy(data)
        data[["rtmle_transport_response"]] <- y
        fitter(0L, learner, change_outcome_in_formula(formula, "rtmle_transport_response"),
               data, predict_in, x$names$id,
               minority_threshold = x$tuning_parameters$minority_threshold,
               seed = NULL)$predicted_values
    }

    baseline_match <- rep(TRUE, n)
    cumulative_c <- rep(1, n)
    dropped <- rep(FALSE, n)
    nodes <- vector("list", K)
    outcome_names <- paste0(x$names$outcome, "_", seq_len(K))
    for (k in seq_len(K)) {
        t <- k - 1L
        rows <- which(x$followup$last_interval >= t)
        current <- d[rows]
        target_k <- target[rows]
        treat_name <- paste0(treatment, "_", t)
        a <- current[[treat_name]]
        if (length(a) != length(rows) || !all(a %in% 0:1)) {
            stop("Treatment must be 0 or 1 on the risk set at node ", t, ".")
        }
        a <- as.integer(a %in% 1)
        if (!any(target_k & baseline_match[rows]) ||
            (k > 1L && !any(!target_k & baseline_match[rows]))) {
            stop("Both subgroups must have support for the intervention at node ", t, ".")
        }
        observed <- cbind(seq_along(rows), a + 1L)
        actions <- rbind(current, current)
        values <- rep(0:1, each = length(rows))
        if (is.factor(current[[treat_name]])) {
            values <- factor(values, levels = levels(current[[treat_name]]))
        } else if (is.character(current[[treat_name]])) {
            values <- as.character(values)
        }
        data.table::set(actions, j = treat_name, value = values)
        spec <- x$models[[paste0("time_", t)]]
        outcome_formula <- delete_variables_from_formula(spec$outcome[[outcome_names[k]]]$formula, subgroup)
        censored <- x$names$censoring
        keep <- rep(TRUE, length(rows))
        c_prob <- matrix(1, length(rows), 2L)
        if (length(censored)) {
            censor_name <- paste0(censored, "_", k)
            censoring <- current[[censor_name]]
            if (anyNA(censoring)) stop("Missing censoring status on the risk set at node ", t, ".")
            keep <- censoring %in% x$names$uncensored_label
            if (any(target_k & !keep)) {
                censor_formula <- delete_variables_from_formula(spec$censoring[[censor_name]]$formula, subgroup)
                c_prob[] <- bound(fit(censor_formula, current[target_k], actions, keep[target_k]))
            }
        }
        history <- c(x$names$name_baseline_covariates,
                     unlist(lapply(x$names$name_time_covariates, function(v) paste0(v, "_", 0:t))))
        history <- intersect(setdiff(history, c(subgroup, treat_name, x$names$id)), names(current))
        history_formula <- stats::reformulate(if (length(history)) history else "1")
        off_treatment <- a == 0L
        p0 <- bound(fit(history_formula, current[target_k], current, y = off_treatment[target_k]))
        g <- cbind(p0, 1 - p0)
        first_dropout <- k > 1L & !dropped[rows] & off_treatment
        source_off_treatment_logit <- target_to_source_odds <- NULL
        if (k > 1L) {
            source <- !target_k
            source_off_treatment_prob <- bound(fit(history_formula, current[source], current,
                                                   y = off_treatment[source]))   ## P (A_k=1 | H_k, at_risk_k = 1)
            source_off_treatment_logit <- stats::qlogis(source_off_treatment_prob) 
            target_membership_prob <- bound(fit(history_formula, current, current, y = target_k)) ## P (S=1 | H_k, at_risk_k = 1)
            target_to_source_odds <- target_membership_prob / (1 - target_membership_prob)
        } else if (!any(target_k & a == a0)) {
            stop("The baseline action has no support in the target subgroup.")
        }
        cumulative_c[rows] <- cumulative_c[rows] * c_prob[observed]
        nodes[[k]] <- list(rows = rows, target = target_k, a = a, observed = observed,
                           keep = keep, dropout_free = !dropped[rows], first_dropout = first_dropout,
                           source_off_treatment_logit = source_off_treatment_logit,
                           target_to_source_odds = target_to_source_odds,
                           g = g, c = c_prob, cumulative_c = cumulative_c[rows],
                           data = current, actions = actions, formula = outcome_formula)
        dropped[rows[first_dropout]] <- TRUE
        if (k == 1L) baseline_match <- a == a0
    }

    terminal <- match(as.character(d[[outcome_names[K]]]), c("0", "1")) - 1L
    fit_at <- function(log_delta, endpoints) {
        source <- lapply(nodes, `[[`, "source_off_treatment_logit")
        kernel <- transport_kernel(nodes, source, log_delta, a0)
        regress <- function(endpoint, Q = NULL, update = FALSE) {
            transport_regression(nodes, kernel, target, terminal, fit, bound,
                                 dropout = endpoint == "Z", Q, update)
        }
        fits <- lapply(endpoints, regress)
        for (i in seq_len(maxit)) {
            fits <- Map(function(v, f) regress(v, f$Q, update = TRUE), endpoints, fits)
            for (k in seq.int(2L, K)) {
                design <- do.call(cbind, lapply(fits, function(f) f$source_design[[k]]))
                source[[k]] <- source[[k]] + tmle_fluctuation(
                    nodes[[k]]$a == 0L, source[[k]], design, !nodes[[k]]$target)
            }
            kernel <- transport_kernel(nodes, source, log_delta, a0)
            fits <- Map(function(v, f) regress(v, f$Q), endpoints, fits)
            if (max(abs(unlist(lapply(fits, `[[`, "scores")))) <= tol) {
                return(stats::setNames(fits, endpoints))
            }
        }
        stop("Targeting did not converge at delta = ", signif(exp(log_delta), 5L), ".")
    }

    transported <- fit_at(log(delta), "Y")$Y
    estimates <- c(transported = transported$risk)
    eif <- cbind(transported = transported$eif)
    scores <- list(transported = transported$scores)
    residual <- NULL
    if (!is.null(alpha)) {
        benchmark <- transport_benchmark(x, nodes, target, learner, outcome_names)
        fraction <- 1 - alpha / 100
        calibration <- function(log_delta) {
            fitted <- fit_at(log_delta, c("Y", "Z"))
            list(fits = fitted, residual = fitted$Z$risk - fraction * benchmark$risk)
        }
        calibrated <- calibration(0)
        log_delta <- 0
        if (abs(calibrated$residual) > tol) {
            # Bracket a root starting at delta = 1, targeting at each trial value.
            direction <- -sign(calibrated$residual)
            for (distance in 2^(0:5)) {
                edge <- calibration(direction * distance)
                if (sign(edge$residual) != sign(calibrated$residual)) break
            }
            if (sign(edge$residual) == sign(calibrated$residual)) {
                stop("Could not bracket a multiplier that attains the calibrated dropout risk.")
            }
            interval <- sort(c(0, direction * distance))
            residuals <- if (direction > 0) c(calibrated$residual, edge$residual) else
                c(edge$residual, calibrated$residual)
            log_delta <- stats::uniroot(function(z) calibration(z)$residual, interval,
                                        f.lower = residuals[1L], f.upper = residuals[2L],
                                        tol = tol, check.conv = TRUE)$root
            calibrated <- calibration(log_delta)
        }
        y <- calibrated$fits$Y
        z <- calibrated$fits$Z
        residual <- calibrated$residual
        if (abs(residual) > tol || !is.finite(z$slope) || z$slope <= 0) {
            stop("Calibration requires a small residual and a positive dropout derivative.")
        }
        delta <- exp(log_delta)
        # The recursion differentiates with respect to log(delta).
        log_delta_eif <- (fraction * benchmark$eif - z$eif) / z$slope
        estimates <- c(estimates, calibrated = y$risk, benchmark = benchmark$risk, delta = delta)
        eif <- cbind(eif, calibrated = y$eif + y$slope * log_delta_eif,
                     benchmark = benchmark$eif, delta = delta * log_delta_eif)
        scores$calibrated <- y$scores
        scores$dropout <- z$scores
        scores$benchmark <- mean(benchmark$eif)
    }
    standard_error <- apply(eif, 2L, stats::sd) / sqrt(n)
    tables <- transport_confidence_limits(data.frame(estimate = estimates, standard_error))
    outcome <- rownames(tables) %in% c("transported", "calibrated")
    structure(
        list(estimate = tables[outcome, , drop = FALSE],
             benchmark = if (!is.null(alpha)) tables["benchmark", , drop = FALSE],
             delta = if (!is.null(alpha)) tables["delta", , drop = FALSE],
             eif = eif, scores = scores, calibration_residual = residual),
        class = "transport_tmle"
    )
}

transport_confidence_limits <- function(estimates) {
    margin <- stats::qnorm(0.975) * estimates$standard_error
    estimates$lower <- pmax(0, estimates$estimate - margin)
    estimates$upper <- pmin(1, estimates$estimate + margin)
    delta_row <- match("delta", rownames(estimates))
    if (!is.na(delta_row)) {
        delta <- estimates$estimate[delta_row]
        log_margin <- margin[delta_row] / delta
        estimates[delta_row, c("lower", "upper")] <- exp(log(delta) + c(-1, 1) * log_margin)
    }
    estimates
}

transport_kernel <- function(nodes, source, log_delta, a0) {
    prior_weight <- rep(1, length(nodes[[1L]]$rows))
    kernel <- vector("list", length(nodes))
    for (k in seq_along(nodes)) {
        node <- nodes[[k]]
        rows <- node$rows
        if (k == 1L) {
            q <- cbind(rep(a0 == 0, length(rows)), rep(a0 == 1, length(rows)))
            p <- source_design <- dropout_variance <- rep(0, length(rows))
        } else {
            shifted <- source[[k]] + log_delta * node$dropout_free ## multiply odds by delta if dropout free
            q <- cbind(stats::plogis(shifted), stats::plogis(-shifted))
            log_ratio <- stats::plogis(shifted, log.p = TRUE) +
                stats::plogis(-shifted, log.p = TRUE) -
                stats::plogis(source[[k]], log.p = TRUE) -
                stats::plogis(-source[[k]], log.p = TRUE)
            p <- stats::plogis(source[[k]])
            source_design <- prior_weight[rows] * node$target_to_source_odds * exp(log_ratio) ## hat(Lambda)*hat(W_delta,k)
            dropout_variance <- q[, 1L] * q[, 2L] * node$dropout_free
        }
        weight <- prior_weight[rows] * q / (node$g * node$c)
        slope_weight <- prior_weight[rows] * dropout_variance
        prior_weight[rows] <- weight[node$observed]
        kernel[[k]] <- list(q = q, weight = weight, slope_weight = slope_weight,
                            source_design = source_design, p = p)
    }
    kernel
}

transport_regression <- function(nodes, kernel, target, terminal, fit, bound,
                                 dropout, Q, update) {
    n <- length(target)
    K <- length(nodes)
    response <- if (dropout) numeric(n) else terminal
    n_target <- sum(target)
    scores <- matrix(0, K, 2L, dimnames = list(0:(K - 1L), c("target", "source")))
    eif <- numeric(n)
    slope <- 0
    initialize <- is.null(Q)
    source_design <- vector("list", K)
    for (k in rev(seq_len(K))) {
        node <- nodes[[k]]
        weights <- kernel[[k]]
        rows <- node$rows
        y <- response[rows]
        known <- matrix(FALSE, length(rows), 2L)
        known_value <- matrix(0, length(rows), 2L)
        if (dropout && k > 1L) {
            known[, 1L] <- TRUE
            known[, 2L] <- !node$dropout_free | k == K
            known_value[, 1L] <- node$dropout_free
        }
        eligible <- node$target & node$keep & !known[node$observed]
        if (anyNA(y[eligible])) stop("Missing outcome on the uncensored risk set.")
        if (initialize) {
            Q[[k]] <- known_value
            if (any(!known)) {
                Q[[k]][] <- bound(fit(node$formula, node$data[eligible], node$actions, y[eligible]))
            }
        }
        if (update && any(eligible)) {
            eps <- .Machine$double.eps
            offset <- stats::qlogis(pmin(pmax(Q[[k]], eps), 1 - eps))
            offset[known] <- 0
            clever <- weights$weight
            clever[known] <- 0
            increment <- tmle_fluctuation(y, offset[node$observed], clever[node$observed],
                                          eligible, c(clever))
            Q[[k]][] <- stats::plogis(offset + increment)
        }
        Q[[k]][known] <- known_value[known]
        difference <- Q[[k]][, 1L] - Q[[k]][, 2L]
        target_score <- weights$weight[node$observed][eligible] *
            (y[eligible] - Q[[k]][node$observed][eligible])
        source_design[[k]] <- weights$source_design * difference
        source <- !node$target
        # F(0) - F(1) multiplies the residual from the source model for A = 0.
        source_score <- if (k == 1L) numeric(sum(source)) else source_design[[k]][source] *
            ((node$a[source] == 0L) - weights$p[source])
        eif[rows[eligible]] <- eif[rows[eligible]] + target_score
        eif[rows[source]] <- eif[rows[source]] + source_score
        scores[k, ] <- c(sum(target_score), sum(source_score)) / n
        slope <- slope + sum((weights$slope_weight * difference)[node$target]) / n_target
        response[rows] <- rowSums(weights$q * Q[[k]])
    }
    risk <- mean(response[target])
    eif[target] <- eif[target] + response[target] - risk
    list(risk = risk, eif = eif * n / n_target, Q = Q, scores = scores,
         slope = slope, source_design = source_design)
}

transport_benchmark <- function(x, nodes, target, learner, outcome_names) {
    # Dropout at decision k+1 is the outcome of interval k. Primary events
    # and deaths end follow-up for this outcome with known value zero.
    horizon <- length(nodes) - 1L
    n <- sum(target)
    d <- data.table::copy(x$prepared_data)
    z <- numeric(length(target))
    last <- integer(length(target))
    probabilities <- matrix(1, length(target), horizon)
    for (k in seq_len(horizon)) {
        node <- nodes[[k]]
        next_node <- nodes[[k + 1L]]
        z[next_node$rows[next_node$first_dropout]] <- 1
        at_risk <- node$dropout_free & !node$first_dropout
        last[node$rows[at_risk]] <- k - 1L
        keep <- rep(NA_character_, length(target))
        keep[node$rows[at_risk]] <- as.character(as.integer(node$keep[at_risk]))
        response <- z
        response[which(keep == "0")] <- NA_real_
        d[[paste0("rtmle_transport_Z_", k)]] <- response
        d[[paste0("rtmle_transport_C_", k)]] <- keep
        probabilities[node$rows, k] <- node$cumulative_c
        output <- paste0("rtmle_transport_Z_", k)
        x$models[[paste0("time_", k - 1L)]]$outcome[[output]] <- list(
            formula = change_outcome_in_formula(node$formula, output))
    }
    label <- paste0("time_horizon_", horizon)
    x$prepared_data <- d[target]
    x$followup <- list(last_interval = last[target])
    x$names$outcome <- "rtmle_transport_Z"
    x$names$censoring <- "rtmle_transport_C"
    x$names$uncensored_label <- "1"
    x$names$competing <- NULL
    x$tuning_parameters$weight_truncation <- NULL
    x$regimes <- list(observed = list(intervene_function = "intervene",
        intervention_table = data.table::data.table(time_node = integer()),
        cumulative_intervention_probs = probabilities[target, , drop = FALSE],
        ipw_last_nodes = seq_len(horizon),
        intervention_last_nodes = stats::setNames(rep(NA_character_, horizon),
                                                  paste0("node_", seq_len(horizon) - 1L))))
    x$IC <- list(benchmark = list(observed = stats::setNames(list(numeric(n)), label)))
    x$estimate <- list(Main_analysis = data.table::data.table(
        Target = "benchmark", Regime = "observed", Time_horizon = horizon,
        Target_parameter = "Risk", Estimator = "tmle", Estimate = NA_real_))
    x <- sequential_regression(x, "benchmark", "observed", horizon, learner, "tmle",
                               seed = NULL, progressbar = 0, clever_covariate = TRUE)
    eif <- numeric(length(target))
    eif[target] <- x$IC$benchmark$observed[[label]] * length(target) / n
    list(risk = x$estimate$Main_analysis$Estimate, eif = eif)
}
