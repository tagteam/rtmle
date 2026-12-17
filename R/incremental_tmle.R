# The first column always represents the prescribed action, the second
# the other action. Earlier decisions retain their observed values.
incremental_actions <- function(data, variable, prescribed) {
    options <- levels(data[[variable]])
    index <- match(as.character(prescribed), options)
    if (length(options) != 2L || anyNA(index))
        stop("The plan must prescribe one of the two levels of ", variable, ".")
    actions <- rbind(data, data)
    values <- c(options[index], rev(options)[index])
    data.table::set(actions, j = variable, value = factor(values, levels = options))
    actions
}

# Only the averaging regression uses the derived indicator as a predictor.
incremental_adherence_formula <- function(formula, treatment_variables, indicator) {
    formula <- stats::as.formula(formula)
    predictors <- attr(stats::terms(formula), "term.labels")
    depends_on_current_action <- vapply(predictors, function(term) {
        any(all.vars(str2lang(term)) %in% treatment_variables)
    }, logical(1))
    formula[[3L]] <- stats::reformulate(c(predictors[!depends_on_current_action], indicator))[[2L]]
    paste(deparse(formula), collapse = " ")
}

incremental_nodes <- function(x, regime, K) {
    d <- x$prepared_data
    tab <- regime$intervention_table
    include_baseline <- isTRUE(regime$incremental$include_baseline)
    follow_initial <- !include_baseline && regime$incremental$reference == "observed"
    joint <- length(regime$treatment_variables) > 1L
    departed <- observed_departure <- rep(FALSE, nrow(d))
    nodes <- vector("list", K)
    for (k in seq_len(K)) {
        t <- k - 1L
        rows <- which(x$followup$last_interval >= t)
        if (!length(rows)) break
        current <- d[rows]
        j <- which(tab$time_node == t)
        variables <- tab$variable[j]
        if (anyNA(current[, variables, with = FALSE]))
            stop("Missing treatment on the risk set at node ", t, ".")
        # Hide current treatment so that a rule leaving it as observed
        # cannot be mistaken for a prescription with perfect adherence.
        if (isTRUE(regime$dynamic_intervention)) {
            history <- data.table::copy(current)
            for (v in variables) data.table::set(history, j = v, value = NA)
            prescribed <- evaluate_intervention(regime, history, tab, t)$data
        } else {
            prescribed <- stats::setNames(lapply(tab$value[j], rep, times = length(rows)), variables)
        }
        differs_from_plan <- Reduce(`|`, lapply(variables, function(v) {
            action <- as.character(prescribed[[v]])
            if (!all(action %in% levels(current[[v]])))
                stop("The incremental plan must prescribe a treatment for everyone at risk at ", v, ".")
            as.character(current[[v]]) != action
        }))
        actions <- NULL
        if (!joint) {
            a <- current[[variables]]
            if (k == 1L) initial <- a
            actions <- incremental_actions(current, variables, prescribed[[variables]])
        }
        differs_from_plan_calibration <- if (follow_initial && !joint)
            a != initial[rows] else differs_from_plan
        keep <- rep(TRUE, length(rows))
        censoring <- matrix(1, length(rows), 2L)
        if (length(x$names$censoring)) {
            cname <- paste0(x$names$censoring, "_", k)
            keep <- current[[cname]] %in% x$names$uncensored_label
            observed_censoring <- regime$intervention_probs[rows, cname]
            censoring <- cbind(observed_censoring, if (joint) observed_censoring else
                regime$alternative_censoring[[cname]])
            if (any(!is.finite(censoring))) stop("Missing censoring probability at node ", t, ".")
            censoring <- pmin(pmax(censoring, 0), 1)
        }
        outcome <- paste0(x$names$outcome, "_", k)
        shift <- include_baseline || k > 1L
        nodes[[k]] <- list(rows = rows, differs_from_plan = differs_from_plan, keep = keep, censoring = censoring,
            shift = shift,
            observed_action = cbind(seq_along(rows), 1L + differs_from_plan),
            no_deviation = !departed[rows], no_deviation_calibration_parameter = !observed_departure[rows],
            differs_from_plan_calibration = differs_from_plan_calibration, g = regime$intervention_probs[rows, paste(variables, collapse = ",")],
            formula = x$models[[paste0("time_", t)]]$outcome[[outcome]]$formula,
            data = current, actions = actions)
        if (joint) {
            indicator <- "rtmle_incremental_deviation"
            if (indicator %in% names(current))
                stop("Reserved internal column in prepared data: ", indicator)
            observed <- data.table::copy(current)
            observed[[indicator]] <- as.integer(differs_from_plan)
            prediction <- rbind(observed, observed)
            prediction[[indicator]] <- rep(0:1, each = length(rows))
            formula <- nodes[[k]]$formula
            nodes[[k]]$combination_formula <- formula
            nodes[[k]]$adherence_formula <- incremental_adherence_formula(formula, variables, indicator)
            nodes[[k]]$data <- observed
            nodes[[k]]$actions <- prediction
        }
        if (shift) {
            departed[rows[differs_from_plan]] <- TRUE
            observed_departure[rows[differs_from_plan_calibration]] <- TRUE
        }
    }
    nodes
}

# W_t / c_t for the transition, and the factors multiplying the action
# contrast in the treatment score and the derivative w.r.t. log(delta).
incremental_weights <- function(nodes, population, logits, delta, benchmark, bounds) {
    # Only deterministic initiation enters the denominator with censoring.
    # All shifted decisions enter through q/g, including when q = g.
    probability <- rep(1, length(population$member))
    bound <- function(p) {
        if (is.numeric(bounds)) p <- pmin(pmax(p, bounds[1L]), bounds[2L])
        if (any(p <= 0)) stop("Zero cumulative probability. Check support or specify weight_truncation.")
        p
    }
    prior <- population$ratio
    if (benchmark) {
        prior <- population$member / mean(population$member) #ATT
    } else if (is.null(prior)) {
        prior <- rep(1, length(population$member))
    } else if (nodes[[1L]]$shift) { #ATT with baseline scaling
        # The updated baseline law also determines P(group | L_0).
        p <- stats::plogis(logits[[1L]])
        group_other <- population$member == nodes[[1L]]$differs_from_plan
        prior <- ifelse(group_other, p, 1 - p) / mean(population$member)
    }
    weights <- vector("list", length(nodes))
    for (k in seq_along(nodes)) {
        node <- nodes[[k]]
        if (is.null(node)) break
        rows <- node$rows
        omega <- prior[rows]
        if (k > 1L) omega <- omega / bound(probability[rows])
        design <- slope <- p <- numeric(length(omega))
        if (benchmark) {
            q <- cbind(!node$differs_from_plan, node$differs_from_plan)
            w <- q
        } else if (!node$shift) {
            probability[rows] <- node$g
            q <- w <- cbind(rep(1, length(omega)), 0)
        } else {
            p <- stats::plogis(logits[[k]])
            multiplier <- ifelse(node$no_deviation, delta, 1)
            denominator <- (1 - p) + multiplier * p
            w <- cbind(1, multiplier) / denominator
            q <- w * cbind(1 - p, p)
            design <- omega * w[, 1L] * w[, 2L]
            design[p == 0 | p == 1] <- 0 ## No
            slope <- omega * node$no_deviation * q[, 1L] * q[, 2L] # delta times hat(J) 
        }
        cumulative_before_censoring <- probability[rows]
        cumulative <- cumulative_before_censoring * node$censoring
        numerator <- prior[rows] * w
        clever <- numerator / bound(cumulative) ## NOTE: no indicator for current censoring
        prior[rows] <- numerator[node$observed_action]
        probability[rows] <- cumulative[node$observed_action]
        weights[[k]] <- list(q = q, clever = clever, p = p, design = design, slope = slope)
        if (!is.null(node$combination_formula)) {
            # Same treatment and past censoring weights, excluding current censoring.
            weights[[k]]$before_censoring <- numerator / bound(
                cumulative_before_censoring)
        }
    }
    weights
}

# Target the transition at the observed combination, then target the mean
# over combinations within the binary action using everyone at risk.
incremental_combination_regression <- function(k, node, wt, y, known, value,
                                               eligible, fit, previous, update, n, tol) {
    obs <- node$observed_action
    unknown <- !known[obs]
    combo <- value[obs]
    binary <- value
    models <- NULL
    if (is.null(previous)) {
        if (any(eligible)) {
            initial <- fit(k, y, eligible, node$combination_formula, node$data)
            combo[unknown] <- initial$predicted_values[unknown]
            models <- initial[c("fit_summary", "fit")]
            initial <- fit(k, combo, unknown, node$adherence_formula, node$actions)
            binary[!known] <- initial$predicted_values[!known]
        } else if (any(!known & wt$q > 0 & wt$clever > 0)) {
            stop("No uncensored observations for the treatment combination regression at node ", k - 1L, ".")
        }
    } else {
        combo <- previous$combination
        binary <- previous$adherence
    }

    fluctuate <- function(response, predictions, clever, rows, observed, known) {
        selected <- rows & clever[observed] > 0
        if (!any(selected)) return(predictions)
        index <- observed[selected]
        score <- sum(clever[index] * (response[selected] - predictions[index])) / n
        if (abs(score) <= tol) return(predictions)
        if (all(response[selected] == 0) || all(response[selected] == 1)) {
            predictions[!known & clever > 0] <- response[selected][1L]
        } else {
            eps <- .Machine$double.eps
            offset <- stats::qlogis(pmin(pmax(predictions, eps), 1 - eps))
            increment <- tmle_fluctuation(response, offset[observed], clever[observed],
                                          selected, c(clever))
            predictions[!known] <- stats::plogis(offset + increment)[!known]
        }
        predictions
    }
    if (update) {
        combo <- fluctuate(y, combo, wt$clever[obs], eligible, seq_along(combo), !unknown)
        clever <- wt$before_censoring
        clever[known] <- 0
        binary <- fluctuate(combo, binary, clever, unknown, obs, known)
    }

    list(Q = list(combination = combo, adherence = binary),
         residual = wt$clever[obs][eligible] * (y[eligible] - combo[eligible]),
         averaging_residual = wt$before_censoring[obs] * (combo - binary[obs]),
         models = models)
}

incremental_regression <- function(nodes, weights, population, terminal, fit,
                                   endpoint, Q = NULL, update = FALSE, tol = 1e-7) {
    K <- length(nodes)
    n <- length(terminal)
    benchmark <- endpoint == "observed"
    response <- if (endpoint == "Y") terminal else numeric(n)
    scores <- matrix(0, K, 2L, dimnames = list(0:(K - 1L), c("B", "F")))
    if (any(vapply(nodes, function(node) !is.null(node$combination_formula), logical(1))))
        scores <- cbind(scores, combination = 0)
    eif <- numeric(n)
    slope <- 0
    design <- models <- vector("list", K)
    initialize <- is.null(Q)
    if (initialize) Q <- vector("list", K)
    for (k in rev(seq_len(K))) {
        node <- nodes[[k]]
        if (is.null(node)) next
        rows <- node$rows
        obs <- node$observed_action
        wt <- weights[[k]]
        y <- response[rows]
        # At a first departure Z is already known, even if censoring
        # follows immediately. No transition is needed at the last decision.
        known <- matrix(FALSE, length(rows), 2L)
        value <- matrix(0, length(rows), 2L)
        if (endpoint != "Y" && node$shift) {
            if (benchmark) {
                known[] <- !node$no_deviation_calibration_parameter | node$differs_from_plan_calibration | k == K
                value[] <- node$no_deviation_calibration_parameter & node$differs_from_plan_calibration
            } else {
                known[, 1L] <- !node$no_deviation | k == K
                known[, 2L] <- TRUE
                value[, 2L] <- node$no_deviation
            }
        }
        eligible <- node$keep & !known[obs]
        if (anyNA(y[eligible])) stop("Missing uncensored outcome at node ", k - 1L, ".")
        if (!is.null(node$combination_formula)) {
            result <- incremental_combination_regression(k, node, wt, y, known, value,
                                                         eligible, fit, Q[[k]], update, n, tol)
            Q[[k]] <- result$Q
            models[k] <- list(result$models)
            binary <- result$Q$adherence
            B <- result$residual
            eif[rows] <- eif[rows] + result$averaging_residual
            scores[k, "combination"] <- sum(result$averaging_residual) / n
        } else {
            if (initialize) {
                Q[[k]] <- value
                if (any(eligible)) {
                    initial <- fit(k, y, eligible)
                    Q[[k]][] <- initial$predicted_values
                    models[[k]] <- initial[c("fit_summary", "fit")]
                } else if (any(!known & wt$q > 0 & wt$clever > 0)) {
                    stop("No uncensored observations for ", endpoint, " at node ", k - 1L, ".")
                }
            }
            if (update && any(eligible)) {
                eps <- .Machine$double.eps
                offset <- stats::qlogis(pmin(pmax(Q[[k]], eps), 1 - eps))
                clever <- wt$clever
                clever[known] <- 0
                positive <- eligible & clever[obs] > 0
                if (any(positive) && (all(y[positive] == 0) || all(y[positive] == 1))) {
                    # The logistic loss has its minimum at an infinite coefficient.
                    Q[[k]][clever > 0] <- y[positive][1L]
                } else {
                    increment <- tmle_fluctuation(y, offset[obs], clever[obs], positive, c(clever))
                    Q[[k]][] <- stats::plogis(offset + increment)
                }
            }
            Q[[k]][known] <- value[known]
            binary <- Q[[k]]
            B <- wt$clever[obs][eligible] * (y[eligible] - binary[obs][eligible])
        }
        difference <- binary[, 2L] - binary[, 1L]
        design[[k]] <- wt$design * difference
        F <- design[[k]] * (node$differs_from_plan - wt$p)
        eif[rows[eligible]] <- eif[rows[eligible]] + B
        eif[rows] <- eif[rows] + F
        scores[k, c("B", "F")] <- c(sum(B), sum(F)) / n
        slope <- slope + sum(wt$slope * difference) / n
        response[rows] <- rowSums(wt$q * binary)
    }
    member <- population$member
    risk <- mean(response[member])
    eif <- eif + member * (response - risk) / mean(member)
    list(risk = risk, eif = eif, scores = scores, slope = slope,
         Q = Q, design = design, models = models)
}

incremental_tmle <- function(x, target_name, regime_name, time_horizon,
                             population, learner, seed, save_fitted_objects) {
    regime <- x$regimes[[regime_name]]
    spec <- regime$incremental
    K <- time_horizon
    if (length(regime$treatment_variables) > 1L && !all(population$member))
        stop("Incremental treatment combinations currently require a full-population target.")
    first <- if (isTRUE(spec$include_baseline)) 1L else 2L
    if (spec$calibrate && K < first)
        stop("Calibration requires at least one post-baseline decision.")
    nodes <- incremental_nodes(x, regime, K)
    outcome <- paste0(x$names$outcome, "_", seq_len(K))
    terminal <- match(as.character(x$prepared_data[[outcome[K]]]), c("0", "1")) - 1L
    n <- length(terminal)
    tol <- min(1e-7, 0.01 / n)
    bounds <- x$tuning_parameters$prediction_range
    fit <- function(k, y, eligible, formula = nodes[[k]]$formula,
                    prediction_data = nodes[[k]]$actions) {
        node <- nodes[[k]]
        data <- node$data[eligible]
        data[["rtmle_predicted_outcome"]] <- y[eligible]
        formula <- change_outcome_in_formula(formula, "rtmle_predicted_outcome")
        initial <- fitter(k, learner, formula, data, prediction_data, x$names$id,
                          x$tuning_parameters$minority_threshold, seed,
                          save_fitted_objects = save_fitted_objects)
        p <- initial$predicted_values
        if (any(!is.finite(p))) stop("Invalid outcome prediction at node ", k - 1L, ".")
        initial$predicted_values <- pmin(bounds[2L], pmax(bounds[1L], p))
        initial
    }

    truncation <- x$tuning_parameters$weight_truncation
    # Use one treatment law for all endpoints at a given multiplier.
    fit_at <- function(delta, endpoints, start = NULL) {
        benchmark <- identical(endpoints, "observed")
        logits <- if (is.null(start)) lapply(nodes, function(node) stats::qlogis(1 - node$g)) else start$logits
        weights <- incremental_weights(nodes, population, logits, delta, benchmark, truncation)
        regress <- function(endpoint, previous = NULL, update = FALSE) {
            incremental_regression(nodes, weights, population, terminal, fit,
                                   endpoint, previous$Q, update, tol)
        }
        fits <- if (is.null(start)) stats::setNames(lapply(endpoints, regress), endpoints) else start[endpoints]
        models <- fits$Y$models
        for (i in seq_len(100L)) {
            fits <- Map(function(v, f) regress(v, f, TRUE), names(fits), fits)
            if (!benchmark) {
                for (k in seq_len(K)) {
                    if (is.null(nodes[[k]])) break
                    if (!nodes[[k]]$shift) next
                    # A zero fluctuation already solves the treatment equations.
                    if (all(vapply(fits, function(f) abs(f$scores[k, "F"]) <= tol, logical(1)))) next
                    design <- do.call(cbind, lapply(fits, function(f) f$design[[k]]))
                    # Deterministic actions retain their original probabilities.
                    logits[[k]] <- logits[[k]] + tmle_fluctuation(
                        as.numeric(nodes[[k]]$differs_from_plan), logits[[k]], design, is.finite(logits[[k]]))
                }
                weights <- incremental_weights(nodes, population, logits, delta, FALSE, truncation)
                fits <- Map(regress, names(fits), fits)
            }
            error <- max(abs(unlist(lapply(fits, `[[`, "scores"))))
            if (error <= tol) {
                if (!is.null(models)) fits$Y$models <- models
                fits$logits <- logits
                return(fits)
            }
        }
        stop("Targeting did not converge at delta = ", signif(delta, 5),
             ". Largest absolute score = ", signif(error, 4), ".")
    }

    details <- list(delta = spec$delta)
    if (!spec$calibrate) { ## fixed delta 
        delta <- if (spec$odds == "adherence") 1 / spec$delta else spec$delta
        y <- fit_at(delta, "Y")$Y
    } else { ## calibrate
        target <- spec$target
        target_ic <- numeric(n)
        if (spec$type == "relative") {
            if (spec$reference == "initiated") {
                benchmark <- fit_at(1, "Z")$Z
            } else if (all(vapply(nodes[-K], function(node) all(node$keep), logical(1)))) { ## uncensored
                z <- numeric(n)
                for (node in nodes[first:K]) z[node$rows[node$differs_from_plan_calibration]] <- 1
                member <- population$member
                risk <- mean(z[member])
                benchmark <- list(risk = risk, eif = member * (z - risk) / mean(member))
            } else {
                benchmark <- fit_at(1, "observed")$observed
            }
            details$benchmark <- benchmark$risk
            details$benchmark_ic <- benchmark$eif
            target <- (1 - spec$target) * benchmark$risk
            target_ic <- (1 - spec$target) * benchmark$eif
        }
        # Safeguarded Newton and secant steps on log(delta). Retarget at every trial
        # value and check both sets of scores and the calibration equation.
        lower <- -Inf
        upper <- Inf
        log_delta <- 0
        tried <- numeric()
        previous <- NULL
        start <- NULL
        refreshed <- FALSE
        for (i in seq_len(40L)) {
            delta <- exp(log_delta)
            tried <- c(tried, delta)
            fits <- fit_at(delta, c("Y", "Z"), start)
            # Refit the regressions once at the candidate root. Reusing Q
            # from an earlier multiplier can distort the action contrasts
            # in the slope even when all empirical scores are zero.
            if (!is.null(start) && !refreshed && abs(fits$Z$risk - target) <= tol) {
                fits <- fit_at(delta, c("Y", "Z"))
                refreshed <- TRUE
                start <- fits
                previous <- NULL
                lower <- -Inf
                upper <- Inf
            }
            y <- fits$Y
            z <- fits$Z
            residual <- z$risk - target
            if (abs(residual) <= tol || z$slope <= .Machine$double.eps) break
            # Once near the root, keep the same initial fits so that
            # refitting a learner (e.g. a forest) cannot introduce jumps.
            # Both Q and the treatment law are still targeted at every step.
            if (is.null(start) && (abs(residual) < 1 / sqrt(n) || upper - lower < 1 / sqrt(n))) {
                start <- fits
                previous <- NULL
                lower <- -Inf
                upper <- Inf
            }
            if (residual < 0) lower <- log_delta else upper <- log_delta
            # The empirical curve can be much flatter than the estimated
            # pathwise slope. Use its secant for searching only.
            slope <- z$slope
            if (!is.null(previous)) {
                secant <- (residual - previous$residual) / (log_delta - previous$log_delta)
                if (is.finite(secant) && secant > 0) slope <- secant
            }
            previous <- list(log_delta = log_delta, residual = residual)
            next_log <- log_delta - max(-2, min(2, residual / slope))
            if (next_log <= lower || next_log >= upper) next_log <- (lower + upper) / 2
            log_delta <- next_log
        }
        if (target <= 0 || target >= 1 || abs(residual) > tol || z$slope <= .Machine$double.eps)
            stop("No regular calibration root found for delta in [",
                 paste(signif(range(tried), 5), collapse = ", "), "]. Residual = ",
                 signif(residual, 4), ", log-scale slope = ", signif(z$slope, 4), ".")
        if (z$slope < 1e-5) warning("Small calibration slope. Inference may be unstable.")
        log_delta_ic <- (target_ic - z$eif) / z$slope # this is 1/delta delta_ic
        y$eif <- y$eif + y$slope * log_delta_ic
        if (spec$odds == "adherence") {
            delta <- 1 / delta
            log_delta_ic <- -log_delta_ic
        }
        details$delta <- delta
        details$delta_ic <- delta * log_delta_ic
        details$delta_se <- stats::sd(details$delta_ic) / sqrt(n)
        details$calibration_target <- target
        details$departure_risk <- z$risk
        details$residual <- residual
        details$departure_scores <- z$scores
    }
    details$outcome_scores <- y$scores
    label <- paste0("time_horizon_", K)
    x$incremental[[target_name]][[regime_name]][[label]] <- details
    for (k in seq_len(K)) {
        time <- paste0("time_", k - 1L)
        x$models[[time]]$outcome[[outcome[k]]]$fit[[regime_name]][[paste0("sequence_time_", K)]] <-
            y$models[[k]]
    }
    store_risk(x, target_name, regime_name, K, "tmle", y$risk, y$eif)
}
