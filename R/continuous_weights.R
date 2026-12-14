continuous_weights <- function(data, a, last_event, regime = NULL, inverse_probability = TRUE,
                               weight_truncation = c(0, 1)) {
    n <- nrow(data)
    weights <- matrix(0, nrow = n, ncol = last_event)
    current <- rep(1, n)
    following <- rep(TRUE, n)
    # Carry forward the weight only for subjects still following the regime.
    # Stratified sequential regression alone needs just the adherence indicator.
    for (j in 0:(last_event - 1)) {
        if (j == 0) {
            adheres <- rep(TRUE, n)
            decision_rows <- seq_len(n)
        } else {
            event <- data[[paste0("event_", j)]]
            adheres <- event %in% c("A", "L")
            decision_rows <- which(event == "A")
        }
        desired <- if (is.null(regime)) {
            rep(a, length(decision_rows))
        } else {
            continuous_intervention_values(data[decision_rows], regime, j)
        }
        adheres[decision_rows] <- data[[paste0("A_", j)]][decision_rows] == desired
        following <- following & !is.na(adheres) & adheres
        active <- which(following)
        updated <- numeric(n)
        if (inverse_probability) {
            probability <- data[[paste0("propensity_", j)]]
            probability[is.na(probability)] <- 1 # No treatment decision at L events.
            if (j > 0) probability <- probability * data[[paste0("survival_censoring_", j)]]
            current[active] <- current[active] * probability[active]
            cumulative <- current[active]
            if (!is.null(weight_truncation))
                cumulative <- pmax(weight_truncation[1L], pmin(weight_truncation[2L], cumulative))
            updated[active] <- 1 / cumulative
            if (any(!is.finite(updated)))
                stop("Nonfinite weights: zero treatment or censoring probability on an adherent history.")
        } else {
            updated[active] <- 1
        }
        weights[, j + 1] <- updated
    }
    if (!any(weights[, 1] > 0)) stop("No baseline treatment support for the requested regime.")
    weights
}
