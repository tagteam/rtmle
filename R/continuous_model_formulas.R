continuous_model_formulas <- function(x, prepared) {
    options <- x$model_formula_options
    outcome <- if (length(x$names$outcome)) x$names$outcome else "Y"
    censoring <- if (length(x$names$censoring)) x$names$censoring else "C"
    data <- prepared$wide_data
    has_censoring <- any(prepared$info$is_censored)
    event_specific_censoring <- has_censoring &&
        !isTRUE(options$time_varying_cox_censoring) && !isTRUE(options$marginal_censoring)
    blocks <- lapply(seq_len(max(prepared$info$last_event)), function(k) {
        j <- k - 1L
        previous <- data[[paste0("event_", j)]]
        history <- function(rows, type, index, label) {
            continuous_history(data[rows], prepared$time_covariates, prepared$baseline_covariates,
                               type, options$lag, index, model_options = options, outcome_name = label)
        }
        active <- which(previous %in% c("A", "L"))
        decisions <- which(previous == "A")
        treatment_name <- paste0("A_", j)
        outcome_name <- paste0(outcome, "_", k)
        censoring_name <- paste0(censoring, "_", k)
        block <- list()
        if (length(decisions)) {
            type <- if (j == 0L) "baseline" else "propensity"
            covariates <- history(decisions, type, j, treatment_name)
            if (j == 0L) covariates <- setdiff(covariates, "A_0")
            treatment <- stats::setNames(list(list(
                formula = continuous_nuisance_formula("rtmle_treatment_outcome", covariates))),
                treatment_name)
            block <- stats::setNames(rep(list(treatment), length(x$regimes)), names(x$regimes))
        }
        block$outcome <- stats::setNames(list(list(
            formula = continuous_nuisance_formula("rtmle_pseudo_outcome",
                history(active, "pseudo_outcome", k, outcome_name)))), outcome_name)
        if (event_specific_censoring) {
            response <- paste0('survival::Surv(`time_', k, '`, `event_', k, '` == "C")')
            block$censoring <- stats::setNames(list(list(
                formula = continuous_nuisance_formula(response,
                    history(active, "hazard", k, censoring_name)))), censoring_name)
        }
        block
    })
    models <- stats::setNames(blocks, paste0("time_", seq_along(blocks) - 1L))
    if (has_censoring) {
        rhs <- options$censoring_formula
        if (isTRUE(options$time_varying_cox_censoring)) {
            formula <- continuous_time_varying_censoring_formula(prepared, rhs, options)
            models$censoring$time_varying <- list(formula = formula, input_formula = rhs)
        } else if (!identical(options$marginal_censoring, FALSE)) {
            # With no explicit choice, older learner specifications may
            # still select event-specific censoring at fit time.
            formula <- continuous_marginal_censoring_formula(prepared, rhs, options,
                allow_inconsistent = is.null(options$marginal_censoring))
            if (!is.null(formula)) models$censoring$marginal <- list(formula = formula, input_formula = rhs)
        }
    }
    models
}

continuous_formula_predictors <- function(formula, data) {
    continuous_varying_covariates(data, all.vars(stats::as.formula(formula)[[3L]]))
}
