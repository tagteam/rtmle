continuous_marginal_censoring_formula <- function(prepared, custom, model_options,
                                                   allow_inconsistent = FALSE) {
    training <- prepared$data_marginal_censoring
    censoring_name <- model_options$node_names$censoring
    if (!length(censoring_name)) censoring_name <- "C"
    censoring_nodes <- paste0(censoring_name, "_", seq_len(max(prepared$info$last_event)))
    if (!is.null(custom)) {
        # The optional formula can contain terms such as strata(group),
        # which must remain formula terms rather than quoted column names.
        custom_formula <- paste('survival::Surv(time, event == "C")', custom)
        # Resolve `.` against the survival formula and its training data;
        # terms() stores offsets separately from its ordinary term labels.
        rhs_terms <- stats::terms(stats::as.formula(custom_formula),
                                  data = training, keep.order = TRUE)
        offsets <- attr(rhs_terms, "offset")
        variables <- attr(rhs_terms, "variables")
        offset_terms <- vapply(offsets, function(i) {
            paste(deparse(variables[[i + 1L]]), collapse = " ")
        }, character(1))
        rhs <- c(attr(rhs_terms, "term.labels"), offset_terms)
        intercept <- attr(rhs_terms, "intercept")
        available <- union(prepared$baseline_covariates, rhs)
        all_names <- union(names(training), rhs)
        by_node <- lapply(censoring_nodes, function(node) {
            continuous_apply_model_rules(rhs, available, all_names,
                                         model_options, node, prepared$time_covariates)
        })
    } else {
        by_node <- lapply(censoring_nodes, function(node) {
            continuous_history(training, prepared$time_covariates,
                               prepared$baseline_covariates,
                               "marginal", k = 1L, model_options = model_options,
                               outcome_name = node)
        })
    }
    # A marginal model is fitted once, so it cannot obey conflicting
    # specifications for different censoring nodes.
    if (any(!vapply(by_node, function(terms) setequal(terms, by_node[[1L]]), logical(1)))) {
        if (allow_inconsistent) return(NULL)
        stop("Censoring rules select different predictors across event indices, but a marginal censoring model is shared. Use consistent rules or a conditional censoring model.")
    }
    covariates <- by_node[[1L]]
    if (!is.null(custom)) {
        if (setequal(covariates, rhs)) {
            # Preserve the user's exact formula, including its dot and
            # offset expressions, if no model rule changed the terms.
            formula <- custom_formula
        } else {
            if (!intercept) covariates <- c("0", covariates)
            rhs <- if (length(covariates)) paste(covariates, collapse = " + ") else "1"
            formula <- paste('survival::Surv(time, event == "C") ~', rhs)
        }
    } else formula <- continuous_nuisance_formula('survival::Surv(time, event == "C")', covariates)
    formula
}
