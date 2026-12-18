### clear_rtmle_fit.R --- 
#----------------------------------------------------------------------
## Author: Johan Sebastian Ohlendorff
## Created: Nov 23 2026 (09:36) 
## Version: 
## Last-Updated: Dec 18 2026 (10:32) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 4
#----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
clear_rtmle_fit <- function(x) {
    clear_fitted_components <- function(value) {
        if (!is.list(value)) return(value)
        if (is.character(value[["formula"]]) || inherits(value[["formula"]], "formula")) {
            value <- value[!names(value) %chin% c("fit", "fit_summary", "fitted_formula")]
        }
        lapply(value, clear_fitted_components)
    }
    x$models <- clear_fitted_components(x$models)
    if (isTRUE(x$continuous_time) && length(x$models$censoring)) {
        shared_models <- intersect(names(x$models$censoring), c("marginal", "time_varying"))
        x$models$censoring <- x$models$censoring[shared_models]
    }
    x$analysis_specification <- NULL
    x$estimate <- NULL
    x$IC <- NULL
    x$sequential_outcome_regression <- NULL
    x$run_time_horizons <- NULL
    x$diagnostics <- NULL
    x$learner <- NULL
    x$unparsed_learner <- NULL
    x$save_fitted_objects <- FALSE
    for (regime_name in names(x$regimes)) {
        x$regimes[[regime_name]]$nuisance_cache <- NULL
        if (isTRUE(x$continuous_time)) {
            x$regimes[[regime_name]]$intervention_match <- NULL
            x$regimes[[regime_name]]$first_deviation <- NULL
        }
        x$regimes[[regime_name]]$intervention_probs <- NULL
        x$regimes[[regime_name]]$cumulative_intervention_probs <- NULL
        x$regimes[[regime_name]]$ipw_last_nodes <- NULL
        x$regimes[[regime_name]]$intervention_last_nodes <- NULL
    }
    if (length(x$prepared_data) > 0L &&
        "rtmle_predicted_outcome" %in% names(x$prepared_data)) {
        data.table::set(x$prepared_data,
                        j = "rtmle_predicted_outcome",
                        value = NULL)
    }
    x
}



######################################################################
### clear_rtmle_fit.R ends here
