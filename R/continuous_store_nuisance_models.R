continuous_store_nuisance_models <- function(x, models, regime, save_fitted_objects) {
    for (name in names(models$treatment)) {
        k <- as.integer(sub("^A_", "", name))
        time <- paste0("time_", k)
        model <- models$treatment[[name]]
        x$models[[time]][[regime]][[name]]$fit_summary <- model$fit_summary
        x$models[[time]][[regime]][[name]]$fit <- if (save_fitted_objects) model[["fit"]]
        x$models[[time]][[regime]][[name]]$fitted_formula <- model$formula
    }
    for (name in names(models$censoring)) {
        fit <- models$censoring[[name]]
        model <- list(formula = fit$formula, fit_summary = fit$fit_summary,
                      fit = if (save_fitted_objects) fit[["fit"]])
        if (grepl("^survival_censoring_[0-9]+$", name)) {
            k <- as.integer(sub("^survival_censoring_", "", name))
            node <- paste0("time_", k - 1L)
            censoring <- names(x$models[[node]]$censoring)[1L]
            x$models[[node]]$censoring[[censoring]][["fitted_formula"]] <- model$formula
            x$models[[node]]$censoring[[censoring]][["fit_summary"]] <- model$fit_summary
            x$models[[node]]$censoring[[censoring]][["fit"]] <- model[["fit"]]
        } else {
            if (name %in% c("time_varying", "marginal"))
                model["input_formula"] <- fit["input_formula"]
            x$models$censoring[[sub("^survival_censoring_", "", name)]] <- model
        }
    }
    x
}
