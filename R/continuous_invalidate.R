continuous_invalidate <- function(x) {
    x$prepared_data <- NULL
    x <- clear_rtmle_fit(x)
    x$continuous_data <- x$models <- NULL
    x$model_formula_options <- x$followup <- NULL
    x
}
