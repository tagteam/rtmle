continuous_validate_treatment_data <- function(data, carry_forward_treatment = FALSE) {
    if (is.null(data)) return(invisible(NULL))
    if (all(c("start_date", "end_date") %in% names(data)) ||
        isTRUE(attr(data, "continuous_interval"))) {
        if (!isTRUE(carry_forward_treatment))
            stop("Treatment intervals require carry_forward_treatment = TRUE.")
        return(invisible(NULL))
    }
    if (!"value" %in% names(data))
        stop("The treatment A table must contain a 'value' column.")
    invisible(NULL)
}
