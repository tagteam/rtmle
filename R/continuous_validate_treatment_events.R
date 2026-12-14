continuous_validate_treatment_events <- function(events, allow_time_table = FALSE) {
    if (allow_time_table && is.data.frame(events)) return(invisible(NULL))
    if (!is.character(events) || anyNA(events) ||
        any(!nzchar(events)) || anyDuplicated(events))
        stop("treatment_decision_times must be a character vector of distinct, nonempty event names.")
    invisible(NULL)
}
