continuous_validate_treatment_events <- function(events, allow_time_table = FALSE) {
    if (allow_time_table && is.data.frame(events)) return(invisible(NULL))
    if (!is.character(events) || !length(events) || anyNA(events) ||
        any(!nzchar(events)) || anyDuplicated(events))
        stop("treatment_events must be a character vector with one or more distinct, nonempty event names.")
    invisible(NULL)
}
