continuous_prepare_rtmle <- function(x, treatment_decision_times, carry_forward_treatment, ...) {
    grid <- x$time_grid_scale
    if (!is.numeric(grid) || any(!is.finite(grid)) || any(diff(grid) <= 0))
        stop("Continuous time_grid must contain finite, strictly increasing times starting at zero.")
    if (!is.logical(carry_forward_treatment) || length(carry_forward_treatment) != 1L ||
        is.na(carry_forward_treatment))
        stop("carry_forward_treatment must be TRUE or FALSE.")
    supplied <- list(...)
    removed <- intersect(names(supplied), c("start_followup_date", "baseline_lookback"))
    if (length(removed))
        stop("Supply times as numeric durations since baseline. Unsupported arguments: ",
             paste(removed, collapse = ", "), ".")
    settings <- x$continuous_preparation$options
    if (is.null(settings)) settings <- list()
    settings <- utils::modifyList(settings, supplied, keep.null = TRUE)

    decision <- if (is.null(treatment_decision_times)) "A" else treatment_decision_times
    continuous_validate_treatment_events(decision, allow_time_table = TRUE)
    working <- x
    working$continuous_event_roles <- list(treatment = decision)
    working$continuous_covariate_event_A <- NULL
    registrations <- NULL
    if (!is.null(x$long_data$event_data)) {
        streams <- continuous_split_event_data(
            x, x$long_data$event_data, decision, time_covariates = x$long_data$time_covariates,
            carry_forward_treatment = carry_forward_treatment)
        registrations <- attr(streams, "registrations", exact = TRUE)
        source_time <- intersect(c(x$names$time, "date"), names(registrations))[1L]
        data.table::setnames(registrations, c(x$names$id, source_time), c("id", "time"))
        working$long_data <- streams[c("outcome_data", "competing_data", "censored_data", "timevar_data")]
        working$continuous_event_roles <- list(
            treatment = attr(streams, "treatment_event_times"),
            covariate = attr(streams, "covariate_event_times"))
        working$continuous_covariate_event_A <- attr(streams, "covariate_event_A")
    }
    working <- continuous_complete_censoring(working)
    normalized <- continuous_normalize_long_data(working, carry_forward_treatment)
    input <- continuous_data_from_long(normalized, carry_forward_treatment)
    continuous_validate_covariate_event_A(normalized)
    support <- continuous_treatment_support(input$data, grid[-1L])
    prepared <- do.call(prepare_continuous_data, c(input, list(time_horizons = grid[-1L]), settings))

    x <- continuous_invalidate(x)
    # Separate long inputs continue to expose inferred administrative endings.
    if (is.null(x$long_data$event_data)) x$long_data$censored_data <- working$long_data$censored_data
    x$continuous_preparation <- list(treatment_decision_times = treatment_decision_times,
                                     carry_forward_treatment = carry_forward_treatment,
                                     options = settings)
    x$prepared_data <- prepared$wide_data
    data.table::setnames(x$prepared_data, "id", x$names$id)
    prepared$wide_data <- NULL
    x$continuous_data <- prepared
    x$continuous_data$treatment_support <- support
    x$continuous_data$baseline_snapshot <- data.table::copy(x$data$baseline_data)
    if (is.null(registrations)) {
        registrations <- attr(input, "registrations")
    } else {
        events <- prepared$event_data
        keys <- events[events$event %in% c("A", "L"), c("id", "time"), with = FALSE]
        registrations <- registrations[keys, on = c("id", "time"), nomatch = 0L]
    }
    x$continuous_data$registrations <- registrations
    x$names$name_time_covariates <- prepared$time_covariates
    x$names$name_baseline_covariates <- prepared$baseline_covariates
    events <- prepared$event_data
    terminal <- !events$event %in% c("A", "L")
    last_interval <- pmin(length(grid) - 2L,
                          findInterval(events$time[terminal], grid, left.open = TRUE) - 1L)
    followup <- data.table::data.table(id = events$id[terminal], last_interval = last_interval,
                                      time = events$time[terminal], event = events$event[terminal])
    x$followup <- followup[match(x$prepared_data[[x$names$id]], followup$id)]
    data.table::setnames(x$followup, "id", x$names$id)
    x
}

continuous_prepared_data <- function(x) {
    prepared <- x$continuous_data
    if (is.null(prepared)) return(NULL)
    prepared$wide_data <- data.table::copy(x$prepared_data)
    data.table::setnames(prepared$wide_data, x$names$id, "id")
    prepared
}
