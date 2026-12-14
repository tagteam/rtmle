continuous_intervention_match <- function(x, regime_name) {
    regime <- x$regimes[[regime_name]]
    if (is.null(regime)) stop("Unknown regime: ", regime_name)
    if (!is.null(regime$intervention_match) || is.null(x$continuous_data)) return(x)
    id <- time <- event <- event_number <- NULL
    baseline <- x$continuous_data$baseline_data
    events <- x$continuous_data$event_data[time <= max(x$time_grid_scale)]
    regime$continuous_baseline_covariates <- x$names$name_baseline_covariates
    deviates <- function(data, k) {
        data[[paste0("A_", k)]] != continuous_intervention_values(data, regime, k)
    }
    baseline_history <- data.table::copy(baseline)
    data.table::set(baseline_history, j = "time_0", value = rep(0, nrow(baseline)))
    data.table::set(baseline_history, j = "event_0", value = rep("A", nrow(baseline)))
    first_deviation <- rep(Inf, nrow(baseline))
    first_deviation[deviates(baseline_history, 0L)] <- 0
    if (any(events$event == "A")) {
        if (isTRUE(regime$dynamic_intervention)) events[, event_number := seq_len(.N), by = "id"]
        decisions <- events[event == "A"]
        if (isTRUE(regime$dynamic_intervention)) {
            wide <- data.table::dcast(events, id ~ event_number,
                value.var = c("time", "event", x$names$name_time_covariates))
            wide <- wide[baseline_history, on = "id"]
            deviating <- logical(nrow(decisions))
            for (k in unique(decisions$event_number)) {
                index <- which(decisions$event_number == k)
                rows <- match(decisions$id[index], wide$id)
                deviating[index] <- deviates(wide[rows], k)
            }
        } else deviating <- decisions$A != regime$static_intervention
        departures <- decisions[which(deviating), list(time = min(time)), by = "id"]
        rows <- match(departures$id, baseline$id)
        first_deviation[rows] <- pmin(first_deviation[rows], departures$time)
    }
    id_order <- match(x$prepared_data[[x$names$id]], baseline$id)
    first_deviation <- first_deviation[id_order]
    terminal <- x$followup$time[match(x$prepared_data[[x$names$id]], x$followup[[x$names$id]])]
    grid <- x$time_grid_scale[x$intervention_nodes + 1L]
    matches <- outer(first_deviation, grid, ">")
    matches[outer(terminal, grid, "<=")] <- NA
    colnames(matches) <- paste0("time_node_", x$intervention_nodes)
    x$regimes[[regime_name]]$intervention_match <- matches
    x$regimes[[regime_name]]$first_deviation <- first_deviation
    x
}
