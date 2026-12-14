continuous_prepare_adherence <- function(x, regimes) {
    if (is.null(x$continuous_data)) stop("Run prepare_rtmle_data before checking adherence.")
    for (name in intersect(if (is.null(regimes)) names(x$regimes) else regimes, names(x$regimes)))
        x <- intervention_match(x, name)
    x
}

continuous_adherence <- function(x, regimes) {
    id_name <- x$names$id
    horizon <- max(x$time_grid_scale)
    rows <- match(x$prepared_data[[id_name]], x$followup[[id_name]])
    followup <- x$followup[rows]
    result <- data.table::rbindlist(lapply(regimes, function(name) {
        deviation <- x$regimes[[name]]$first_deviation
        initiators <- which(deviation > 0)
        end <- pmin(followup$time[initiators], horizon)
        event <- ifelse(deviation[initiators] < followup$time[initiators] &
                        deviation[initiators] <= horizon, 1L,
                        ifelse(followup$event[initiators] %in% c("Y", "D") &
                               followup$time[initiators] <= horizon, 2L, 0L))
        data.table::as.data.table(stats::setNames(list(
            followup[[id_name]][initiators], rep(name, length(initiators)),
            pmin(end, deviation[initiators]), event),
            c(id_name, "regime", "time_nonadherence", "event_nonadherence")))
    }))
    result[["regime"]] <- factor(result[["regime"]])
    class(result) <- c("adherence", class(result))
    attr(result, "adherence_summary") <- continuous_summary_adherence(x, regimes)
    result
}

continuous_summary_adherence <- function(x, regimes) {
    id_name <- x$names$id
    rows <- match(x$prepared_data[[id_name]], x$followup[[id_name]])
    followup <- x$followup[rows]
    data.table::rbindlist(lapply(regimes, function(name) {
        matches <- x$regimes[[name]]$intervention_match
        initiators <- which(matches[, 1L])
        count_event <- function(mark) {
            rows <- initiators[followup$event[initiators] == mark &
                               followup$time[initiators] <= max(x$time_grid_scale)]
            tabulate(followup$last_interval[rows] + 1L, nbins = ncol(matches))
        }
        data.table::data.table(regime = name, time_node = x$intervention_nodes,
            n_initiated = length(initiators),
            n_adherent = colSums(matches[initiators, , drop = FALSE], na.rm = TRUE),
            n_outcome = count_event("Y"), n_death = count_event("D"),
            n_censored = count_event("C"))
    }))
}
