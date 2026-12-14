#' Plot non-terminal events by subject
#'
#' Shows registrations by type and identifies treatment decisions and changes.
#' Uses all observed event times during follow-up, including those pooled
#' during preparation. Simultaneous registrations have the same horizontal
#' position.
#'
#' @param x An object prepared with \code{prepare_rtmle_data(continuous_time = TRUE)}.
#' @param subjects Optional vector of subject identifiers. Defaults to all subjects.
#' @param baseline_date Name of a baseline \code{Date} column. Supply this
#'   argument for a calendar-date axis when event times are measured in days.
#' @return A \code{\link[ggplot2]{ggplot}} object.
#' @seealso \code{\link{plot_event_counts}}, \code{\link{plot_treatment_trajectories}}
#' @examples
#' x <- rtmle_init(c(0, 4), name_id = "id", name_outcome = "Y")
#' x <- add_baseline_data(x, data.frame(id = 1:3, A = c(0, 1, 0)))
#' x <- add_long_data(x, timevar_data = list(
#'     A = data.frame(id = 1:2, date = c(1, 2), value = c(1, 1)),
#'     visit = data.frame(id = c(1, 1, 2), date = c(1, 3, 1))
#' ))
#' x <- prepare_rtmle_data(x, continuous_time = TRUE)
#' plot_event_history(x)
#' plot_event_counts(x)
#' @export
plot_event_history <- function(x, subjects = NULL, baseline_date = NULL) {
    if (is.null(x$continuous_data)) stop("Prepare the continuous-time data first.")
    time <- subject <- kind <- registration <- NULL
    baseline <- x$data$baseline_data
    ids <- baseline[[x$names$id]]
    if (is.null(subjects)) subjects <- ids
    if (!length(subjects) || !all(subjects %in% ids)) stop("Select known subject identifiers.")
    records <- continuous_event_plot_data(x)
    records <- records[records$id %in% subjects]
    records[["subject"]] <- factor(records$id, levels = unique(subjects))
    axis <- if (is.null(x$time_unit)) "Time since baseline" else x$time_unit
    if (!is.null(baseline_date)) {
        dates <- baseline[[baseline_date]]
        if (!inherits(dates, "Date") || anyNA(dates[match(subjects, ids)]))
            stop("baseline_date must name a Date column with dates for the selected subjects.")
        records[["time"]] <- dates[match(records$id, ids)] + records$time
        axis <- "Calendar date"
    }
    p <- ggplot2::ggplot(records, ggplot2::aes(x = time, y = subject)) +
        ggplot2::geom_point(ggplot2::aes(colour = kind, shape = kind), alpha = 0.8) +
        ggplot2::scale_shape_manual(values = c("Registration" = 16, "Treatment decision" = 1,
                                             "Treatment change" = 17)) +
        ggplot2::scale_y_discrete(limits = as.character(unique(subjects))) +
        ggplot2::labs(x = axis, y = "Subject", colour = NULL, shape = NULL) +
        ggplot2::theme_bw()
    if (nrow(records)) p <- p + ggplot2::facet_wrap(ggplot2::vars(registration))
    p
}

#' Plot counts of non-terminal events across subjects
#'
#' Counts distinct event times per subject and shows how those counts vary
#' across the cohort, overall and by registration type. Subjects with zero
#' events are included.
#'
#' @inheritParams plot_event_history
#' @inherit plot_event_history examples
#' @return A \code{\link[ggplot2]{ggplot}} object.
#' @seealso \code{\link{plot_event_history}}
#' @export
plot_event_counts <- function(x, subjects = NULL) {
    if (is.null(x$continuous_data)) stop("Prepare the continuous-time data first.")
    count <- registration <- NULL
    ids <- x$data$baseline_data[[x$names$id]]
    if (is.null(subjects)) subjects <- ids
    if (!length(subjects) || !all(subjects %in% ids)) stop("Select known subject identifiers.")
    subjects <- unique(subjects)
    records <- continuous_event_plot_data(x)
    counts <- function(data, label) {
        data.table::data.table(registration = label,
            count = tabulate(match(data$id, subjects), nbins = length(subjects)))
    }
    by_type <- lapply(split(records, records$registration), function(data) {
        counts(unique(data[, c("id", "time"), with = FALSE]), data$registration[1L])
    })
    overall <- counts(unique(records[, c("id", "time"), with = FALSE]), "All non-terminal events")
    plot_data <- data.table::rbindlist(c(list(overall), by_type))
    ggplot2::ggplot(plot_data, ggplot2::aes(x = count)) +
        ggplot2::geom_histogram(binwidth = 1, boundary = -0.5) +
        ggplot2::facet_wrap(~registration, scales = "free_x") +
        ggplot2::labs(x = "Events per subject", y = "Subjects") +
        ggplot2::theme_bw()
}

continuous_event_plot_data <- function(x) {
    registration <- time <- event <- id <- A <- NULL
    prepared <- x$continuous_data
    baseline <- prepared$baseline_data
    initial <- continuous_initial_treatment(prepared$initial_treatment, baseline)
    events <- prepared$event_data
    previous <- events[, c(initial[match(id[1L], baseline$id)], utils::head(A, -1L)), by = "id"]$V1
    decision <- events$event == "A"
    treatment <- events[decision, list(id, time, registration = "Treatment")]
    treatment[["kind"]] <- ifelse(events$A[decision] == previous[decision],
                                  "Treatment decision", "Treatment change")
    points <- data.table::copy(prepared$registrations)
    if (is.null(x$long_data$event_data)) {
        # Treatment records away from a decision time are registrations.
        actual_decisions <- treatment[, c("id", "time"), with = FALSE]
        assigned <- actual_decisions[points, on = c("id", "time"), which = TRUE]
        points <- points[registration != "A" | is.na(assigned)]
        points[["registration"]][points$registration == "A"] <- "Treatment record"
    }
    points[["kind"]] <- rep("Registration", nrow(points))
    data.table::rbindlist(list(points, treatment))
}
