### add_long_data.R ---
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Jul 25 2024 (11:24)
## Version:
## Last-Updated: Dec 14 2026 (19:47) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 90
#----------------------------------------------------------------------
##
### Commentary:
##
### Change Log:
#----------------------------------------------------------------------
## ### Code:
#' Add long-format data to an rtmle object
#'
#' Adds long-format outcome, censoring, competing-event, treatment, and
#' time-varying covariate data.
##' @title Add long-format data
#' @param x An object of class \code{"rtmle"}, created by
#'   \code{\link{rtmle_init}}.
#' @param outcome_data A data frame with two columns. The first column
#'   is the subject identifier and needs to be named as \code{x$names$id}.
#'   The second column is called \code{"date"} and contains outcome event times either as
#'   calendar dates or as numeric values. Date values are used by \code{discretize_data} to calculate
#'   durations from a subject specific start of followup date. Numeric values are typically  
#'   pre-computed durations since a start of followup date.
#'   Only subjects who experience an outcome event should have rows. In case of multiple rows per
#'   subject only the first occurrence is stored.
#' @param censored_data Similar as \code{outcome_data} but with dates and duration indicating
#'   end-of-followup instead of outcome event. Only subjects who are lost to followup before the outcome/competing revent should have rows.
#'   In case of multiple rows per
#'   subject only the first occurrence is stored.
#' @param competing_data Similar as \code{outcome_data} but with dates and duration indicating
#'   a competing event instead of an outcome event. Only subjects who experience a competing event should have rows.
#' In case of multiple rows per
#'   subject only the first occurrence is stored.
#' @param timevar_data A named list of data frames for treatment and
#'   time-varying covariates. Each data frame must contain the subject
#'   identifier initialized as \code{x$names$id} and date information: 
#'   either a single variable called \code{"date"} or two columns called \code{"start_date"} and \code{"end_date"}. 
#'   The date information is either provided as calendar dates or as pre-computed durations since
#'   a start of followup date. In addition, the data frame may 
#'   contain a \code{value} column. No entry, one row, or multiple rows per subject are allowed.
#' @details For discrete-time analyses, name the time column \code{date}.
#'   Supply calendar dates or numeric durations since the start of follow-up.
#'   If an outcome, censoring, or competing-event table contains multiple
#'   rows for one subject, the earliest row is stored. An empty table with the
#'   identifier and time columns indicates that no events of that type were observed.
#'
#'   For continuous-time analyses, use the time column configured in
#'   \code{\link{rtmle_init}} or \code{date}. Supply numeric times relative
#'   to baseline. Treatment uses a table named \code{A} with binary values.
#'   A covariate point table without a \code{value} column records recurrent
#'   events. The censoring table may contain \code{event = "tauend"} for
#'   administrative end of follow-up. Supply the baseline data using
#'   \code{\link{add_baseline_data}}.
#' @param event_data Optional combined event table for continuous-time analysis.
#'   Supply identifier, time, \code{event} and binary \code{A} columns.
#'   Use \code{"Y"}, \code{"D"}, \code{"C"}, and \code{"tauend"} for terminal
#'   events, or the configured outcome, competing-event and censoring names.
#'   Other labels identify non-terminal events. Supply either this table or
#'   separate long-format tables.
#' @param time_covariates Character vector selecting covariate columns in
#'   \code{event_data}. By default, all columns other than the identifier, time,
#'   event and treatment are used.
#' @param ... Named data-frame arguments for treatment or time-varying
#'   covariates. This is an alternative to passing those data frames through
#'   \code{timevar_data}.
#' @seealso \code{\link{rtmle_init}}, \code{\link{add_baseline_data}},
#'   \code{\link{add_wide_data}}, \code{\link{discretize_data}},
#'   \code{\link{prepare_rtmle_data}}
#' @return The modified \code{rtmle} object.
#' @author Thomas A. Gerds <tag@@biostat.ku.dk>
#' @examples
#' data(simulated_cohort)
#' ld <- register_format(simulated_cohort)
#' x <- rtmle_init(time_grid = seq(0,20,4),name_id = "id",
#'                 name_outcome = "stroke",name_competing = "death",
#'                 name_censoring = "dropout",censored_label = "censored")
#' x <- add_long_data(x,
#'                    outcome_data=ld$timevar_data$stroke[!duplicated(id)],
#'                    censored_data=ld$timevar_data$dropout,
#'                    competing_data=ld$timevar_data$death,
#'                    timevar_data=ld$timevar_data[c("bleeding","changeSBP","A","B")])
#' # alternative way to pass the time-varying covariates/treatments
#' x <- add_long_data(x,
#'                    outcome_data=ld$timevar_data$stroke[!duplicated(id)],
#'                    censored_data=ld$timevar_data$dropout,
#'                    competing_data=ld$timevar_data$death,
#'                    bleeding=ld$timevar_data[["bleeding"]],
#'                    changeSBP=ld$timevar_data[["changeSBP"]],
#'                    A=ld$timevar_data[["A"]],
#'                    B=ld$timevar_data[["B"]])
#' names(x$long_data)
#' x$long_data$outcome_data
#' x$long_data$competing_data
#' x$long_data$censored_data
#' x$long_data$timevar_data
#'
#' # Continuous-time event histories
#' x <- rtmle_init(c(0, 5), name_id = "id", name_time = "time",
#'                 name_outcome = "Y", name_competing = "D",
#'                 name_censoring = "C")
#' x <- add_baseline_data(x, data.frame(id = 1:4, A = c(0, 1, 0, 1),
#'                                      L1 = c(10, 20, 30, 40),
#'                                      L2 = c(100, 200, 300, 400)))
#'
#' # One table: event labels identify treatment and covariate updates.
#' events <- data.frame(
#'     id = c(1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4),
#'     time = c(1, 2, 4, 1, 2, 4, 1, 2, 4, 1, 2),
#'     event = c("A", "visit", "Y", "A", "visit", "D", "A", "visit", "C", "A", "visit"),
#'     A = c(1, 1, 1, 1, 1, 1, 0, 0, 0, 1, 1),
#'     L1 = c(11, 12, 13, 21, 22, 22, 31, 32, 32, 41, 42),
#'     L2 = c(101, 102, 103, 201, 202, 202, 301, 302, 302, 401, 402)
#' )
#' x_events <- add_long_data(x, event_data = events)
#' x_events <- prepare_rtmle_data(x_events, continuous_time = TRUE,
#'                                treatment_decision_times = "A", min_events = 0)
#'
#' # Equivalent separate tables: each point table has an id, time and value.
#' outcomes <- data.frame(id = 1, time = 4)
#' competing <- data.frame(id = 2, time = 4)
#' censoring <- data.frame(id = 3, time = 4)
#' treatment <- data.frame(id = 1:4, time = 1, value = c(1, 1, 0, 1))
#' # Both covariates change at treatment visits and other visits; subject 1
#' # also has measurements recorded at the time of the outcome.
#' measurement_id <- c(1, 1, 1, 2, 2, 3, 3, 4, 4)
#' measurement_time <- c(1, 2, 4, 1, 2, 1, 2, 1, 2)
#' l1 <- data.frame(id = measurement_id, time = measurement_time,
#'                  value = c(11, 12, 13, 21, 22, 31, 32, 41, 42))
#' l2 <- data.frame(id = measurement_id, time = measurement_time,
#'                  value = c(101, 102, 103, 201, 202, 301, 302, 401, 402))
#' # Terminal-time measurements are not separate covariate events.
#' x_tables <- add_long_data(x, outcome_data = outcomes,
#'                            censored_data = censoring, competing_data = competing,
#'                            timevar_data = list(A = treatment, L1 = l1, L2 = l2))
#' x_tables <- prepare_rtmle_data(x_tables, continuous_time = TRUE,
#'                                treatment_decision_times = "A", min_events = 0)
#' # Subject 4 has no terminal event; preparation infers tauend at time 6.
#' x_tables$long_data$censored_data
#' all.equal(x_events$prepared_data, x_tables$prepared_data)
#' @export
add_long_data <- function(x,
                          outcome_data,
                          censored_data,
                          competing_data,
                          timevar_data,
                          ...,
                          event_data = NULL,
                          time_covariates = NULL){
    if (!is.null(event_data)) {
        if (!missing(outcome_data) || !missing(censored_data) || !missing(competing_data) ||
            !missing(timevar_data) || length(list(...)))
            stop("event_data cannot be combined with separate long-data inputs.")
        if (!is.data.frame(event_data))
            stop("event_data must be a data frame.")
        x$long_data <- list(event_data = data.table::copy(data.table::as.data.table(event_data)),
                            time_covariates = time_covariates)
        x$progress$substracted_start_followup_date <- FALSE
        x$progress$discretized_outcome <- FALSE
        x$progress$discretized_grid <- NULL
        return(continuous_invalidate(x))
    }
    if (!is.null(time_covariates)) stop("time_covariates is only used with event_data.")
    if (!is.null(x$long_data$event_data)) x$long_data <- NULL
    id_name <- x$names$id
    continuous <- isTRUE(x$continuous_time)
    time_names <- unique(c("date", x$names$time))
    if (is.null(x$progress)) x$progress <- list()
    if(missing(timevar_data)) timevar_data <- NULL
    if(missing(outcome_data)) outcome_data <- NULL
    if(missing(censored_data)) censored_data <- NULL
    if(missing(competing_data)) competing_data <- NULL
    if (length(timevar_data)>0){
        if (!is.list(timevar_data) || is.data.frame(timevar_data) || is.null(names(timevar_data))) {
            stop("Argument timevar_data must be a named list of data.frames.")
        }
    }
    # A new long-format data set may contain calendar dates even when a
    # previous call to discretize_data() readily converted dates to time-on-study
    # values. Setting the following variables forces discretize_data() to
    # re-evaluate the date representation and the event histories.
    x$progress$substracted_start_followup_date <- FALSE
    x$progress$discretized_outcome <- FALSE
    x$progress$discretized_grid <- NULL
    ## Add timevar_data supplied by dots:
    dots <- list(...)
    if (length(dots) == 0) {
        dots <- NULL
    } else {
        bad <- is.null(names(dots)) || any(names(dots) == "")
        if (bad) stop("All ... arguments must be named.")
    }
    timevar_data = c(timevar_data,dots)
    if(!is.null(timevar_data)){
        for (name in names(timevar_data)){
            if (!is.data.frame(timevar_data[[name]])) {
                stop("Element ", name,
                     " of argument 'timevar_data' must be a data.frame.")
            }
            current_data <- copy(as.data.table(timevar_data[[name]]))
            if (!(id_name %in% names(current_data))){
                stop(paste0("Element ",
                            name,
                            " of argument 'timevar_data' does not have a variable called '",
                            id_name, "'."))
            }

            time_name <- intersect(time_names, names(current_data))[1L]
            has_interval <- all(c("start_date", "end_date") %in%
                                names(current_data))
            allowed_names <- if (has_interval) {
                c(id_name, "start_date", "end_date", "value")
            } else if (!is.na(time_name)) {
                c(id_name, time_name, "value")
            } else {
                character()
            }
            if (length(allowed_names) == 0L ||
                length(setdiff(names(current_data), allowed_names)) > 0L) {
                stop(paste0(
                    "Element ", name,
                    " of argument 'timevar_data' is inconsistent with the ",
                    "accepted formats: (id,", time_names[1L], "), (id,",
                    time_names[1L], ",value), ",
                    "(id,start_date,end_date), or ",
                    "(id,start_date,end_date,value)."
                ))
            }

            order_names <- c(id_name, if (has_interval) "start_date" else time_name)
            data.table::setorderv(current_data, order_names)

            if (match(name,names(x$long_data$timevar_data),nomatch = 0)>0){
                # replace existing element
                x$long_data$timevar_data[[name]] <- current_data
            }
            else{
                # append
                tv <- list(current_data)
                names(tv) <- name
                x$long_data$timevar_data <- c(x$long_data$timevar_data,tv)
            }
        }
    }
    nv = c(list(outcome_data,censored_data,competing_data))
    names(nv) = c("outcome_data","censored_data","competing_data")
    nv <- nv[vapply(nv, function(records) {
        NROW(records) > 0L || (is.data.frame(records) && id_name %in% names(records) &&
                              any(time_names %in% names(records)))
    }, logical(1))]
    # check if id variable is stored
    for (name in names(nv)){
        if (!is.data.frame(nv[[name]])) {
            stop("Element ", name, " must be a data.frame.")
        }
        current_data <- copy(as.data.table(nv[[name]]))
        time_name <- intersect(time_names, names(current_data))[1L]
        if (!id_name %in% names(current_data) || is.na(time_name)) {
            stop("Element ", name, " must contain variables called '", id_name,
                 "' and '", paste(time_names, collapse = "' or '"), "'.")
        }
        data.table::setorderv(current_data, c(id_name, time_name))
        current_data <- current_data[!duplicated(current_data[[id_name]])]
        x$long_data[[name]] <- current_data
    }
    if (!missing(censored_data) && !is.null(censored_data)) {
        attr(x$long_data$censored_data, "inferred_censoring") <- NULL
    }
    if (continuous) x <- continuous_invalidate(x)
    x
}


######################################################################
### add_long_data.R ends here
