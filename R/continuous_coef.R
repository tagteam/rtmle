continuous_coef <- function(object, horizon) {
    extract <- function(summary, time, regime, node, outcome) {
        if (is.list(summary) && "selected_beta" %in% names(summary)) summary <- summary$selected_beta
        if (inherits(summary, "constant_probability")) summary <- stats::setNames(0, "")
        if (length(dim(summary)) == 2L && ncol(summary)) {
            summary <- stats::setNames(as.numeric(summary[, 1L]), rownames(summary))
        }
        if (is.list(summary)) {
            return(data.table::rbindlist(lapply(seq_along(summary), function(i) {
                rows <- extract(summary[[i]], time, regime, node, outcome)
                if (NROW(rows)) rows[["stratum"]] <- i
                rows
            }), fill = TRUE))
        }
        if (!is.numeric(summary) || !length(summary) || is.null(names(summary))) return(NULL)
        data.table::data.table(time = time, regime = regime, node = node, outcome = outcome,
                               terms = names(summary), beta = as.numeric(summary), stratum = NA_integer_)
    }
    models <- object$models
    time_blocks <- grep("^time_[0-9]+$", names(models), value = TRUE)
    key <- paste0("sequence_time_", horizon)
    rows <- lapply(time_blocks, function(time) {
        block <- models[[time]]
        data.table::rbindlist(lapply(names(block), function(node) {
            data.table::rbindlist(lapply(names(block[[node]]), function(outcome) {
                model <- block[[node]][[outcome]]
                if (node == "outcome") {
                    return(data.table::rbindlist(lapply(names(model$fit), function(regime) {
                        extract(model$fit[[regime]][[key]]$fit_summary, time, regime, node, outcome)
                    })))
                }
                extract(model$fit_summary, time, node, node, outcome)
            }))
        }))
    })
    for (name in names(models$censoring)) {
        rows[[length(rows) + 1L]] <- extract(models$censoring[[name]]$fit_summary, "shared",
                                            "censoring", "censoring", name)
    }
    coefficients <- data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
    if (!nrow(coefficients))
        stop("No fitted model at this horizon reports regression coefficients.")
    coefficients
}
