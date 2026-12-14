### plot_nuisance.R --- 
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: feb 23 2026 (06:38) 
## Version: 
## Last-Updated: Dec 14 2026 (19:49) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 152
#----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
#' Plot beta coefficients from intervention/censoring/outcome models
#'
#' @description
#' Extracts beta coefficients from nuisance parameter models (stored
#' under \code{x$models} with elements \code{time_0}, \dots, \code{time_K}) and
#' visualizes them as either (i) a dot plot with model/outcome identifiers on the
#' x-axis, or (ii) a single-panel "Manhattan-style" plot in which all coefficients
#' from all selected models are shown in one graph.
#'
#' @param x
#' An object fitted with \code{\link{run_rtmle}} containing fitted
#' nuisance-parameter models.
#'
#' @param nodes
#' Character vector. For \code{plot_style = "by_outcome"}, the name of the node
#' within each \code{nth_time} block from which to extract coefficients (e.g.
#' \code{"outcome"} or \code{"censoring"}).
#'
#' @param term
#' Optional filter for coefficient names. If \code{NULL}, all coefficient terms
#' are retained (subject to \code{include_intercept}). If you supply one string,
#' it is treated as a regular expression and matched using \code{grepl()}.
#' If you supply multiple strings, they are matched to exact term names.
#'
#' @param include_intercept
#' Logical. If \code{FALSE} (default), removes \code{"(Intercept)"} from the
#' extracted coefficients when present.
#'
#' @param time_horizon
#' Optional selection of time horizon. If \code{NULL},
#' \code{max(x$time_grid)} is used.
#'
#' @param regime
#' Optional regime selection for continuous-time fits. If \code{NULL},
#' all fitted regimes are used.
#'
#' @param times
#' Optional time selection. If \code{NULL}, all \code{time_*} elements are used.
#' If numeric, values \code{0:K} are translated to names \code{time_0}, \dots.
#' If character, interpreted as names of \code{time_*} elements.
#'
#' @param outcomes
#' Optional filter for model/outcome names within a node. If \code{NULL}, all
#' are retained. If you supply one string, it is treated as a regular expression
#' and matched using \code{grepl()}. If you supply multiple strings, they are
#' matched to exact model names.
#'
#' @param by_outcome_color_by
#' For \code{plot_style = "by_outcome"} only. Character scalar controlling point
#' coloring: \code{"time"} colors by time index; \code{"none"} uses a single
#' color.
#'
#' @param facet_by
#' For \code{plot_style = "by_outcome"} only. Character scalar controlling
#' faceting: \code{"term"} facets by coefficient term; \code{"time"} facets by
#' time index; \code{"none"} uses a single panel.
#'
#' @param point_alpha
#' Numeric in \code{[0,1]}. Point transparency passed to \code{geom_point()}.
#'
#' @param point_size
#' Numeric. Point size passed to \code{geom_point()}.
#'
#' @param plot_style
#' Character scalar. Selects plotting style:
#' \describe{
#'   \item{\code{"by_outcome"}}{Dot plot with model/outcome identifiers on the
#'   x-axis and beta coefficients on the y-axis (optionally colored/faceted).}
#'   \item{\code{"manhattan"} (default)}{Single-panel plot showing all coefficients from
#'   all selected models. The x-axis corresponds to an ordering of models by time
#'   (\code{time_0}, \dots, \code{time_K}) and, within each time, by node and
#'   outcome.
#' }}
#'
#' @param manhattan_color_by
#' For \code{plot_style = "manhattan"} only. Character scalar controlling point
#' coloring: \code{"node"} (regime, censoring, or outcome), \code{"time"}
#' (time index), \code{"term"} (coefficient term), or \code{"none"} (single
#' color).
#'
#' @param show_x_labels
#' For \code{plot_style = "manhattan"} only. Logical. If \code{TRUE}, shows the
#' full categorical labels for each model position on the x-axis. For large
#' numbers of models this may be slow and unreadable; by default labels are
#' hidden.
#'
#' @return
#' The function displays the plot. For \code{plot_style = "by_outcome"}, it plots
#' and returns a list with \code{data}, the coefficient table, and
#' saves the plot in \code{plot}, the \code{ggplot} object. For \code{plot_style = "manhattan"},
#' it invisibly returns the \code{ggplot} object directly, but plots
#' the object using \code{plotly::ggplotly()} if the \code{plotly} package is available.
#' It also contains \code{x_cat} and \code{x_index}, which identify model positions.
#'
#' @details
#' Coefficients are extracted from \code{$fit} entries assumed to be sparse column
#' matrices (dimension \code{p x 1}), for example, obtained using \code{learn_glmnet} or \code{learn_glm}. 
#' Term names are obtained from row names of
#' \code{$fit}. If no row names are present, generic names \code{beta_1}, \dots,
#' are assigned.
#'
#' In \code{plot_style = "manhattan"}, the x-axis represents an ordering of
#' distinct model identifiers defined by time, node grouping, node name and model
#' name. All coefficient terms for a given model are plotted at the same x
#' position, producing a vertical "stack" of points per model.
#'
#' @seealso
#' \code{\link{run_rtmle}}, \code{\link{coef.rtmle}},
#' \code{\link[ggplot2]{ggplot}}, \code{\link[ggplot2]{geom_point}}
#' @examples
#' data(rtmle_object)
#' out <- plot_model_coefficients(rtmle_object, plot_style = "by_outcome")
#' names(out)
#' 
#' @importFrom ggplot2 ggplot aes geom_point geom_hline theme_bw labs theme element_text element_blank position_jitter facet_wrap
#' @importFrom Matrix as.matrix
#' 
#' @export
plot_model_coefficients <- function(x,
                                    time_horizon,
                                    regime,
                                    times = NULL,
                                    nodes,
                                    term = NULL,
                                    include_intercept = FALSE,
                                    outcomes = NULL,
                                    by_outcome_color_by = c("time", "none"),
                                    facet_by = c("term", "time", "none"),
                                    point_alpha = 0.8,
                                    point_size = 2.2,
                                    plot_style = c("manhattan", "by_outcome"),
                                    manhattan_color_by = c("node", "time", "term", "none"),
                                    show_x_labels = FALSE) {
    time_label <- NULL
    if (!isTRUE(x$continuous_time) && !(x$learner$fun[[1]] %chin% c("learn_glmnet","learn_glm"))){
        stop("Can only plot regression coefficients when fitter is either learn_glm or learn_glmnet")
    }
    outcome <- nth_time <- x_index <- terms <- node <- x_cat <- NULL
    by_outcome_color_by <- match.arg(by_outcome_color_by)
    facet_by <- match.arg(facet_by)
    plot_style <- match.arg(plot_style)
    manhattan_color_by <- match.arg(manhattan_color_by)

    if (missing(time_horizon) || is.null(time_horizon)){
        time_horizon <- max(x$run_time_horizons)
    }else{
        stopifnot(length(time_horizon) == 1)
        stopifnot(time_horizon %in% x$time_grid)
    }

    if (!missing(regime) && !is.null(regime)) {
        stopifnot(length(regime) == 1, regime %in% names(x$regimes))
    } else regime <- NULL

    if (is.null(x$models) || !is.list(x$models)) stop("Expected x$models to be a list.")
    if (!requireNamespace("Matrix", quietly = TRUE)) stop("Package 'Matrix' is required.")
    if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
    
    # ---- choose time elements ----
    time_names <- names(x$models)
    if (is.numeric(times)){
        times <- paste0("time_",times)
        selected_times <- intersect(time_names, times)
    }else if (is.character(times)) {
        selected_times <- intersect(time_names, times)
    }else if (isTRUE(x$continuous_time)){
        selected_times <- c(grep("^time_", time_names, value = TRUE), "shared")
    }else{
        selected_times <- paste0("time_",x$time_grid[x$time_grid<time_horizon])
    }
    if (length(selected_times) == 0) stop("No matching time_* elements found in x$models for 'times'.")
    
    # ---- extract long table ----
    df <- stats::coef(x, time_horizon = time_horizon)
    if (isTRUE(x$continuous_time) && !is.null(regime)) df <- df[df$regime %in% c(regime, "censoring")]
    df[,nth_time := suppressWarnings(as.integer(sub("^time_", "", time)))]
    # Labels and ordering must use the numeric node index.  Ordering the
    # original `time_*` strings would put time_10 before time_2.
    time_levels <- sort(unique(df$nth_time[!is.na(df$nth_time)]))
    df[,time_label := factor(ifelse(time == "shared", "Shared", as.character(nth_time)),
                             levels = c(as.character(time_levels), "Shared"))]
    ## df[,time_label := factor(
            ## nth_time,
            ## levels = unique(nth_time),
            ## labels = as.character(x$time_grid_labels[1:length(unique(nth_time))])
        ## )]
    if (!include_intercept){
        df <- df[terms != "(Intercept)"]
    }
    
    if (length(selected_times)>0){
        df <- df[time %in% selected_times]
    }


    if (!is.null(term)){
        df <- df[terms %in% term]
    }
    if (!missing(nodes)) df <- df[node %in% nodes]
    if (length(outcomes) == 1L) df <- df[grepl(outcomes, outcome)]
    if (length(outcomes) > 1L) df <- df[outcome %in% outcomes]
    if (!nrow(df)) stop("No coefficients match the selected models and terms.")

    # -------------------------
    # PLOTTING
    # -------------------------
    if (plot_style == "by_outcome") {
        gg <- ggplot2::ggplot(df, ggplot2::aes(x = outcome, y = beta))

        if (by_outcome_color_by == "time") {
            gg <- gg + ggplot2::geom_point(
                                    ggplot2::aes(color = time_label),
                                    alpha = point_alpha, size = point_size,
                                    position = ggplot2::position_jitter(width = 0.15, height = 0)
                                ) + ggplot2::labs(color = "time")
        } else {
            gg <- gg + ggplot2::geom_point(
                                    alpha = point_alpha, size = point_size,
                                    position = ggplot2::position_jitter(width = 0.15, height = 0)
                                )
        }

        gg <- gg +
            ggplot2::geom_hline(yintercept = 0, linetype = 2) +
            ggplot2::labs(
                         x = "Outcome (model name)",
                         y = "Beta coefficient",
                         title = ""
                     ) +
            ggplot2::theme_bw() +
            ggplot2::theme(
                         axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                         panel.grid.minor = ggplot2::element_blank()
                     )

        if (facet_by == "term") gg <- gg + ggplot2::facet_wrap(~ terms, scales = "free_y")
        if (facet_by == "time") gg <- gg + ggplot2::facet_wrap(~ time_label)

        print(gg)
        return(invisible(list(data = df, plot = gg)))
    }

    # ---- manhattan style: SINGLE PANEL ----
    # Create a single categorical x-axis label per (time, node, outcome),
    # and then plot ALL betas (terms) vertically at that x position.

    # Build the x "outcome variable" label
    # (includes node so Placebo vs Lira stays distinct)
    df[,x_cat := paste0(time," | ",node," | ",outcome)]

    # Determine ordering for x_cat
    data.table::setorderv(df, c("nth_time", "node", "outcome"))
    x_levels <- unique(df$x_cat)
    df[,x_cat := factor(x_cat, levels = x_levels)]
    # Manhattan-like numeric x index (better for huge axes)
    df[,x_index := as.integer(x_cat)]

    # Aesthetics mapping
    aes_base <- ggplot2::aes(x = x_index, y = beta)
    if (manhattan_color_by == "time") {
        aes_base <- ggplot2::aes(x = x_index, y = beta, color = factor(nth_time))
    } else if (manhattan_color_by == "node") {
        aes_base <- ggplot2::aes(x = x_index, y = beta, color = node)
    } else if (manhattan_color_by == "term") {
        aes_base <- ggplot2::aes(x = x_index, y = beta, color = terms)
    }

    gg <- ggplot2::ggplot(df, aes_base)
    suppressWarnings(gg <- gg+ ggplot2::geom_point(alpha = point_alpha, size = point_size,
                                                   ggplot2::aes(
                                                                text = paste0(
                                                                    "Time: ", time_label,
                                                                    "<br>Node: ", node,
                                                                    "<br>Outcome: ", outcome,
                                                                    "<br>Term: ", terms,
                                                                    "<br>Beta: ", signif(beta, 4)
                                                                ))))
    gg <- gg+ ggplot2::geom_hline(yintercept = 0, linetype = 2) +
        ggplot2::labs(
                     x = "Models ordered by time and node group",
                     y = "Beta coefficient",
                     title = "Nuisance-model coefficients",
                     color = if (manhattan_color_by == "none") NULL else manhattan_color_by
                 ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
                     panel.grid.minor = ggplot2::element_blank(),
                     axis.ticks.x = ggplot2::element_blank(),
                     axis.text.x  = if (show_x_labels)
                                        ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)
                                    else
                                        ggplot2::element_blank()
                 )

    if (show_x_labels) {
        # NOTE: for many x-levels this will be unreadable/slow.
        gg <- gg + ggplot2::scale_x_continuous(
                                breaks = seq_along(x_levels),
                                labels = x_levels
                            )
    }
    if (requireNamespace("plotly", quietly = TRUE)) {
        print(plotly::ggplotly(gg,tooltip = "text"))
    }else{
        print(gg)
    }
    invisible(gg)
}

######################################################################
### plot_nuisance.R ends here
