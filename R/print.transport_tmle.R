#' Print a fitted transport TMLE
#'
#' Prints separate tables for the outcome risks, the usual-care dropout risk,
#' and the calibration multiplier, with influence-function standard errors
#' and 95% confidence intervals.
#'
#' @param x A fitted object returned by [run_transport_tmle()].
#' @param ... Arguments passed to the data frame print method, such as `digits`.
#' @return The fitted object, invisibly.
#' @md
#' @export
print.transport_tmle <- function(x, ...) {
    estimates <- x$estimate
    benchmark <- x$benchmark
    delta <- x$delta
    if ("benchmark" %in% rownames(estimates)) {
        benchmark <- estimates["benchmark", , drop = FALSE]
    }
    if ("delta" %in% rownames(estimates)) {
        delta <- estimates["delta", , drop = FALSE]
    }
    estimates <- estimates[rownames(estimates) %in% c("transported", "calibrated"), , drop = FALSE]
    if (!"calibrated" %in% rownames(estimates)) {
        estimates <- rbind(estimates, x$calibrated)
    }
    print_table <- function(estimates, ...) {
        if (!all(c("lower", "upper") %in% names(estimates))) {
            estimates <- transport_confidence_limits(estimates)
        }
        headings <- c("Estimate", "Std. error", "95% CI lower", "95% CI upper")
        print(stats::setNames(estimates, headings), ...)
    }
    descriptions <- c(
        transported = "Outcome risk in the target subgroup under the source policy (delta = 1).",
        calibrated = "Outcome risk in the target subgroup under the calibrated policy."
    )
    rows <- rownames(estimates)
    cat("Transport TMLE\n\nOutcome risks\n")
    print_table(estimates, ...)
    cat("", paste0(rows, " - ", descriptions[rows]), "", sep = "\n")
    if (!is.null(benchmark)) {
        cat("\nUsual-care dropout risk\n")
        print_table(benchmark, ...)
    }
    if (!is.null(delta)) {
        cat("\nCalibration multiplier\n")
        print_table(delta, ...)
        cat("\ndelta - Multiplier on the source policy's odds of first treatment dropout.\n")
    }
    invisible(x)
}
