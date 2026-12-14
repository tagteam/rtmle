#' @keywords internal
#' @details
#' For a new analysis, start with \code{\link{rtmle_init}}.
#' Use \code{\link{add_long_data}} and \code{\link{discretize_data}} for
#' record data, or \code{\link{add_wide_data}} for data already on the discrete-time format.
#' After \code{\link{prepare_rtmle_data}}, define regimes and targets with
#' \code{\link{regime}} and \code{\link{target}}.
#' Set the model formulas for nuisance parameter learners with \code{\link{model_formula}}, then run the
#' analysis with \code{\link{run_rtmle}}.
"_PACKAGE"

## usethis namespace: start
#' @importFrom stats pnorm qnorm sd coef formula glm.control na.fail na.omit na.pass predict quasibinomial time model.frame model.matrix
#' @importFrom data.table %chin% .BY .EACHI .GRP .I .N .NGRP .SD := copy  data.table set setkey setkeyv setnames setDT as.data.table uniqueN rbindlist setcolorder
#' @importFrom survival Surv
#' @useDynLib rtmle, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom ggplot2 autoplot
#' @importFrom ggplot2 autoplot ggplot geom_point geom_line geom_smooth theme_minimal aes ylab xlab scale_x_continuous ggtitle
#' @importFrom riskRegression predictRisk
#' @importFrom utils setTxtProgressBar txtProgressBar
NULL
## usethis namespace: end
