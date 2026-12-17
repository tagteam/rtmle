### learn_ranger.R --- 
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Oct 28 2024 (09:26) 
## Version: 
## Last-Updated: Dec 10 2026 (11:41) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 95
#----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
##' Learn nuisance-parameter models with ranger
##'
##' Learns nuisance-parameter models for TMLE and predicts probabilities in
##' intervention-updated data using \code{\link[ranger]{ranger}}.
##'
##' @title Nuisance-parameter learner based on ranger
##' @param character_formula Formula for the nuisance parameter, supplied as a
##'   character string.
##' @param data Data used for learning.
##' @param intervened_data Data used for prediction after intervention variables
##'   have been set according to a regime.
#' @param save_fitted_objects Logical. If \code{TRUE}, store the 
#'   fitted object as element \code{fit}
##' @param reuse_fit Optional fitted object returned by a previous call. If
##'   supplied, skip fitting and only predict in \code{intervened_data}.
##' @param ... Additional arguments passed to \code{\link[ranger]{ranger}},
##'   including hyperparameters.
##' @return A list with predictions in \code{predicted_values}. Predictions are probabilities for a binary
##'   response and regression predictions otherwise. With
##'   \code{save_fitted_objects = TRUE}, \code{fit} contains the fitted forest.
##' @seealso \code{\link{superlearn}}, \code{\link{learn_glm}},
##'   \code{\link{learn_glmnet}}, \code{\link{learn_xgboost}}
##' @examples
##' d <- data.table::data.table(Y = factor(rep(c(0, 1), 10)),
##'                             A = rep(c(0, 1, 1, 0), 5),
##'                             L = seq(-1, 1, length.out = 20))
##' if (requireNamespace("ranger", quietly = TRUE)) {
##' predicted <- learn_ranger("Y ~ A + L", data = d, intervened_data = d,
##'                           num.trees = 10, min.node.size = 1)
##' head(predicted$predicted_values)
##' }
##' @export 
##' @author Thomas A. Gerds <tag@@biostat.ku.dk>
learn_ranger <- function(
                         character_formula,
                         data,
                         intervened_data,
                         save_fitted_objects = FALSE,
                         reuse_fit = NULL,
                         ...
                         ){
    if (!requireNamespace("ranger", quietly = TRUE)) {
        stop("Package 'ranger' is required for learn_ranger().", call. = FALSE)
    }
    if (length(reuse_fit) == 0){
        # extract the data
        model_frame <- stats::model.frame(stats::formula(character_formula),
                                          data = data,
                                          drop.unused.levels = TRUE,
                                          na.action = na.omit)
        Y <- model_frame[[1L]]
        probability <- length(unique(Y)) == 2L && (is.factor(Y) || all(Y %in% 0:1))
        # predictRisk uses column two. With a numeric response ranger
        # orders columns by first occurrence, so 1 can come first.
        if (probability && !is.factor(Y))
            model_frame[[1L]] <- factor(Y, levels = 0:1)
        if (!inherits(
                 try(
                     fit <- ranger::ranger(formula = stats::formula(character_formula),
                                           data = model_frame,
                                           probability = probability,
                                           write.forest = TRUE, importance = 'none', 
                                           ...)
                    ,silent = TRUE),
                 "try-error")){
        }else{
            stop(paste0("\nCould not fit model with ranger:\n",
                        "Formula: ",character_formula))
        }
    }else{
        fit <- reuse_fit$fit
        probability <- identical(fit$treetype, "Probability estimation")
    }
    predicted_values <- vector(mode = "numeric",length = NROW(intervened_data))
    ivars <- all.vars(formula(character_formula))[-1]
    # remove all other variables to avoid false positive missing values
    intervened_data <- intervened_data[,ivars,with = FALSE]
    # then check for missing values
    no_missing <- !rowSums(is.na(intervened_data))
    predicted_values[!no_missing] <- as.numeric(NA)
    tryCatch({
        if (probability) {
            predicted_values[no_missing] <- riskRegression::predictRisk(
                fit, newdata = intervened_data[no_missing])
        } else {
            predicted_values[no_missing] <- stats::predict(
                fit, data = intervened_data[no_missing], importance = "none")$predictions
        }
    }, error = function(e) {
        stop("Ranger prediction failed: ", conditionMessage(e), call. = FALSE)
    })
    #parse_learner_output
    output <- list(predicted_values = predicted_values)
    if (isTRUE(save_fitted_objects)){
        output$fit <- fit
    }
    output
}


######################################################################
### learn_ranger.R ends here
