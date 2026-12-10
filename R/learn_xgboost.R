### learn_xgboost.R --- 
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Oct 28 2024 (09:26) 
## Version: 
## Last-Updated: Dec 10 2026 (11:44) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 149
#----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
##' Learn nuisance-parameter models with xgboost
##'
##' Learns nuisance-parameter models for TMLE and predicts probabilities in
##' intervention-updated data using \code{\link[xgboost]{xgboost}}.
##'
##' @title Nuisance-parameter learner based on xgboost
##' @param character_formula Formula for the nuisance parameter, supplied as a
##'   character string.
##' @param data Data used for learning.
##' @param intervened_data Data used for prediction after intervention variables
##'   have been set according to a regime.
#' @param save_fitted_objects Logical. If \code{TRUE}, store the 
#'   fitted object as element \code{fit}
##' @param reuse_fit Optional fitted object returned by a previous call. If
##'   supplied, skip fitting and only predict in \code{intervened_data}.
##' @param ... Additional arguments passed to \code{\link[xgboost]{xgboost}},
##'   including hyperparameters. Use \code{xgboost.nthreads} to set the
##'   number of threads. The default is two.
##' @return A list with predictions in \code{predicted_values}.
##'   The prediction scale depends on the
##'   XGBoost objective. With \code{save_fitted_objects = TRUE},
##'   \code{fit} contains the fitted model.
##' @seealso \code{\link{superlearn}}, \code{\link{learn_glm}},
##'   \code{\link{learn_glmnet}}, \code{\link{learn_ranger}}
##' @examples
##' if (requireNamespace("xgboost", quietly = TRUE)) {
##'     d <- data.table::data.table(Y = rep(c(0, 1), 10),
##'                                A = rep(c(0, 1, 1, 0), 5),
##'                                L = seq(-1, 1, length.out = 20))
##'     fit <- learn_xgboost("Y ~ A + L", data = d, intervened_data = d,
##'                          xgboost.nrounds = 2L, xgboost.nthreads = 1L)
##'     head(fit$predicted_values)
##' }
##' @export 
##' @author Thomas A. Gerds <tag@@biostat.ku.dk>
learn_xgboost <- function(character_formula,
                          data,
                          intervened_data,
                          save_fitted_objects = FALSE,
                          reuse_fit = NULL,
                          ...){
    if (!requireNamespace("xgboost", quietly = TRUE)) {
        stop("Package 'xgboost' is required for learn_xgboost().", call. = FALSE)
    }
    if (length(reuse_fit) == 0){
        control <- prodlim::SmartControl(call= list(...),
                                         keys=c("xgboost"),
                                         ignore=NULL,
                                         ignore.case=TRUE,
                                         defaults=list("xgboost"=list(max_depth = 2L,
                                                                      learning_rate = 1.0,
                                                                      nrounds = 2L,
                                                                      nthreads = 2L,
                                                                      subsample = 1.0,
                                                                      reg_lambda = 1,
                                                                      objective = "reg:squarederror")),
                                         forced=NULL,
                                         verbose=TRUE)
        # extract the data
        sf <- Publish::specialFrame(stats::formula(character_formula),
                                    data = data,
                                    specials = NULL,
                                    na.action = na.omit)
        Y <- as.numeric(sf$response[[1]])
        ## d <- xgboost::xgb.DMatrix(sf$design, label = Y)
        if (!inherits(try(
                 fit <- do.call(xgboost::xgboost,c(list(x = sf$design,y = Y),control$xgboost))
                ,silent = TRUE),
                 "try-error")){
        }else{
            stop(paste0("\nCould not fit model with xgboost:\n",
                        "Formula: ",character_formula))
        }
    }else{
        fit <- reuse_fit$fit
    }
    predicted_values <- vector(mode = "numeric",length = NROW(intervened_data))
    ivars <- all.vars(formula(character_formula))[-1]
    # remove all other variables to avoid false positive missing values
    intervened_data <- intervened_data[,ivars,with = FALSE]
    # then check for missing values
    no_missing <- !rowSums(is.na(intervened_data))
    intervened_data = intervened_data[no_missing]
    predicted_values[!no_missing] <- as.numeric(NA)
    rhs <- stats::reformulate(attr(stats::terms(stats::formula(character_formula)), "term.labels",exact = TRUE))
    new_model_matrix <- tryCatch(
        Publish::specialFrame(rhs, data = intervened_data, specials = NULL,
                              na.action = na.omit)$design,
        error = function(e) {
            stop("Problem with the design matrix for the xgboost predictions: ",
                 conditionMessage(e), call. = FALSE)
        }
    )
    ## nd <- xgboost::xgb.DMatrix(data = new_model_matrix)
    tryCatch({
        predicted_values[no_missing] <- predict(fit, newdata = new_model_matrix)
    }, error = function(e) {
        stop("Xgboost prediction failed: ", conditionMessage(e), call. = FALSE)
    })
    #parse_learner_output
    output <- list(predicted_values = predicted_values)
    if (isTRUE(save_fitted_objects)){
        output$fit <- fit
    }
    output
}


######################################################################
### learn_xgboost.R ends here
