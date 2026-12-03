### learn_picasso.R --- 
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Sep 23 2024 (16:42) 
## Version: 
## Last-Updated: Dec  2 2026 (11:33) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 196
#----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
##' Learn nuisance-parameter models with picasso
##'
##' Learns nuisance-parameter models for TMLE and predicts probabilities in
##' intervention-updated data using \code{\link[picasso]{picasso}}.
##'
##' @title Nuisance-parameter learner based on picasso
##' @param character_formula Formula for the nuisance parameter, supplied as a
##'   character string.
##' @param data Data used for learning.
##' @param intervened_data Data used for prediction after intervention variables
##'   have been set according to a regime.
##' @param selector Character value controlling how the penalty parameter
##'   \code{lambda} is selected. If \code{"undersmooth"}, use the least
##'   penalized value that still fits the model. The other options,
##'   \code{"min"} and \code{"1se"}, are described in
##'   \code{\link[picasso]{cv.picasso}}.
##' @param lambda Penalty parameter passed to \code{\link[picasso]{picasso}} or
##'   \code{\link[picasso]{cv.picasso}}.
##' @param gamma Concavity parameter for MCP and SCAD penalties. See
##'   \code{\link[picasso]{picasso}}.
##' @param method Penalty type. Supported values are "l1" (lasso), "mcp", and "scad".
##' See \code{\link[picasso]{picasso}} for details.
##' @param family Passed to \code{\link[picasso]{picasso}} or
##'   \code{\link[picasso]{cv.picasso}}.
##' @param nfolds Number of folds for cross-validation. Default is 10.
##' @param type.measure Loss function used for cross-validation. Default is
##'   deviance.
#' @param save_fitted_objects Logical. If \code{TRUE}, store the 
#'   fitted object as element \code{fit}
##' @param reuse_fit Optional fitted object returned by a previous call. If
##'   supplied, skip fitting and only predict in \code{intervened_data}.
##' @param ... Additional arguments passed to \code{\link[picasso]{picasso}}.
##' @return A list whose first element, \code{predicted_values}, is a vector of
##'   predicted probabilities. Element \code{fit} contains the selected
##'   coefficients, and element \code{object} contains the fitted model.
##' @seealso \code{\link{superlearn}}, \code{\link{learn_ranger}},
##'   \code{\link{learn_glm}}, \code{\link{learn_xgboost}}
##' @examples
##' d <- data.table::data.table(Y = rep(c(0, 1), 10),
##'                             A = rep(c(0, 1, 1, 0), 5),
##'                             L = seq(-1, 1, length.out = 20))
##' predicted <- learn_picasso("Y ~ A + L", data = d, intervened_data = d,
##'                           lambda = 0.01)
##' predicted2 <- learn_picasso("Y ~ A + L", data = d, intervened_data = d,
##'                            method="mcp", lambda = 0.01, gamma = 3)
##' predicted3 <- learn_picasso("Y ~ A + L", data = d, intervened_data = d,
##'                            method="scad", lambda = 0.01, gamma = 3)
##' set.seed(6)
##' predicted4 <- learn_picasso("Y ~ A + L", data = d, intervened_data = d,
##'                                          selector = "min",nlambda = 10)
##' head(predicted$predicted_values)
##' predicted$selected.lambda
#' @export
learn_picasso <- function(character_formula,
                         data,
                         intervened_data,
                         selector = "undersmooth",
                         lambda = NULL,
                         gamma = 3,
                         family,
                         nfolds = 10,
                         type.measure = "deviance",
                         method = "l1",
                         save_fitted_objects = FALSE,
                         reuse_fit = NULL,
                         ...){
    requireNamespace("picasso")
    RHS <- stats::formula(stats::delete.response(stats::terms(stats::formula(character_formula))))
    if (length(reuse_fit) == 0){
        ## requireNamespace("riskRegression")
        model_frame <- stats::model.frame(stats::formula(character_formula),
                                          data = data,
                                          drop.unused.levels = FALSE,
                                          na.action = na.omit)
        Y <- as.numeric(model_frame[[1]])
        if (missing(family)){
            family <- ifelse(length(unique(Y))>2,"gaussian","binomial")
        }
        # Use the same complete cases for predictors and response, regardless
        # of the caller's global na.action option.
        X <- stats::model.matrix(RHS,data = model_frame)
        args <- list(X = X,Y = Y,lambda = lambda,gamma = gamma,family = family, method = method, ...)
        args <- args[unique(names(args))]
        if (length(lambda) == 1 || selector == "undersmooth"){
            fit <- do.call(picasso::picasso,args)
            selected.lambda <- fit$lambda[length(fit$lambda)]
            selected.beta <- fit$beta[,match(selected.lambda,fit$lambda,nomatch = NCOL(fit$beta)),drop = FALSE]
            fit_summary <- list(selected_lambda = selected.lambda,selected_beta = selected.beta)
        }else{
            # forcing cv
            stopifnot(selector%in%c("min","1se"))
            args <- c(list(type.measure = type.measure,nfolds = nfolds),args)
            args <- args[unique(names(args))]
            ## Try to fit; grep the error "cross-validation requires a usable common path"
            fit <- tryCatch({
                do.call(picasso::cv.picasso,args)
            }, error = function(e){
                if (grepl("cross-validation requires a usable common path", e$message)){
                    stop("Error in cv.picasso: ", e$message, "\n",
                         "This may be due to the data not having a usable common path for cross-validation. ",
                         "Decrease `nlambda` or increase `lambda.min.ratio`")
                } else {
                    stop("Error in cv.picasso: ", e$message)
                }
            })
            ## lambda <- fit$lambda
            selected.lambda <- fit[[paste0("lambda.",selector)]]
            selected.beta <- coef(fit,s=paste0("lambda.",selector))
            fit_summary <- list(selected_lambda = selected.lambda,selected_beta = selected.beta)
        }
    }else{
        fit <- reuse_fit$fit
        fit_summary = reuse_fit$fit_summary
    }
    # Preserve prediction row order, including NA predictions for incomplete
    # rows, so predictions remain aligned with the intervention data.
    prediction_frame <- stats::model.frame(RHS, data = intervened_data,
                                           na.action = stats::na.pass)
    iX <- stats::model.matrix(RHS,data = prediction_frame)
    predicted_values <- as.numeric(stats::predict(fit,newdata=iX,type = "response",
                                                  s = if (length(lambda) == 1 || selector == "undersmooth") fit_summary$selected_lambda else paste0("lambda.",selector)))
    #parse_learner_output
    output <- list(predicted_values = predicted_values,
                   fit_summary = fit_summary)
    if (isTRUE(save_fitted_objects)){
        output$fit <- fit
    }
    output
}


######################################################################
### learn_picasso.R ends here
