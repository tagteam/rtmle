### learn_picasso.R --- 
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Sep 23 2024 (16:42) 
## Version: 
## Last-Updated: Dec 10 2026 (11:38) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 197
#----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
##' Fit a penalized regression with PICASSO
##'
##' Fit a model with a lasso, MCP, or SCAD penalty using
##' \code{\link[picasso]{picasso}}. Supply this learner to
##' \code{\link{run_rtmle}} or call it directly to predict from a data set.
##'
##' @param character_formula The model formula as a character string.
##' @param data Data used to fit the model. Rows with missing model variables
##'   are omitted.
##' @param intervened_data Data for prediction, with the predictors set to
##'   the desired values.
##' @param selector Use \code{"undersmooth"} for the smallest penalty on the
##'   fitted path. Use \code{"min"} for the minimally attained cross-validation loss or
##'   \code{"1se"} for the largest penalty within one standard error of the
##'   minimum. A single supplied \code{lambda} takes precedence.
##' @param lambda One or more penalty values. Use \code{NULL} to let PICASSO
##'   generate the path.
##' @param gamma Concavity parameter for MCP and SCAD.
##' @param family Model family passed to PICASSO. If omitted, the learner
##'   uses \code{"binomial"} for responses with at most two observed values
##'   and \code{"gaussian"} otherwise. Use a numeric 0/1 response for a
##'   binomial fit.
##' @param nfolds Number of folds when selecting the penalty by cross-validation.
##' @param type.measure Cross-validation loss passed to
##'   \code{\link[picasso]{cv.picasso}}.
##' @param method Penalty. Use \code{"l1"} for the lasso, \code{"mcp"} for
##'   MCP, or \code{"scad"} for SCAD.
##' @param save_fitted_objects If \code{TRUE}, return the fitted model in
##'   \code{fit}.
##' @param reuse_fit A result from a previous call with
##'   \code{save_fitted_objects = TRUE}. Use the same penalty selection
##'   settings to predict without refitting.
##' @param ... Additional arguments passed to \code{\link[picasso]{picasso}}
##'   or \code{\link[picasso]{cv.picasso}}.
##' @return A list with \code{predicted_values} in the row order of
##'   \code{intervened_data}, and \code{fit_summary} with the selected
##'   penalty (\code{selected_lambda}) and coefficients (\code{selected_beta}).
##'   Binomial predictions are probabilities and Gaussian predictions are
##'   conditional means.
##' @seealso \code{\link{learn_glmnet}}, \code{\link{run_rtmle}},
##'   \code{\link{superlearn}}
##' @examples
##' if (requireNamespace("picasso", quietly = TRUE)) {
##'     d <- data.frame(Y = rep(c(0, 1), 10),
##'                     A = rep(c(0, 1, 1, 0), 5),
##'                     L = seq(-1, 1, length.out = 20))
##'     under_treatment <- transform(d, A = 1)
##'     fit <- learn_picasso("Y ~ A + L", data = d,
##'                          intervened_data = under_treatment,
##'                          family = "binomial", lambda = 0.01)
##'     head(fit$predicted_values)
##'     fit$fit_summary$selected_lambda
##' }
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
    if (!requireNamespace("picasso", quietly = TRUE)) {
        stop("Package 'picasso' is required for learn_picasso().", call. = FALSE)
    }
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
