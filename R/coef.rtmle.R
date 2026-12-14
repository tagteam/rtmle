### coef.rtmle.R --- 
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Jul  3 2024 (13:48) 
## Version: 
## Last-Updated: Dec 11 2026 (13:58) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 86
#----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
#' Extract fitted nuisance-model coefficients
#'
#' Extracts regression coefficients from fitted nuisance-parameter models in an
#' \code{rtmle} object. This method is used by
#' \code{\link{plot_model_coefficients}}. Usable only
#' for \code{rtmle} objects fitted with \code{learn_glm} or \code{learn_glmnet}.
#'
#' @param object A fitted \code{rtmle} object.
#' @param time_horizon Optional time horizon used when extracting outcome-model
#'   coefficients. Defaults to the largest fitted time horizon.
#' @param ... Not used.
#' @return A \code{\link[data.table]{data.table}} with columns identifying the
#'   time point, regime, node, outcome, coefficient term, and coefficient
#'   value. In continuous time, \code{time_0} is baseline, subsequent
#'   \code{time_*} values index events, and \code{shared} identifies a
#'   censoring model pooled across event intervals. The \code{stratum} column
#'   identifies separate propensity fits when adherence strata are used.
#' @examples
#' data(rtmle_object)
#' head(stats::coef(rtmle_object))
#' @seealso \code{\link{run_rtmle}}, \code{\link{plot_model_coefficients}}
#' @export
#' @method coef rtmle
coef.rtmle <- function(object,time_horizon,...){
    if (isTRUE(object$continuous_time)) {
        if (missing(time_horizon) && length(object$run_time_horizons))
            time_horizon <- max(object$run_time_horizons)
        if (missing(time_horizon) || length(time_horizon) != 1L ||
            !time_horizon %in% object$run_time_horizons)
            stop("Select a fitted time_horizon to extract coefficients.")
        return(continuous_coef(object, time_horizon))
    }
    if (object$learner$name[[1]] == "superlearn" || !(object$learner$fun[[1]] %chin% c("learn_glmnet","learn_glm"))){
        stop("Can only assess regression coefficients when fitter is either learn_glm or learn_glmnet")
    }
    if (missing(time_horizon)) {
        time_horizon <- min(max(object$time_grid),max(object$run_time_horizons))
    }
    df <- do.call(rbind,lapply(object$intervention_nodes,function(k){
        current_outcome <- paste0(object$names$outcome,"_",k+1)
        time_name <- paste0("time_",k)
        time_block <- object$models[[time_name]]
        do.call(rbind,lapply(names(time_block),function(node_name){
            if (node_name == "outcome") {
                model_names <- paste0("sequence_time_",time_horizon)
            }else{
                model_names <- names(time_block[[node_name]])
            }
            df <- do.call(rbind,lapply(model_names,function(this_outcome){
                if (node_name == "outcome"){
                    do.call(rbind,lapply(names(time_block[[node_name]][[current_outcome]]$fit),function(regime){
                        fit_summary <- time_block[[node_name]][[current_outcome]]$fit[[regime]][[this_outcome]]$fit_summary
                        if (inherits(fit_summary,"constant_probability")){
                            data.table(time = time_name,regime = node_name,node = node_name,outcome = this_outcome,terms = "",beta = 0,stringsAsFactors = FALSE)
                        }else{
                            if ("selected_beta" %chin% names(fit_summary)){
                                fit_summary = fit_summary[["selected_beta"]]
                            }
                            if (length(dim(fit_summary))>1 && (is.numeric(coefs <- fit_summary[,1]))){
                                names(coefs) <- rownames(fit_summary)
                                data.table(time = time_name,regime = regime,node = node_name,outcome = current_outcome,terms = names(coefs),beta = as.numeric(coefs),stringsAsFactors = FALSE)
                            }else{
                                NULL
                            }
                        }
                    }))
                }else{
                    fit_summary <- time_block[[node_name]][[this_outcome]]$fit_summary
                    if (inherits(fit_summary,"constant_probability")){
                        data.table(time = time_name,regime = node_name,node = node_name,outcome = this_outcome,terms = "",beta = 0,stringsAsFactors = FALSE)
                    }else{
                        if ("selected_beta" %chin% names(fit_summary)){
                            fit_summary = fit_summary[["selected_beta"]]
                        }
                        if (length(dim(fit_summary))>1
                            && (is.numeric(coefs <- fit_summary[,1]))){
                            names(coefs) <- rownames(fit_summary)
                            data.table(time = time_name,
                                       regime = node_name,
                                       node = node_name,
                                       outcome = this_outcome,
                                       terms = names(coefs),
                                       beta = as.numeric(coefs),
                                       stringsAsFactors = FALSE)
                        } else{
                            NULL
                        }
                    }
                }
            }))
        }))
    }))
    df[]
}
######################################################################
### coef.rtmle.R ends here
