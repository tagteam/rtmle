### summary.rtmle.R ---
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Jul 29 2024 (10:44) 
## Version: 
## Last-Updated: Dec 17 2026 (11:15) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 224
#----------------------------------------------------------------------
##
### Commentary:
##
### Change Log:
#----------------------------------------------------------------------
##
### Code:
#' Summarize rtmle estimates
#'
#' For each target in the object, summarizes risk estimates and their 95\%
#' confidence limits. If a target includes multiple regimes, the summary also
#' includes risk differences and risk ratios.
#'
#' @title Summarize an rtmle analysis
#' @param object Object to summarize.
#' @param analysis Name of the analysis to summarize. If omitted, the Main
#'   analysis and all available subset analyses are combined.
#' @param digits Number of decimals for formatted estimates and confidence intervals.
#' @param targets Names of targets to summarize. Defaults to all targets in the
#'   object.
#' @param reference (Optional) Named list of reference regimes, one for each target.
#'   By default, use the first regime listed when the target was defined.
#' @param ... Not used.
#' @details When \code{analysis} is omitted, the Main analysis is row-bound
#'   with all available subset analyses.
#' @return A \code{\link[data.table]{data.table}} with estimates, confidence
#'   limits, and, when relevant, regime contrasts. The column
#'   \code{Estimate (CI_95)} displays risks as percentages and risk
#'   differences in percentage points. For incremental regimes the main
#'   analysis also reports \code{delta}. Calibrated regimes include its
#'   standard error, the calibration target and the fitted cumulative
#'   risk of first departure as proportions. Relative calibration also
#'   reports the reference risk.
#' @seealso \code{\link{run_rtmle}}, \code{\link{target}},
#'   \code{\link{cheap_bootstrap}}, \code{\link{plot.rtmle}}
#' @examples
#'
#' data(simulated_cohort)
#' ld <- register_format(simulated_cohort)
#' x <- rtmle_init(time_grid = seq(0,20,4),name_id = "id",name_outcome = "stroke",
#'                 name_competing = "death",name_censoring = "dropout",
#'                 censored_label = "censored")
#' x <- add_long_data(x,
#'                    outcome_data=ld$timevar_data$stroke[!duplicated(id)],
#'                    censored_data=ld$timevar_data$dropout,
#'                    competing_data=ld$timevar_data$death,
#'                    timevar_data=ld$timevar_data[c("bleeding","changeSBP","A","B")])
#' x <- add_baseline_data(x,data=ld$baseline_data)
#' x <- discretize_data(x,start_followup_date=0)
#' x <- prepare_rtmle_data(x)
#' x <- regime(x,name = "Always_A",
#'               intervention = data.frame(time=x$intervention_nodes,
#'                                         "A" = factor("1",levels = c("0","1"))))
#' x <- regime(x,name = "Never_A",
#'               intervention = data.frame(time=x$intervention_nodes,
#'                                         "A" = factor("0",levels = c("0","1"))))
#' x <- target(x,name = "Outcome_risk",
#'                   estimator = "tmle",regimes = c("Always_A","Never_A"))
#' x <- model_formula(x)
#' x <- run_rtmle(x,time_horizon=1:2)
#' summary(x)
#'
#' @export
#' @method summary rtmle
summary.rtmle <- function(object,analysis = "Main_analysis",targets,reference = NULL,digits = 1,...){
    Reference <- risk_ratio_estimate <- risk_difference_estimate <- Regime <- Target <- Estimate <- Upper <- Lower <- Target_parameter <- Time_horizon <- x <- NULL
    B <- Bootstrap_estimate <- NULL
    Target_parameter_label <- c("Risk_difference", "Risk_ratio")
    if (length(object$estimate) == 0) {
        message("The object contains no estimates. To obtain estimates You have to call run_rtmle first. See examples.")
        return(NULL)
    }
    if (missing(analysis)) {
        subset_analyses <- setdiff(
            names(object$estimate),
            c("Main_analysis", "Cheap_bootstrap")
        )
        if (length(subset_analyses) > 0L) {
            targets_missing <- missing(targets)
            summarize_one <- function(current_analysis) {
                if (targets_missing) {
                    summary.rtmle(
                        object,
                        analysis = current_analysis,
                        reference = reference,
                        digits = digits,
                        ...
                    )
                } else {
                    summary.rtmle(
                        object,
                        analysis = current_analysis,
                        targets = targets,
                        reference = reference,
                        digits = digits,
                        ...
                    )
                }
            }
            analyses <- c("Main_analysis", subset_analyses)
            return(data.table::rbindlist(
                lapply(analyses, summarize_one),
                use.names = TRUE,
                fill = TRUE
            ))
        }
    }
    if (!(analysis %in% names(object$estimate))){
        stop(paste0("The object does not contain an analysis called '",
                    analysis,
                    "'."))
    }else{
        available_targets <- levels(object$estimate[[analysis]]$Target)
    }
    if (missing(targets)) {
        targets <- available_targets
    }
    else {
        stopifnot(all(targets %chin% available_targets))
    }
    outcome_scale <- function(x){pmin(pmax(0,100*x),100)}
    sum <- lapply(targets,function(target_name){
        target <- object$targets[[target_name]]
        regimes <- target$regimes
        risk <- data.table::rbindlist(lapply(regimes,function(regime_name){
            # to avoid the internal selfdetect problem we take a copy
            e <- data.table::copy(object$estimate[[analysis]][Target == target_name & Regime == regime_name])
            ## Handle incremental regimes
            if (analysis == "Main_analysis" && !is.null(object$regimes[[regime_name]]$incremental)) {
                details <- object$incremental[[target_name]][[regime_name]]
                for (field in c("delta", "delta_se", "benchmark", "calibration_target", "departure_risk")) {
                    values <- vapply(paste0("time_horizon_", e$Time_horizon), function(key) {
                        value <- details[[key]][[field]]
                        if (is.null(value)) NA_real_ else value
                    }, numeric(1))
                    if (any(!is.na(values))) data.table::set(e, j = field, value = unname(values))
                }
            }
            e[,"Estimate (CI_95)":= Publish::formatCI(x = outcome_scale(e$Estimate),
                                                      lower = outcome_scale(e$Lower),
                                                      upper = outcome_scale(e$Upper),
                                                      show.x = TRUE,
                                                      digits = digits)]
            e[]
        }), fill = TRUE)
        if (analysis == "Main_analysis"){
            subset_variable <- NULL
        } else{
            subset_variable <- attr(object$estimate[[analysis]],which = "variable",exact = TRUE)
        }
        # contrasting regimes
        if (length(regimes)>1){
            if (length(reference) == 0){
                ref <- regimes[[1]]
            }else{
                stopifnot(reference[[target_name]] %in% regimes)
                ref <- reference[[target_name]]
            }
            contrast <- do.call(rbind,lapply(setdiff(regimes,ref),function(regime_name){
                do.call(rbind,lapply(unique(risk$Time_horizon),function(tp){
                    # the estimate of the reference intervention
                    reference_estimate <- object$estimate[[analysis]][Target == target_name & Regime == ref & Time_horizon == tp]$Estimate
                    if (analysis == "Main_analysis"){
                        analysis_levels <- 1
                        reference_IC <- list(object$IC[[target_name]][[ref]][[paste0("time_horizon_",tp)]])
                    }else{
                        ## subset_levels <- attr(object$estimate[[analysis]],which = "levels",exact = TRUE)
                        subset_IC <- attr(object$estimate[[analysis]],which = "IC",exact = TRUE)
                        analysis_levels <- names(subset_IC)
                        if (all(analysis_levels == "")) analysis_levels <- 1:length(analysis_levels)
                        reference_IC <- lapply(analysis_levels,function(level){
                            subset_IC[[level]][[target_name]][[ref]][[paste0("time_horizon_",tp)]]                        
                        })
                        names(reference_IC) <- names(subset_IC)
                    }
                    bootstrap <- object$estimate$Cheap_bootstrap$Main_analysis
                    if (analysis == "Main_analysis"&& NROW(bootstrap)>0){
                        reference_boot <- object$estimate[["Cheap_bootstrap"]][Target == target_name & Regime == ref & Time_horizon == tp]$Bootstrap_estimate
                    }
                    this_estimate <- object$estimate[[analysis]][Target == target_name & Regime == regime_name & Time_horizon == tp]$Estimate
                    if (analysis == "Main_analysis"){
                        this_IC <- list("Main_analysis" = object$IC[[target_name]][[regime_name]][[paste0("time_horizon_",tp)]])
                    }else{
                        this_IC <- lapply(analysis_levels,function(level){
                            subset_IC[[level]][[target_name]][[regime_name]][[paste0("time_horizon_",tp)]]                        
                        })
                        names(this_IC) <- names(subset_IC)
                    }
                    # risk difference and risk ratio
                    e <- do.call(rbind,lapply(1:length(analysis_levels),function(level){
                        risk_difference_estimate <- this_estimate[[level]] - reference_estimate[[level]]
                        risk_ratio_estimate <- exp(log(this_estimate[[level]]) - log(reference_estimate[[level]]))
                        N <- NROW(reference_IC[[level]])
                        risk_difference_se <- sd(this_IC[[level]] - reference_IC[[level]])/sqrt(N)
                        risk_difference_lower <- risk_difference_estimate - qnorm(.975)*risk_difference_se
                        risk_difference_upper <- risk_difference_estimate + qnorm(.975)*risk_difference_se
                        risk_ratio_log_se <- sd(this_IC[[level]]/this_estimate[[level]] - reference_IC[[level]]/reference_estimate[[level]])/sqrt(N)
                        risk_ratio_lower <- risk_ratio_estimate*exp(-qnorm(.975)*risk_ratio_log_se)
                        risk_ratio_upper <- risk_ratio_estimate*exp(qnorm(.975)*risk_ratio_log_se)
                        e1 <- data.table(Target = rep(target_name,2),
                                         Regime = rep(regime_name, 2),
                                         Reference = rep(ref, 2),
                                         Target_parameter=Target_parameter_label,
                                         Time_horizon = rep(tp,2),
                                         Estimator = rep(object$estimate[[analysis]][Target == target_name & Regime == ref]$Estimator[[1]],2),
                                         Estimate = c(risk_difference_estimate, risk_ratio_estimate),
                                         Standard_error = c(risk_difference_se, risk_ratio_log_se),
                                         Lower = c(risk_difference_lower, risk_ratio_lower),
                                         Upper = c(risk_difference_upper, risk_ratio_upper),
                                         P_value = c(2*pnorm(-abs(risk_difference_estimate/risk_difference_se)), 2*pnorm(-abs(log(risk_ratio_estimate)/risk_ratio_log_se))))

                        if (analysis == "Main_analysis" && NROW(bootstrap)>0){
                            reference_boot <- bootstrap[
                                Target == target_name & Regime == ref & Time_horizon == tp
                            ][order(B), Bootstrap_estimate]
                            this_boot <- bootstrap[
                                Target == target_name & Regime == regime_name & Time_horizon == tp
                            ][order(B), Bootstrap_estimate]
                            boot_difference <- this_boot-reference_boot
                            boot_ratio <- this_boot/reference_boot
                            cheap_scale <- attr(bootstrap,"cheap_scale",exact = TRUE)
                            tq <- attr(bootstrap,"tq",exact = TRUE)
                            cheap_variance <- mean((risk_difference_estimate-boot_difference)^2)
                            risk_difference_boot_lower <- risk_difference_estimate - tq * cheap_scale * sqrt(cheap_variance)
                            risk_difference_boot_upper <- risk_difference_estimate + tq * cheap_scale * sqrt(cheap_variance)
                            cheap_log_variance <- mean((log(risk_ratio_estimate)-log(boot_ratio))^2)
                            risk_ratio_boot_lower <- exp(log(risk_ratio_estimate) - tq * cheap_scale * sqrt(cheap_log_variance))
                            risk_ratio_boot_upper <- exp(log(risk_ratio_estimate) + tq * cheap_scale * sqrt(cheap_log_variance))
                            data.table::set(e1,j = "Bootstrap_lower",value = c(risk_difference_boot_lower,risk_ratio_boot_lower))
                            data.table::set(e1,j = "Bootstrap_upper",value = c(risk_difference_boot_upper,risk_ratio_boot_upper))
                            data.table::set(e1,j = "Bootstrap_standard_error",value = cheap_scale * c(sqrt(cheap_variance),sqrt(cheap_log_variance)))
                        }
                        if (analysis != "Main_analysis"){
                            data.table::set(e1,j = subset_variable,value = analysis_levels[[level]])
                            data.table::setcolorder(e1,subset_variable)
                        }
                        e1
                    }))
                    # risk difference
                    e[Target_parameter == Target_parameter_label[[1]],"Estimate (CI_95)":= Publish::formatCI(x = 100*Estimate,
                                                                                                             lower = 100*Lower,
                                                                                                             upper = 100*Upper,
                                                                                                             show.x = TRUE,
                                                                                                             digits = digits)]
                    # risk ratio
                    e[Target_parameter == Target_parameter_label[[2]],"Estimate (CI_95)":= Publish::formatCI(x = Estimate,
                                                                                                             lower = Lower,
                                                                                                             upper = Upper,
                                                                                                             show.x = TRUE,
                                                                                                             digits = digits)]
                    e[]
                }))}))
            out <- data.table::rbindlist(list(risk,contrast),
                                         use.names = TRUE,
                                         fill = TRUE)
            if ("Reference" %chin% names(out)){
                out[is.na(Reference),Reference := ""][]
                data.table::setcolorder(out, append(setdiff(names(out),"Reference"),
                                                    values = "Reference",
                                        after = match("Regime",setdiff(names(out),"Reference"))))
            }
            
            if (length(subset_variable)>0){
                data.table::setkeyv(out,c(subset_variable,"Target_parameter","Regime"))
            }else{
                data.table::setkeyv(out,cols = c("Target_parameter","Regime"))
            }
            return(out)
        }else{
            ## contrast <- NULL
            return(risk)
        }
    })
    sum <- rbindlist(sum,fill = TRUE)
    sum
}


######################################################################
### summary.rtmle.R ends here
