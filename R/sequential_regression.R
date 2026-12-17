### sequential_regression.R ---
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Sep 30 2024 (14:30)
## Version:
## Last-Updated: Dec 16 2026 (09:51) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 652
#----------------------------------------------------------------------
##
### Commentary:
##
### Change Log:
#----------------------------------------------------------------------
##
### Code:
sequential_regression <- function(x,
                                  target_name,
                                  regime_name,
                                  time_horizon,
                                  learner,
                                  estimator,
                                  seed = seed,
                                  progressbar,
                                  save_fitted_objects = FALSE){
    rtmle_predicted_outcome <- NULL
    N <- NROW(x$prepared_data)
    population <- target_population(x, target_name, regime_name, estimator)
    if (!is.null(x$regimes[[regime_name]]$incremental)) {
        return(incremental_tmle(x, target_name, regime_name, time_horizon,
                                population, learner, seed, save_fitted_objects))
    }
    # for multi-factor interventions, the intervention_table is in long format 
    # hence removing NA values for those variables that
    # are not intervened on at time note k does not remove other variables
    # which are intervened on. hence, the next line is okay.
    intervention_table <- na.omit(x$regimes[[regime_name]]$intervention_table)
    intervention_match <- x$regimes[[regime_name]]$intervention_match
    if (length(x$names$censoring)>0){
        censoring_variables <- paste0(x$names$censoring,"_",1:time_horizon)
    }else{
        censoring_variables <- NULL
    }
    competing_variables <- paste0(x$names$competing,"_",1:(time_horizon-1))
    outcome_variables <- paste0(x$names$outcome,"_",1:time_horizon)
    # the first step is the outcome regression of the last time interval
    x$sequential_outcome_regression[[target_name]] = vector(3,mode = "list")
    stopifnot(time_horizon>0)
    label_time_horizon <- paste0("time_horizon_",time_horizon)
    reverse_time_scale <- rev(seq(1,time_horizon,1))
    if (progressbar){
        message("Fitting sequential regression: ",regime_name, " for time horizon ", time_horizon)
        progress <- txtProgressBar(max = length(reverse_time_scale), style = progressbar,width=20)
        action <- 0
    }
    for (k in reverse_time_scale){
        if (progressbar){
            action <- action+1
            setTxtProgressBar(progress,action)
        }
        # subjects that are outcome-free and uncensored at the BEGINNING of the interval are 'atrisk'
        if (length(x$followup) == 0){
            outcome_free_and_uncensored <- rep(TRUE,N)
        }else{
            outcome_free_and_uncensored <- (x$followup$last_interval >= (k-1))
        }
        # we always have the censoring variable in time interval _k *before* the outcome variable in same interval
        # hence to analyse Y_k we need C_k = "uncensored" for the modeling of Y_k
        # we thus remove subjects who are at risk at the beginning of the interval
        # but get censored during the interval (in fact, their outcome is NA)
        # without covariates what happens is that the mean outcome probability is imputed
        # for those who are censored during this interval.
        if (length(x$names$censoring)>0){
            current_cnode <- as.character(x$prepared_data[[paste0(x$names$censoring,"_",k)]])
            outcome_free_and_uncensored_outcome <- outcome_free_and_uncensored & (current_cnode %in% x$names$uncensored_label)
        }else{
            outcome_free_and_uncensored_outcome <- outcome_free_and_uncensored
        }
        # Note that at the time_horizon subjects who are censored in last interval have an NA outcome
        # but at any subsequent step of the algorithm, that is in an earlier time interval,
        # the predicted outcome is available also for subjects who are censored
        # during the current interval. So, while their observed outcome is NA
        # their predicted_outcome is available.
        interval_outcome_formula <- x$models[[paste0("time_",(k-1))]][["outcome"]][[paste0(x$names$outcome,"_",k)]]$formula
        if (k == time_horizon) {        
            outcome_name <- outcome_variables[[time_horizon]]
        }else{
            outcome_name <- "rtmle_predicted_outcome"
            interval_outcome_formula <- stats::update(stats::formula(interval_outcome_formula),"rtmle_predicted_outcome~.")
        }
        Y <- x$prepared_data[[outcome_name]]
        # intervene according to regime for targets
        # Outcome in interval k is evaluated under treatment history through
        # intervention node k - 1.
        intervention <- evaluate_intervention(
            regime = x$regimes[[regime_name]],
            data = x$prepared_data[outcome_free_and_uncensored],
            intervention_table = intervention_table,
            time_node = k-1,
            full_n = N,
            row_indices = which(outcome_free_and_uncensored)
        )
        intervened_data <- intervention$data
        # fit outcome regression
        fit_last_interval <- fitter(intervention_node = k,
                                    learner = learner,
                                    formula = interval_outcome_formula,
                                    data = x$prepared_data[outcome_free_and_uncensored_outcome],
                                    intervened_data = intervened_data,
                                    id_variable = x$names$id,
                                    minority_threshold = x$tuning_parameters$minority_threshold,
                                    seed = seed,
                                    diagnostics = x$diagnostics,
                                    save_fitted_objects = save_fitted_objects)
        # save fitted object, respect regime and time_horizon sequence
        if (save_fitted_objects){
            x$models[[paste0("time_",(k-1))]][["outcome"]][[paste0(x$names$outcome,"_",k)]]$fit[[regime_name]][[paste0("sequence_time_",time_horizon)]]$fit <- fit_last_interval$fit
        }
        x$models[[paste0("time_",(k-1))]][["outcome"]][[paste0(x$names$outcome,"_",k)]]$fit[[regime_name]][[paste0("sequence_time_",time_horizon)]]$fit_summary <- fit_last_interval$fit_summary
        if (length(dia <- fit_last_interval$diagnostics)>0){
            if (is.null(x$diagnostics)){
                x$diagnostics <- dia
            }else{
                for (dd in names(dia)){
                    x$diagnostics[[dd]] <- dia[[dd]]
                }
            }
        }
        fit_last_interval <- fit_last_interval$predicted_values
        # set predicted value as outcome for next regression
        if (estimator == "tmle"){
            # note that we can still predict those who are censored at C_j but uncensored at C_{j-1}
            ## y <- riskRegression::predictRisk(fit_last_interval,newdata = intervened_data)
            # avoid missing values due to logit
            if (any(fit_last_interval[!is.na(fit_last_interval)] <= 0)) fit_last_interval <- pmax(fit_last_interval,x$tuning_parameters$prediction_range[1])
            if (any(fit_last_interval[!is.na(fit_last_interval)] >= 1)) fit_last_interval <- pmin(fit_last_interval,x$tuning_parameters$prediction_range[2])
            # TMLE update step
            ipos <- x$regimes[[regime_name]]$ipw_last_nodes[k]
            if (is.na(ipos)) {
                # With baseline assignment only and no censoring, the
                # baseline probability still applies at subsequent nodes.
                previous <- na.omit(x$regimes[[regime_name]]$ipw_last_nodes[seq_len(k)])
                if (length(previous)) ipos <- previous[[length(previous)]]
            }
            inverse_probability_weights <- x$regimes[[regime_name]]$cumulative_intervention_probs[,ipos]
            # weight truncation
            if (is.numeric(x$tuning_parameters$weight_truncation)){
                inverse_probability_weights <- pmax(pmin(inverse_probability_weights,
                                                         x$tuning_parameters$weight_truncation[2]),
                                                    x$tuning_parameters$weight_truncation[1])
            }
            # Scale the weights if ATT analysis
            if (!is.null(population$ratio))
                inverse_probability_weights <- inverse_probability_weights / population$ratio
            # the column names A_1,B_1,E_1 of the intervention_match table are made with paste
            # in function intervention_probabilities
            ## intervention_node_name <- paste(intervention_table[time_node == k-1]$variable,collapse = ",")
            intervention_node_name <- x$regimes[[regime_name]]$intervention_last_nodes[[paste0("node_",k-1)]]
            # FIXME: this needs more work and testing also with multi-factor interventions
            if (is.na(intervention_node_name)){
                # no intervention at this node
                # search for earlier nodes with interventions
                inodes <- x$regimes[[regime_name]]$intervention_last_nodes
                inode_names <- names(inodes)
                intervention_node_name <- data.table::last(na.omit(inodes[1:match(paste0("node_",k-1),inode_names,nomatch = NA)]))
                # case where there is no intervention in the beginning
                if (length(intervention_node_name) == 0){
                    intervention_node_name <- NA
                }
            }
            # use only data from subjects who are uncensored in current interval
            # construction of clever covariates
            predicted_outcome_previous <- rep(NA,length(Y))
            predicted_outcome_previous[outcome_free_and_uncensored] <- stats::qlogis(fit_last_interval)
            if (!is.na(intervention_node_name)){
                imatch <- (intervention_match[,intervention_node_name]%in% 1)
            }else{
                imatch <- rep(1,N)
                imatch[!outcome_free_and_uncensored] <- NA
            }
            if (any(inverse_probability_weights[!is.na(Y) & outcome_free_and_uncensored & as.vector(imatch)] == 0)){
                stop("Exactly zero intervention probabilities encountered at the attempt to run the TMLE-update fluctuation model.\nYou may have to consider changing the target parameter or bounding the intervention probabilities somehow.\nGood luck!")
            }
            if (inherits(try(
                predicted_outcome <- tmle_update(Y = Y,
                                                 offset = predicted_outcome_previous,
                                                 intervention_probs = inverse_probability_weights,
                                                 outcome_free_and_uncensored = outcome_free_and_uncensored,
                                                 intervention_match = imatch,
                                                 k = k,regime = regime_name)
            ),"try-error")){
                stop(paste0("Fluctuation model used in the TMLE update step failed",
                            " in the attempt to run function tmle_update at time node: ",k))
            }
            if (length(dia <- attr(predicted_outcome,"diagnostics",exact = TRUE))>0){
                if (is.null(x$diagnostics)){
                    x$diagnostics$no_positive_weights <- dia
                }else{
                    x$diagnostics$no_positive_weights <- rbind(x$diagnostics$no_positive_weights,dia)
                }
            }
            #
            # calculate contribution to influence function
            #
            IPW <- 1/inverse_probability_weights
            if (length(x$names$censoring)>0){
                if (!is.na(intervention_node_name)){
                    index <- (current_cnode%in%x$names$uncensored_label) & (intervention_match[,intervention_node_name] %in% 1)
                }else{
                    index <- (current_cnode%in%x$names$uncensored_label)
                }
            }else{
                if (!is.na(intervention_node_name)){
                    index <- (intervention_match[,intervention_node_name] %in% 1)
                }else{
                    index <- rep(1,N)
                    index[!outcome_free_and_uncensored] <- NA
                }
            }
            if (any(IPW[index] != 0)) {
                x$IC[[target_name]][[regime_name]][[label_time_horizon]][index] <- x$IC[[target_name]][[regime_name]][[label_time_horizon]][index] + (Y[index] - predicted_outcome[index]) * IPW[index]
            }
        } else {
            # g-formula
            predicted_outcome <- x$prepared_data[[paste0(x$names$outcome,"_",k)]]
            predicted_outcome[which(outcome_free_and_uncensored)] <- fit_last_interval
        }
        # prepare next iteration
        set(x = x$prepared_data,
            i = which(outcome_free_and_uncensored), # atrisk: not censored, event-free, no competing risk
            j = "rtmle_predicted_outcome",
            value = predicted_outcome[which(outcome_free_and_uncensored)])
        # for those who have had an event or died or censored earlier
        # the previous value is set
        set(x = x$prepared_data,
            i = which(!(outcome_free_and_uncensored)), # not atrisk
            j = "rtmle_predicted_outcome",
            value = x$prepared_data[[paste0(x$names$outcome,"_",k)]][which(!(outcome_free_and_uncensored))])
    }
    predictions <- x$prepared_data$rtmle_predicted_outcome
    risk <- mean(predictions[population$member])
    # g-formula and tmle estimator
    ic <- if (estimator == "g-formula") {
        rep(NA_real_, N)
    } else {
        x$IC[[target_name]][[regime_name]][[label_time_horizon]] +
            population$member * (predictions - risk) / mean(population$member)
    }
    x$prepared_data[,rtmle_predicted_outcome := NULL]
    if (progressbar){cat("\n")}
    store_risk(x, target_name, regime_name, time_horizon, estimator, risk, ic)
}

## Find ATT population at baseline (iniators)
target_population <- function(x, target_name, regime_name, estimator) {
    group <- x$targets[[target_name]]$treatment_group
    if (is.null(group)) return(list(member = rep(TRUE, nrow(x$prepared_data))))
    regime <- x$regimes[[regime_name]]
    tab <- regime$intervention_table
    baseline <- tab$variable[tab$time_node == 0 & !is.na(tab$value)]
    observed <- x$prepared_data[[baseline]]
    member <- observed %in% group
    if (anyNA(observed) || !any(member))
        stop("Baseline treatment must be observed and treatment_group must be nonempty.")
    if (estimator == "g-formula") return(list(member = member))
    # For binary treatment, the group probability is either the fitted
    # probability of matching the baseline rule or its complement.
    match <- regime$intervention_match[, baseline] == 1
    g <- regime$intervention_probs[, baseline]
    probability <- ifelse(member == match, g, 1 - g)
    list(member = member, ratio = probability / mean(member))
}

store_risk <- function(x, target_name, regime_name, time_horizon, estimator, risk, ic) {
    Target = Regime = Time_horizon = Estimator = Estimate = Target_parameter = Standard_error = Lower = Upper = NULL
    label_time_horizon <- paste0("time_horizon_",time_horizon)
    target_parameter <- "Risk"
    SE = sqrt(stats::var(ic)/length(ic))
    x$estimate[["Main_analysis"]][Target == target_name & Regime ==  regime_name & Time_horizon == time_horizon & Target_parameter == target_parameter & Estimator == estimator,
                                  `:=`(Estimate = risk,
                                       Standard_error = SE)]
    x$estimate[["Main_analysis"]][Target == target_name & Regime ==  regime_name & Time_horizon == time_horizon & Target_parameter == target_parameter & Estimator == estimator,
                                  `:=`(Lower = pmax(0,Estimate-stats::qnorm(.975)*SE),
                                       Upper = pmin(1,Estimate+stats::qnorm(.975)*SE))][]
    x$IC[[target_name]][[regime_name]][[label_time_horizon]] <- ic
    # clean up for the next run
    data.table::setkey(x$estimate$Main_analysis,Target,Regime,Target_parameter,Time_horizon,Estimator)
    return(x)
}


######################################################################
### sequential_regression.R ends here
