### model_formula.R --- 
#----------------------------------------------------------------------
## Author: Thomas Alexander Gerds
## Created: Jun 16 2025 (08:58) 
## Version: 
## Last-Updated: Dec 14 2026 (19:49) 
##           By: Johan Sebastian Ohlendorff
##     Update #: 180
#----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
#----------------------------------------------------------------------
## 
### Code:
##' Specify formulas for nuisance-parameter models
##' 
##'
##' After preparing the data and defining the regimes, use this function to
##' build the formulas for the treatment, censoring, and sequential outcome
##' models. The formulas are stored in \code{x$models} by intervention node.
##' At node \code{k}, the treatment formulas are specific to each regime and
##' are created for the treatments it assigns at that node. The outcome and,
##' if specified, censoring formulas belong to the following interval. For
##' example, \code{x$models$time_0$outcome} contains the outcome formula for
##' the first interval. \code{\link{run_rtmle}} uses the stored formulas to
##' fit the models.
##'
##' By default, the formulas use baseline covariates and the available
##' history of time-dependent variables, omitting constant covariates.
##' At node \code{k > 0}, treatment models use time-dependent predictors
##' through \code{k - 1}, since a measurement recorded at node \code{k}
##' may have been taken after treatment. At node 0, they can use values
##' recorded at baseline. The outcome and censoring models for the interval
##' following node \code{k} can use predictors through node \code{k},
##' including treatment at that node.
##'
##' Use \code{Markov} to keep only the most recent eligible value of selected
##' time-dependent predictors, and \code{exclude_variables} to omit variables
##' from the default predictor set for all formulas. Use
##' \code{exclusion_rules} and \code{inclusion_rules} to change the predictors
##' for selected model responses. Inclusion rules are applied after exclusions,
##' so they can add a variable back to a particular formula.
##'
##' See \code{\link{regime}} for how simultaneous treatment assignments and
##' dynamic interventions are represented in the treatment models.
##'
##' In continuous time, formula rules refer to event indices rather than
##' time indeces. For example, \code{A_0} is baseline treatment,
##' \code{A_1} treatment at the first follow-up event when it is a treatment
##' event. At a
##' treatment event, the current covariate measurement is included as a
##' pre-decision predictor when available.
##' \code{Y_1} denotes the pseudo-outcome for the first event used
##' in the sequential regressions. \code{C_1} is used only to exclude variables
##' in the censoring model for the first event.
##'
##' @title Model formulas for nuisance parameters
##' @param x An object of class \code{"rtmle"} with prepared data and at least
##'   one regime defined by \code{\link{regime}}.
##' @param Markov Names of time-dependent variables that should appear only with
##'   their most recent values on the right-hand side of formulas.
##' @param exclude_variables Variables to exclude from all formulas of the nuisance parameter models.
##' @param exclusion_rules Additional exclusion rules given as a
##'   named list. Names are variables occurring on the left-hand side of a
##'   formula, and elements are variables to exclude from the right-hand side.
##'   E.g., \code{list("^A_4$" = "^age$")} removes variable \code{"age"} from the propensity
##'   score model for treatment variable \code{"A_4"}.
##'   Regular expressions are interpreted by \code{grep} so that
##'   \code{list("*"="age")} removes variable \code{"age"} from all formulas and
##'   \code{list("dropout_*"="age")} removes variable \code{"age"} from all formulas
##'   where the outcome is a censoring node (assuming \code{x$name$censoring="dropout"}).
##' @param lag For continuous-time analyses, maximum number of previous event
##'   indices in each model. Baseline covariates remain available. By default,
##'   use the full history.
##' @param time_varying_cox_censoring Logical. In continuous time, use one
##'   censoring model across follow-up with covariate values updated at recorded
##'   events. The default learner is Cox regression. The default is \code{FALSE}.
##' @param marginal_censoring In continuous time, \code{TRUE} fits one
##'   censoring model across follow-up using baseline covariates. \code{FALSE}
##'   fits separate models by event index unless \code{time_varying_cox_censoring}
##'   is enabled. The default, \code{NULL}, uses a marginal model unless
##'   time-varying censoring is enabled. Both options cannot be \code{TRUE}.
##' @param censoring_formula Optional one-sided formula for a shared
##'   continuous-time censoring model. The complete formula is stored in
##'   \code{x$models$censoring$time_varying$formula} or
##'   \code{x$models$censoring$marginal$formula}, depending on the model.
##' @param inclusion_rules Additional inclusion rules given as a
##'   named list. Names are regular expressions matching variables on the
##'   left-hand side of a formula, and elements are column names in the prepared data
##'   to include on the right-hand side of a formula. Inclusion rules are applied after exclusions.
##'   For example, a rule for \code{"^Y_1$"} applies to the first outcome
##'   regression. Its response is the observed outcome for horizon 1 and
##'   a pseudo-outcome for later horizons.
##' @param verbose Logical. If \code{FALSE} suppress all messages. \code{TRUE} is the default.
##' @return The modified \code{rtmle} object.
##' @seealso \code{\link{prepare_rtmle_data}}, \code{\link{regime}},
##'   \code{\link{target}}, \code{\link{make_exclusion_rule}},
##'   \code{\link{run_rtmle}}
##' @examples
##' data(simulated_cohort)
##' ld <- register_format(simulated_cohort)
##' x <- rtmle_init(time_grid = seq(0,20,4),name_id = "id",name_outcome = "stroke",
##'                 name_competing = "death",
##'                 name_censoring = "dropout",censored_label = "censored")
##' x <- add_long_data(x,
##'                    outcome_data=ld$timevar_data$stroke[!duplicated(id)],
##'                    censored_data=ld$timevar_data$dropout,
##'                    competing_data=ld$timevar_data$death,
##'                    timevar_data=ld$timevar_data[c("bleeding","changeSBP","A","B")])
##' x <- add_baseline_data(x,data=ld$baseline_data)
##' x <- discretize_data(x,start_followup_date=0)
##' x <- prepare_rtmle_data(x)
##' x <- regime(x,name = "Always_A",
##'               intervention = data.frame(time=x$intervention_nodes,
##'                                         "A" = factor("1",levels = c("0","1"))))
##' x <- regime(x,name = "Never_A",
##'               intervention = data.frame(time=x$intervention_nodes,
##'                                         "A" = factor("0",levels = c("0","1"))))
##' x <- regime(x,name = "Use_A_not_B",
##'               intervention = data.frame(time=x$intervention_nodes,
##'                                         "A" = factor("1",levels = c("0","1")),
##'                                         "B" = factor("0",levels = c("0","1"))),
##'               multiple_treatment_factorization = "sequential")
##' x <- model_formula(x)
##' x$models
##' # remove age from all formulas
##' x <- model_formula(x,exclusion_rules=list(".*" = "^age$"))
##' # remove age from the stroke_1 formula
##' x <- model_formula(x,exclusion_rules=list("^stroke_1$" = "^age$"))
##' x$models
##' # remove age from all stroke formulas
##' x <- model_formula(x,exclusion_rules=list("^stroke_" = "^age$"))
##' # remove age and changeSBP_0 from dropout_1 and dropout_2 formulas
##' x <- model_formula(x,exclusion_rules=list("^dropout_[12]$" = c("^age$", "^changeSBP_0$")))
##' x$models
##' # remove all changeSBP_t variables from dropout_1 and dropout_2 formulas
##' x <- model_formula(x,exclusion_rules=list("^dropout_[12]$" = "^changeSBP_"))
##' x$models
##' # Keep age in the first stroke model and omit it from the other models.
##' x <- model_formula(x, exclude_variables = "age",
##'                    inclusion_rules = list(stroke_1 = "age"))
##' x$models$time_0$outcome$stroke_1$formula
##' x$models$time_1$outcome$stroke_2$formula
##' x$models$time_0$Always_A$A_0$formula
##' @export 
##' @author Thomas A. Gerds <tag@@biostat.ku.dk>
model_formula <- function(x,
                          Markov = NULL,
                          verbose = TRUE,
                          exclude_variables = NULL,
                          exclusion_rules = NULL,
                          inclusion_rules = NULL,
                          lag = NULL,
                          time_varying_cox_censoring = FALSE,
                          marginal_censoring = NULL,
                          censoring_formula = NULL){
    if (!is.logical(time_varying_cox_censoring) || length(time_varying_cox_censoring) != 1L ||
        is.na(time_varying_cox_censoring)) stop("time_varying_cox_censoring must be TRUE or FALSE.")
    if (!is.null(marginal_censoring) && (!is.logical(marginal_censoring) ||
        length(marginal_censoring) != 1L || is.na(marginal_censoring)))
        stop("marginal_censoring must be TRUE, FALSE, or NULL.")
    if (time_varying_cox_censoring && isTRUE(marginal_censoring))
        stop("time_varying_cox_censoring and marginal_censoring cannot both be TRUE.")
    if (isTRUE(x$continuous_time)) {
        censoring_formula <- continuous_censoring_rhs(censoring_formula, "censoring_formula")
        if (!is.null(censoring_formula) && !time_varying_cox_censoring) {
            if (identical(marginal_censoring, FALSE))
                stop("censoring_formula requires a shared censoring model.")
            marginal_censoring <- TRUE
        }
        prepared <- continuous_prepared_data(x)
        if (is.null(prepared)) stop("Run prepare_rtmle_data first.")
        if (!is.null(lag) && (!is.numeric(lag) || length(lag) != 1L ||
            !is.finite(lag) || lag < 1 || lag != floor(lag))) stop("lag must be a positive integer.")
        if (!length(x$regimes)) stop("Define a regime first.")
        valid_names <- function(value, name) {
            if (!is.null(value) && (!is.character(value) || anyNA(value) || any(!nzchar(value))))
                stop(name, " must be a character vector of non-empty names.")
        }
        valid_rules <- function(rules, name) {
            if (is.null(rules)) return(invisible(NULL))
            if (!is.list(rules) || (length(rules) &&
                (is.null(names(rules)) || anyNA(names(rules)) || any(!nzchar(names(rules))))))
                stop(name, " must be a named list of character vectors.")
            for (rule in rules) {
                if (!is.character(rule) || !length(rule) || anyNA(rule) || any(!nzchar(rule)))
                    stop(name, " must contain non-empty character vectors.")
            }
            for (pattern in c(names(rules), unlist(rules, use.names = FALSE))) {
                valid <- tryCatch({
                    suppressWarnings(grepl(pattern, ""))
                    TRUE
                }, error = function(e) FALSE)
                if (!valid) stop("Invalid regular expression in ", name, ": ", pattern)
            }
            invisible(NULL)
        }
        valid_names(Markov, "Markov")
        valid_names(exclude_variables, "exclude_variables")
        valid_rules(exclusion_rules, "exclusion_rules")
        valid_rules(inclusion_rules, "inclusion_rules")
        unknown_markov <- setdiff(Markov, prepared$time_covariates)
        if (length(unknown_markov))
            stop("Markov variables must be time-varying covariates: ", paste(unknown_markov, collapse = ", "))
        unknown <- setdiff(exclude_variables, c(prepared$baseline_covariates,
                                               prepared$time_covariates,
                                               names(prepared$wide_data)))
        if (length(unknown)) stop("Unknown excluded variables: ", paste(unknown, collapse = ", "))
        x <- clear_rtmle_fit(x)
        x$model_formula_options <- list(
            lag = lag,
            time_varying_cox_censoring = time_varying_cox_censoring,
            marginal_censoring = marginal_censoring,
            censoring_formula = censoring_formula,
            exclude_variables = exclude_variables,
            Markov = Markov,
            exclusion_rules = exclusion_rules,
            inclusion_rules = inclusion_rules,
            node_names = list(outcome = x$names$outcome, censoring = x$names$censoring))
        x$models <- continuous_model_formulas(x, prepared)
        return(x)
    }
    if (!is.null(lag)) stop("lag is available for continuous-time analyses.")
    if (time_varying_cox_censoring)
        stop("time_varying_cox_censoring is available for continuous-time analyses.")
    if (!is.null(marginal_censoring))
        stop("marginal_censoring is available for continuous-time analyses.")
    if (!is.null(censoring_formula))
        stop("censoring_formula is available for continuous-time analyses.")
    time_node <- NULL
    default_propensity_factorization <- "joint"
    exclude_variables = c("start_followup_date",exclude_variables)
    if (length(x$regimes) == 0) {stop("No regimes registered in object, hence it is unclear which variables are intervened upon.")}
    name_time_covariates <- setdiff(x$names$name_time_covariates,exclude_variables)
    name_baseline_covariates <- setdiff(x$names$name_baseline_covariates,exclude_variables)
    if (length(name_time_covariates)>0){
        if (length(Markov)>0 && Markov[[1]]!="")
            if (any(not_found <- !(Markov%in%name_time_covariates)))
                stop(paste0("The following variables in argument Markov do not match time_covariates:\n",
                            paste(Markov[not_found],collapse=", ")))
    }
    #
    # loop across time points looking at treatments, censoring, outcomes from the beginning of the interval
    #
    model_formulas <- lapply(x$intervention_nodes,function(tk){
        # Evaluate the rule on the full prepared history so that the
        # intervention-updated treatment values are resolved consistently
        # while formulas are built.
        metadata_data <- data.table::as.data.table(x$prepared_data)
        regime_specs <- lapply(names(x$regimes),function(regime_name){
            pro <- x$regimes[[regime_name]]
            # no intervention corresponds to setting NA or to not
            # have a line for the variable(s) in the intervention_table
            vals <- pro$intervention_table[time_node == tk][["value"]]
            if (length(vals) == 0 || all(is.na(vals))){
                NULL
            }else{
                names_vals <- pro$intervention_table[time_node == tk][["variable"]][!is.na(vals)]
                vals <- vals[!is.na(vals)]
                names(vals) <- names_vals
                intervention <- evaluate_intervention(
                    regime = pro,
                    data = metadata_data,
                    intervention_table = pro$intervention_table,
                    time_node = tk
                )
                treatment_variables <- names(vals)

                adherence_model_strata <-
                    intervention$adherence_model_strata
                dynamic_adherence <- intervention$dynamic_adherence
                regime_factorization <- intervention$multiple_treatment_factorization
                list(values = vals,
                     adherence_model_strata = adherence_model_strata,
                     dynamic_adherence = dynamic_adherence,
                     propensity_factorization = regime_factorization)
            }
        })
        names(regime_specs) <- names(x$regimes)
        regime_specs <- Filter(Negate(is.null),regime_specs)
        all_vars <- lapply(regime_specs,function(spec) spec$values)
        # censoring variables before outcome (no model for censoring at time zero)
        if(length(x$names$censoring)>0){
            censvalue <- paste0("'",x$names$uncensored_label,"'")
            names(censvalue) = paste0(x$names$censoring,"_",(tk+1))
            all_vars <- c(all_vars,list("censoring" = censvalue))
        }
        # outcome variables (no model for outcome at time zero)
        outvalue <- 1
        names(outvalue) <- paste0(x$names$outcome,"_",(tk+1))
        all_vars <- c(all_vars,list("outcome" = outvalue))
        # return vector of character formulas
        tk_forms <- lapply(names(all_vars), function(nav){
            vv <- all_vars[[nav]]
            ## this may be confusing but at intervention node k
            ## we evaluate treatment in the previous interval [t_{k-1},t_k] but
            ## censoring and outcome in the next interval [t_{k},t_{k+1}]
            if (nav%in% c("censoring","outcome")){
                eval_time <- tk+1
                additional_variables <- NULL
                adherence_model_strata <- NULL
                dynamic_adherence <- FALSE
                task_propensity_factorization <-
                    default_propensity_factorization
            } else{
                eval_time <- tk
                task_propensity_factorization <-
                    regime_specs[[nav]]$propensity_factorization
                adherence_model_strata <-
                    regime_specs[[nav]]$adherence_model_strata
                dynamic_adherence <- regime_specs[[nav]]$dynamic_adherence
                additional_variables <- NULL
            }
            ff <- formalize(timepoint = eval_time,
                            available_names = names(x$prepared_data),
                            name_outcome_variable = names(vv),
                            outcome_value = as.character(vv),
                            name_baseline_covariates = name_baseline_covariates,
                            name_time_covariates  = name_time_covariates,
                            Markov = Markov,
                            constant_variables = x$names$name_constant_variables,
                            exclusion_rules = exclusion_rules,
                            inclusion_rules = inclusion_rules,
                            handle_concomitant_variables =
                                task_propensity_factorization,
                            unwanted_variables = exclude_variables,
                            additional_variables = additional_variables)
            # Keep treatment task names as the model keys, while changing the
            # response for a dynamic intervention to an internal adherence
            # column populated by intervention_probabilities().
            if (nav != "censoring" && nav != "outcome" &&
                isTRUE(dynamic_adherence)) {
                model_is_flat <- length(ff) == 0L ||
                    all(vapply(
                        ff,
                        function(model) !is.null(model$formula),
                        logical(1)
                    ))
                if (model_is_flat) {
                    model_names <- names(ff)
                    for (j in seq_along(ff)) {
                        ff[[j]]$dynamic_adherence <- TRUE
                        ff[[j]]$adherence_model_strata <-
                            adherence_model_strata
                        {
                            adherence_name <- paste0(
                                "rtmle_adherence_",
                                gsub(
                                    "[^A-Za-z0-9_]",
                                    "_",
                                    model_names[[j]]
                                )
                            )
                            formula_parts <- strsplit(
                                ff[[j]]$formula,
                                " ~ ",
                                fixed = TRUE
                            )[[1L]]
                            if (length(formula_parts) != 2L) {
                                stop(
                                    "Could not identify the response in propensity formula: ",
                                    ff[[j]]$formula
                                )
                            }
                            ff[[j]]$formula <- paste0(
                                adherence_name,
                                " ~ ",
                                formula_parts[[2L]]
                            )
                        }
                    }
                } else {
                    # Sequential propensity models are nested by ordered
                    # treatment step, so the task name is held by each inner
                    # list rather than by ff itself.
                    for (j in seq_along(ff)) {
                        model_names <- names(ff[[j]])
                        for (h in seq_along(ff[[j]])) {
                            ff[[j]][[h]]$dynamic_adherence <- TRUE
                            ff[[j]][[h]]$adherence_model_strata <-
                                adherence_model_strata
                            {
                                adherence_name <- paste0(
                                    "rtmle_adherence_",
                                    gsub(
                                        "[^A-Za-z0-9_]",
                                        "_",
                                        model_names[[h]]
                                    )
                                )
                                formula_parts <- strsplit(
                                    ff[[j]][[h]]$formula,
                                    " ~ ",
                                    fixed = TRUE
                                )[[1L]]
                                if (length(formula_parts) != 2L) {
                                    stop(
                                        "Could not identify the response in propensity formula: ",
                                        ff[[j]][[h]]$formula
                                    )
                                }
                                ff[[j]][[h]]$formula <- paste0(
                                    adherence_name,
                                    " ~ ",
                                    formula_parts[[2L]]
                                )
                            }
                        }
                    }
                }
            }
            ff
        })
        names(tk_forms) <- names(all_vars)
        tk_forms
    })
    names(model_formulas) <- paste0("time_",x$intervention_nodes)
    x$models <- model_formulas
    x
}


######################################################################
### model_formula.R ends here
