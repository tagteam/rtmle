#----------------------------------------------------------------------
## Define a treatment regime for an emulated target trial
#----------------------------------------------------------------------

##' Define a treatment regime for an emulated target trial
##'
##' Adds a named regime to an existing \code{rtmle} object. A regime
##' defines treatment values at each time point during follow-up.
##'
##' @param x An \code{rtmle} object as returned by \code{\link{rtmle_init}}.
##' @param name Name of the regime.
##' @param intervention A vector or a data frame (tibble, data table) specifying
##'   factor columns with the treatment values dictated by the regime.
##'   For an incremental intervention, give the name of a
##'   previously registered static or dynamic regime and specify either
##'   \code{delta} or \code{calibrate = TRUE}. The new regime copies the
##'   treatment rule, its arguments, factorization and adherence model strata.
##'
##'   A data frame must contain a time column (for example, \code{time_node})
##'   with indices from \code{x$intervention_nodes} and one factor column per
##'   treatment, named without its time suffix. Each factor must have two levels.
##'   \code{NA} leaves the observed treatment unchanged at that node.
##'   The vector version is a shortcut to create the data.frame for regimes that are dictating
##'   the same value for all time nodes. It has 
##'   a single 0/1 value for each element of argument \code{treatment_variables}.
##' @param treatment_variables Names of the treatment variable(s) when
##'   \code{intervention} is supplied as a 0/1 vector.
##' @param intervene_function A function, or a character string naming one,
##'   with the standard arguments \code{data}, \code{intervention_table}, and
##'   \code{time_node}. Extra arguments are passed by name through
##'   \code{intervene_function_args}. The function must return
##'   the complete intervention-updated data while preserving its rows and
##'   required columns. For a dynamic treatment regime, use it to update
##'   treatment values according to the observed history.
##' @param intervene_function_args Named list of additional arguments passed to
##'   \code{intervene_function} at every intervention node. This is useful for
##'   parameterized functions such as \code{\link{treat_unless}}, for example
##'   \code{list(contra_indication = "bleeding", action = 0)}. The names
##'   \code{data}, \code{intervention_table}, and the time argument are reserved.
##' @param multiple_treatment_factorization How to estimate the probability
##'   of following all assignments at a node. Suppose a regime assigns
##'   \code{A = 1} and \code{B = 0}, with \code{A} listed first.
##'   \itemize{
##'     \item \code{"joint"} (default) fits one binary model for observing
##'       \code{A = 1} and \code{B = 0} together, given the history before treatment.
##'     \item \code{"sequential"} multiplies the probability of \code{A = 1}
##'       given that history by the probability of \code{B = 0} given that
##'       history and \code{A = 1} at the same node. The order comes from the
##'       treatment columns in \code{intervention}, or from
##'       \code{treatment_variables} for a vector intervention.
##'     \item \code{"independent"} multiplies the probabilities of
##'       \code{A = 1} and \code{B = 0}, each given the history before treatment.
##'   }
##' @param adherence_model_strata Optional character vector of prepared-data
##'   variables defining subgroups in which separate adherence propensities are
##'   fitted. This argument is only for dynamic treatment rules. If it is
##'   \code{NULL}, one pooled binary adherence model is fitted. Unsuffixed
##'   time-varying names, such as \code{"bleeding"}, refer to the latest value
##'   known before the decision: \code{bleeding_{k-1}} at node \code{k}; at
##'   node 0, \code{bleeding_0} is treated as pre-first-decision information.
##'   These variables define fitting strata, that is subsets where separate
##'   models are fitted. Use \code{\link{model_formula}}
##'   to change the model predictors. Multiple variables define strata by
##'   their combinations.
##' @param delta Positive multiplier of the conditional odds of departure or adherence.
##'   By default the odds refer to first departure. A value of 0.5 halves those
##'   odds and doubles the odds of remaining on the plan. A value of 1
##'   leaves treatment unchanged at the decisions where it applies.
##'   Omit for a deterministic regime or when calibrating.
##' @param include_baseline If \code{TRUE}, apply the same odds multiplier at
##'   baseline and at later decisions until first departure. Failure to start
##'   the prescribed treatment counts as departure at time zero in both
##'   the calibration target and the reference risk. By default everyone
##'   starts the prescribed treatment and only later decisions are shifted.
##' @param odds Which odds \code{delta} multiplies. The default is
##'   \code{"departure"}. Use \code{"adherence"} to specify or report the
##'   reciprocal multiplier for remaining on the plan. Calibration targets
##'   always refer to the cumulative risk of first departure.
##' @param calibrate Estimate a common multiplier at each requested horizon.
##' @param calibration_target A proportion on the 0 to 1 scale. For
##'   \code{calibration_type = "absolute"}, 0.2 specifies a 20 percent
##'   cumulative risk of departure. For \code{"relative"}, 0.2 specifies
##'   a 20 percent reduction from the reference risk.
##' @param calibration_type Either \code{"absolute"} or \code{"relative"}.
##' @param calibration_reference Reference for a relative reduction.
##'   The benchmark is the cumulative risk of first departure by the
##'   requested horizon in the population specified by \code{\link{target}}.
##'   By default this is the full cohort. With \code{treatment_group = 1},
##'   all three references use participants who initiated treatment 1
##'   as the target population, even for a comparator regime.
##'   \code{"observed"} measures departure from each participant's initial
##'   treatment under observed practice. \code{"common"} compares observed
##'   treatment with the specified post-baseline schedule regardless of
##'   initiation. \code{"initiated"} sets baseline treatment as prescribed
##'   and uses \code{delta = 1} thereafter. With \code{include_baseline = TRUE},
##'   both \code{"observed"} and \code{"common"} measure observed departures
##'   from the specified plan starting at baseline. The \code{"initiated"}
##'   reference then uses \code{delta = 1} from baseline, drawing initial
##'   treatment from its conditional distribution even within a selected
##'   treatment group. All three prevent censoring.
##' @param ... Leave empty. The former
##'   \code{dynamic_propensity_instructions} interface is no longer supported;
##'   use \code{adherence_model_strata} instead.
##' @return The modified object contains the treatment variables and
##'   \code{intervention_table} in \code{x$regimes[[name]]}.
##' @details
##'   A static plan can also be supplied directly.
##'   For a dynamic rule, \code{rtmle} constructs a binary adherence response
##'   indicating whether the observed treatment agrees with the
##'   intervention-updated treatment. \code{adherence_model_strata} controls
##'   whether this response is modelled in one pooled model or in separate
##'   pre-decision subgroups. The intervention function determines the regime
##'   itself, including whether a contraindication pauses treatment for one
##'   interval or stops it permanently. A static regime uses the ordinary
##'   observed-treatment model. Additional intervention-function arguments can
##'   be supplied through \code{intervene_function_args}, avoiding a wrapper
##'   when a dynamic rule such as \code{\link{treat_unless}} has fixed
##'   parameters.
##'
##'   For an incremental and/or calibrated regime, define a treatment plan with \code{regime()}.
##'   Then, use its name as \code{intervention} in a second call to define the incremental regime
##'   based on that regime.
##'   The intervention shifts the odds of first departure from the plan,
##'   with subsequent treatment following its observed conditional distribution.
##' @seealso \code{\link{rtmle_init}}, \code{\link{prepare_rtmle_data}},
##'   \code{\link{intervention_match}}, \code{\link{target}},
##'   \code{\link{model_formula}}, \code{\link{run_rtmle}}
##' @author Thomas A. Gerds \email{tag@@biostat.ku.dk}
##' @examples
##' x <- rtmle_init(time_grid = 0:3, name_id = "id",
##'                 name_outcome = "Y", name_competing = "Dead",
##'                 name_censoring = "Censored", censored_label = "censored")
##' ab_intervention <- data.frame(
##'     time_node = x$intervention_nodes,
##'     A = factor("1", levels = c("0", "1")),
##'     B = factor("0", levels = c("0", "1"))
##' )
##' x <- regime(x, name = "Always_A_never_B", intervention = ab_intervention,
##'             multiple_treatment_factorization = "sequential")
##'
##' # Alternatively, model A and B separately given the same prior history.
##' x <- regime(x, name = "Always_A_never_B", intervention = ab_intervention,
##'             multiple_treatment_factorization = "independent")
##'
##' # Register a dynamic rule that stops A after a contraindication.
##' x <- regime(
##'     x, name = "A_until_bleeding",
##'     intervention = data.frame(
##'         time_node = x$intervention_nodes,
##'         A = factor("1", levels = c("0", "1"))
##'     ),
##'     intervene_function = treat_unless(
##'         contra_indication = "bleeding",
##'         action = 0
##'     ),
##'     adherence_model_strata = "bleeding"
##' )
##'
##' # Halve the odds of departing from the bleeding rule.
##' x <- regime(x, "shifted", intervention = "A_until_bleeding", delta = 0.5)
##'
##' # Calibrate departures from a joint treatment plan to 20 percent.
##' x <- regime(x, "A_only", c(1, 0), c("A", "B"))
##' x <- regime(x, "calibrated", intervention = "A_only",
##'             calibrate = TRUE, calibration_target = 0.2)
##'
##' # Compare always treating with stopping after bleeding recorded
##' # before the decision. At the first node, everyone is assigned A.
##' data(rtmle_object)
##' stop_after_bleeding <- function(data, intervention_table, time_node, event) {
##'     updated <- intervene(data, intervention_table, time_node)
##'     nodes <- unique(intervention_table$time_node)
##'     for (node in nodes[nodes > 0 & nodes <= time_node]) {
##'         history <- paste0(event, "_", seq_len(node) - 1L)
##'         has_bled <- Reduce(`|`, lapply(history, function(column) {
##'             data[[column]] %in% c("1", "TRUE")
##'         }))
##'         treatment <- paste0("A_", node)
##'         treatment_values <- updated[[treatment]]
##'         no_treatment <- if (is.logical(treatment_values)) FALSE else 0L
##'         treatment_values[has_bled] <- no_treatment
##'         updated[[treatment]] <- treatment_values
##'     }
##'     updated
##' }
##' x <- regime(rtmle_object, name = "A_until_bleeding",
##'             treatment_variables = "A", intervention = 1,
##'             intervene_function = stop_after_bleeding,
##'             intervene_function_args = list(event = "bleeding"))
##' x <- target(x, name = "Bleeding rule",
##'             regimes = c("Always_A", "A_until_bleeding"))
##' x <- model_formula(x)
##' x <- run_rtmle(x, targets = "Bleeding rule", time_horizon = 3)
##' summary(x, targets = "Bleeding rule")
##'
##' # Reduce first departures by 20 percent among initiators.
##' x <- regime(rtmle_object, "usual", intervention = "Always_A", delta = 1)
##' x <- regime(x, "reduced", intervention = "Always_A", calibrate = TRUE,
##'             calibration_type = "relative", calibration_target = 0.2)
##' # Include non-initiation in a 20 percent reduction for the full cohort.
##' x <- regime(x, "from_start", intervention = "Always_A", calibrate = TRUE,
##'             calibration_type = "relative", calibration_target = 0.2,
##'             include_baseline = TRUE)
##' x <- target(x, "Full cohort", "from_start")
##' x <- target(x, "Initiators", c("usual", "reduced"), treatment_group = 1)
##' x <- model_formula(x)
##' x <- run_rtmle(x, targets = c("Initiators", "Full cohort"), time_horizon = 3)
##' summary(x, targets = c("Initiators", "Full cohort"))
##' @export
protocol <- function(x,
                     name,
                     intervention,
                     treatment_variables,
                     intervene_function = NULL,
                     multiple_treatment_factorization = "joint",
                     adherence_model_strata = NULL,
                     intervene_function_args = NULL,
                     ...,
                     delta = NULL,
                     calibrate = FALSE,
                     calibration_target = NULL,
                     calibration_type = c("absolute", "relative"),
                     calibration_reference = c("observed", "initiated", "common"),
                     odds = c("departure", "adherence"),
                     include_baseline = FALSE) {
    dots <- list(...)
    if (length(dots) > 0L) {
        dot_names <- names(dots)
        if (!is.null(dot_names) &&
            "dynamic_propensity_instructions" %in% dot_names) {
            stop(
                "The former interface was removed: ",
                "dynamic_propensity_instructions; use adherence_model_strata instead."
            )
        }
        stop(
            "Unused argument(s): ",
            paste(dot_names[!is.na(dot_names) & nzchar(dot_names)], collapse = ", ")
        )
    }
    variable <- time_node <- NULL
    # Inherit only the plan. Fitted probabilities and targeting results
    # belong to the original regime.
    plan_name <- NULL
    if (is.character(intervention) && length(intervention) == 1L &&
        (missing(treatment_variables) || !intervention %in% c("0", "1"))) {
        plan_name <- intervention
        if (!plan_name %in% names(x$regimes))
            stop("Unknown treatment regime: ", plan_name, ".")
        if (name == plan_name)
            stop("Give the incremental regime a different name from its treatment plan.")
        plan <- x$regimes[[plan_name]]
        if (!is.null(plan$incremental))
            stop("The treatment plan must be a non-incremental regime.")
        if (is.null(delta) && !isTRUE(calibrate))
            stop("Referencing a treatment regime requires delta or calibrate = TRUE.")
        if (!missing(treatment_variables) || !missing(intervene_function) ||
            !missing(intervene_function_args) || !missing(adherence_model_strata) ||
            !missing(multiple_treatment_factorization))
            stop("Set the treatment variables, rule, factorization and strata on the original regime.")
        if (isTRUE(plan$dynamic_intervention)) intervene_function <- plan$intervene_function
        intervene_function_args <- plan$intervene_function_args
        multiple_treatment_factorization <- plan$multiple_treatment_factorization
        adherence_model_strata <- plan$adherence_model_strata
    }

    if (length(multiple_treatment_factorization) != 1L || !is.character(multiple_treatment_factorization) || is.na(multiple_treatment_factorization) ||
        !multiple_treatment_factorization %in% c("joint", "sequential", "independent")) {
        stop("Argument multiple_treatment_factorization must be one of: ", paste(c("joint", "sequential", "independent"), collapse = ", "), ".")
    }
    if (!is.null(adherence_model_strata) && (!is.character(adherence_model_strata) || anyNA(adherence_model_strata) || any(!nzchar(adherence_model_strata)))){
        stop("Argument adherence_model_strata must be NULL or a character vector of variable names.")
    }
    if (length(adherence_model_strata) == 0L) {
        adherence_model_strata <- NULL
    }
    if (!is.null(adherence_model_strata) && length(intervene_function) == 0L) {
        stop(
            "`adherence_model_strata` is only for dynamic treatment rules; ",
            "supply `intervene_function`."
        )
    }

    allowed_intervention_node_names <- c(
        "time_node", "intervention_node", "node", "time_grid", "time"
    )
    if (!is.null(plan_name)) {
        treatment_variables <- plan$treatment_variables
        treatment_options <- plan$treatment_options
        intervention_table <- data.table::copy(plan$intervention_table)
    } else if (inherits(intervention, "data.frame")) {
        intervention_table <- data.table::copy(intervention)
        data.table::setDT(intervention_table)
        treatment_variables <- names(intervention_table)
        intervention_node_name <- intersect(
            treatment_variables,
            allowed_intervention_node_names
        )
        if (length(intervention_node_name) > 0L) {
            if (length(intervention_node_name) > 1L) {
                intervention_node_name <- intervention_node_name[[1L]]
            }
            treatment_variables <- setdiff(
                treatment_variables,
                intervention_node_name
            )
        } else if (length(x$intervention_nodes) > 1L) {
            stop(
                "Argument intervention needs to have a variable called ",
                "'intervention_node' with values equal to or a subset of ",
                "x$intervention_nodes."
            )
        }
        if (any(grepl("_[0-9]+$", treatment_variables))) {
            stop("Treatment variables should be given without time suffix.")
        }
        if (any(is.na(match(
            intervention_table[["time_node"]],
            x$intervention_nodes,
            nomatch = NA
        )))) {
            too_many <- which(is.na(match(
                intervention_table[["time_node"]],
                x$intervention_nodes,
                nomatch = NA
            )))
            stop(
                "The following time points are not registered as intervention ",
                "nodes in the object: ",
                paste(intervention_table[["time_node"]][too_many], collapse = ", ")
            )
        }
        data.table::setnames(
            intervention_table,
            old = intervention_node_name,
            new = "time_node"
        )
        treatment_options <- lapply(treatment_variables, function(variable) {
            if (!is.factor(intervention[[variable]])) {
                stop(
                    "The treatment variables must be factors. Problem with ",
                    variable, "."
                )
            }
            if (length(levels(intervention[[variable]])) != 2L) {
                stop(
                    "All treatment variables must have exactly 2 levels. ",
                    "Problem with variable ", variable, "."
                )
            }
            levels(intervention[[variable]])
        })
        names(treatment_options) <- treatment_variables
    } else {
        if (!missing(treatment_variables) &&
            length(treatment_variables) == length(intervention) &&
            all(intervention %in% c(0, 1))) {
            intervention_table <- data.table::as.data.table(lapply(
                seq_along(treatment_variables),
                function(index) factor(intervention[[index]], levels = c(0, 1))
            ))
            intervention_table <- cbind(
                time_node = x$intervention_nodes,
                intervention_table
            )
            data.table::setnames(
                intervention_table,
                c("time_node", treatment_variables)
            )
            treatment_options <- lapply(treatment_variables, function(x) c(0, 1))
            names(treatment_options) <- treatment_variables
        } else {
            stop(
                "Argument intervention is not a data.frame. Hence it must ",
                "be a vector of 0s and 1s with the same length as ",
                "argument treatment_variables."
            )
        }
    }

    if (is.null(plan_name)) {
        intervention_table <- data.table::melt(
            intervention_table,
            id.vars = "time_node",
            variable.name = "variable",
            value.name = "value",
            value.factor = TRUE
        )[, variable := paste0(variable, "_", time_node)]
    }

    if (length(intervene_function) > 0L &&
        !(is.function(intervene_function) ||
          (is.character(intervene_function) && length(intervene_function) == 1L &&
           !is.na(intervene_function) && nzchar(intervene_function)))) {
        stop("intervene_function must be a function or the name of a function.")
    }
    if (!is.null(intervene_function_args) &&
        !is.list(intervene_function_args)) {
        stop("intervene_function_args must be a named list.")
    }
    if (length(intervene_function_args) > 0L) {
        argument_names <- names(intervene_function_args)
        reserved_names <- c(
            "data",
            "intervention_table",
            "time_node",
            "time",
            "current_time",
            "current.time"
        )
        if (is.null(argument_names) ||
            anyNA(argument_names) ||
            any(!nzchar(argument_names)) ||
            anyDuplicated(argument_names) ||
            any(argument_names %in% reserved_names)) {
            stop(
                "intervene_function_args must be a named list with unique ",
                "non-reserved argument names."
            )
        }
        if (length(intervene_function) == 0L) {
            stop(
                "intervene_function_args requires an intervene_function."
            )
        }
    }

    if (!is.logical(calibrate) || length(calibrate) != 1L || is.na(calibrate))
        stop("calibrate must be TRUE or FALSE.")
    if (!is.logical(include_baseline) || length(include_baseline) != 1L || is.na(include_baseline))
        stop("include_baseline must be TRUE or FALSE.")
    if (include_baseline && !calibrate && is.null(delta))
        stop("include_baseline requires delta or calibrate = TRUE.")
    if (!calibrate && (!is.null(calibration_target) || !missing(calibration_type) ||
                       !missing(calibration_reference)))
        stop("Calibration arguments require calibrate = TRUE.")
    x$regimes[[name]] <- NULL
    if (calibrate || !is.null(delta)) {
        n_treatments <- length(treatment_variables)
        if (is.null(plan_name) && length(intervene_function))
            stop("Supply a static plan directly or register the dynamic rule first and refer to it by name.")
        if (!n_treatments || anyNA(intervention_table$value) ||
            !identical(sort(as.integer(intervention_table$time_node)),
                       rep(x$intervention_nodes, each = n_treatments)))
            stop("The plan must assign every treatment at every decision node.")
        calibration_type <- match.arg(calibration_type)
        if (n_treatments > 1L &&
            (multiple_treatment_factorization != "joint" || include_baseline ||
             (calibrate && calibration_type != "absolute")))
            stop("Incremental treatment combinations require joint factorization, fixed baseline assignment and, when calibrating, an absolute target.")
        calibration_reference <- match.arg(calibration_reference)
        if (calibrate) {
            if (!is.null(delta)) stop("Omit delta when calibrate = TRUE.")
            if (!is.numeric(calibration_target) || length(calibration_target) != 1L ||
                !is.finite(calibration_target) || calibration_target < 0 || calibration_target >= 1 ||
                (calibration_type == "absolute" && calibration_target == 0))
                stop("Supply a calibration_target between 0 and 1 (0 only for a relative reduction).")
            if (!include_baseline && calibration_type == "relative" && calibration_reference == "observed" &&
                (length(intervene_function) || length(unique(intervention_table$value)) > 1L))
                stop("For a changing plan use calibration_reference = 'common' or 'initiated'.")
        } else if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) || delta <= 0) {
            stop("delta must be a finite positive number.")
        }
        x$regimes[[name]]$incremental <- list(delta = delta, odds = match.arg(odds), calibrate = calibrate,
            target = calibration_target, type = calibration_type, reference = calibration_reference,
            include_baseline = include_baseline, plan = plan_name)
    }
    x$regimes[[name]]$dynamic_intervention <- length(intervene_function) > 0L
    x$regimes[[name]]$intervene_function <- if (length(intervene_function) > 0L) {
        intervene_function
    } else {
        "intervene"
    }
    x$regimes[[name]]$intervene_function_args <- intervene_function_args
    x$regimes[[name]]$treatment_variables <- treatment_variables
    x$regimes[[name]]$treatment_options <- treatment_options
    x$regimes[[name]]$intervention_table <- intervention_table[]
    x$regimes[[name]]$multiple_treatment_factorization <-
        multiple_treatment_factorization
    x$regimes[[name]]$adherence_model_strata <- adherence_model_strata

    if (length(x$names$treatment_options) == 0L) {
        x$names$treatment_options <- treatment_options
    } else {
        new_options <- setdiff(
            names(treatment_options),
            names(x$names$treatment_options)
        )
        if (length(new_options) > 0L) {
            x$names$treatment_options <- c(
                x$names$treatment_options,
                treatment_options[new_options]
            )
        }
    }
    x <- intervention_match(x, regime_name = name)
    x
}

######################################################################
##' @rdname protocol
##' @export
regime <- protocol

######################################################################
### protocol.R ends here
