continuous_censoring_rhs <- function(formula, argument) {
    if (is.null(formula)) return(NULL)
    if (inherits(formula, "formula")) formula <- paste(deparse(formula), collapse = " ")
    parsed <- if (is.character(formula) && length(formula) == 1L && !is.na(formula))
        tryCatch(stats::as.formula(formula), error = function(e) NULL)
    if (length(parsed) != 2L)
        stop(argument, " must be a one-sided formula.")
    formula
}

# Remove censoring model options before invoking the learner itself.
continuous_censoring_specification <- function(learner, model_options = NULL) {
    if (is.null(learner)) return(NULL)
    parsed <- continuous_nuisance_learner(learner)
    if (identical(parsed$name, "superlearn"))
        stop("The censoring learner must be a single survival learner; censoring ensembles are not supported.")
    time_varying <- parsed$args[["time_varying", exact = TRUE]]
    if (is.null(time_varying)) time_varying <- FALSE
    if (!is.logical(time_varying) || length(time_varying) != 1L || is.na(time_varying))
        stop("learner$censoring time_varying must be TRUE or FALSE.")
    time_varying <- time_varying || isTRUE(model_options$time_varying_cox_censoring)
    marginal <- parsed$args[["marginal_censoring", exact = TRUE]]
    if (!is.null(marginal) && (!is.logical(marginal) || length(marginal) != 1L || is.na(marginal)))
        stop("learner$censoring marginal_censoring must be TRUE or FALSE.")
    if (!is.null(model_options$marginal_censoring)) marginal <- model_options$marginal_censoring
    if (is.null(marginal)) marginal <- !time_varying
    if (time_varying && marginal)
        stop("A time-varying censoring model cannot be combined with marginal_censoring = TRUE.")
    formula <- parsed$args[["marginal_censoring_formula", exact = TRUE]]
    if (marginal && !is.null(model_options$censoring_formula)) formula <- model_options$censoring_formula
    if (!is.null(formula)) {
        if (!marginal) stop("marginal_censoring_formula requires marginal_censoring = TRUE.")
        formula <- continuous_censoring_rhs(formula, "marginal_censoring_formula")
    }
    parsed$args[["marginal_censoring"]] <- NULL
    parsed$args[["marginal_censoring_formula"]] <- NULL
    current_formula <- parsed$args[["censoring_formula", exact = TRUE]]
    if (time_varying && !is.null(model_options$censoring_formula)) current_formula <- model_options$censoring_formula
    if (!is.null(current_formula)) {
        if (!time_varying) stop("censoring_formula requires time_varying_cox_censoring = TRUE in model_formula().")
        current_formula <- continuous_censoring_rhs(current_formula, "censoring_formula")
    }
    parsed$args[["time_varying"]] <- NULL
    parsed$args[["censoring_formula"]] <- NULL
    list(learner = parsed, marginal = marginal, formula = formula,
         time_varying = time_varying, current_formula = current_formula)
}
