# Continuous-time ICE-IPCW recursion. The models and results use the same
# learner protocol and result tables as the discrete-time analysis.
run_rtmle_continuous <- function(x, targets = NULL, learner = NULL,
                                 estimator = "tmle", time_horizon = NULL,
                                 refit = TRUE, seed = NULL, subsets = NULL,
                                 keep_influence = TRUE, save_fitted_objects = FALSE,
                                 progressbar = 0, verbose = FALSE,
                                 conservative = TRUE, weight_truncation = x$tuning_parameters$weight_truncation,
                                 stratify_sequential_regression = FALSE,
                                 intervene_all_sequential_regression = FALSE,
                                 intervention_hook = NULL,
                                 exclude_latest_covariate = NULL,
                                 minority_threshold = x$tuning_parameters$minority_threshold, ...) {
    supplied <- list(...)
    unknown <- setdiff(names(supplied), ".gbound")
    if (length(unknown) || is.null(names(supplied)) && length(supplied))
        stop("Unused continuous-time arguments: ", paste(unknown, collapse = ", "))
    gbound <- supplied[[".gbound"]]
    learner_names <- c("outcome", "propensity", "censoring", "event", "grid", "integration_grid_size")
    if (is.null(learner)) learner <- list()
    if (!is.list(learner) ||
        (length(learner) && (is.null(names(learner)) ||
         anyDuplicated(names(learner)) || any(!names(learner) %in% learner_names))))
        stop("For continuous time, learner must be a named list with entries selected from ",
             paste(learner_names, collapse = ", "), ".")
    learners <- learner
    default_outcome <- if (is.null(learners$outcome)) "learn_oipcw" else learners$outcome
    defaults <- list(outcome = default_outcome, propensity = "learn_glm", censoring = "learn_coxph",
                     event = "learn_coxph", grid = default_outcome, integration_grid_size = 100L)
    learners <- utils::modifyList(defaults, learners, keep.null = TRUE)
    learners$outcome <- default_outcome
    integration_grid_size <- learners$integration_grid_size
    if (is.null(minority_threshold)) minority_threshold <- 8
    if (!is.numeric(minority_threshold) || length(minority_threshold) != 1L ||
        !is.finite(minority_threshold) || minority_threshold < 0 ||
        minority_threshold != floor(minority_threshold))
        stop("minority_threshold must be a nonnegative integer.")
    x$tuning_parameters$minority_threshold <- minority_threshold
    if (!is.null(weight_truncation) &&
        (!is.numeric(weight_truncation) || length(weight_truncation) != 2L ||
         any(!is.finite(weight_truncation)) || any(weight_truncation < 0 | weight_truncation > 1) ||
         weight_truncation[1L] > weight_truncation[2L] || weight_truncation[2L] == 0))
        stop("weight_truncation must give two ordered probability bounds in [0, 1], with a positive upper bound.")
    x$tuning_parameters["weight_truncation"] <- list(weight_truncation)
    if (!is.logical(conservative) || length(conservative) != 1L || is.na(conservative))
        stop("conservative must be TRUE or FALSE.")
    if (!is.character(estimator) || length(estimator) != 1L ||
        !estimator %in% c("tmle", "one-step", "sequential_regression"))
        stop("Continuous estimator must be 'tmle', 'one-step', or 'sequential_regression'.")
    if (!conservative) {
        if (estimator != "one-step")
            stop("The experimental non-conservative correction requires estimator = 'one-step'.")
        if (is.null(learners$event))
            stop("A history-conditional learner$event is required for non-conservative estimation.")
        if (!is.numeric(integration_grid_size) || length(integration_grid_size) != 1L ||
            !is.finite(integration_grid_size) || integration_grid_size < 2 ||
            integration_grid_size != floor(integration_grid_size))
            stop("integration_grid_size must be an integer of at least 2.")
    }
    if (length(subsets)) stop("Continuous-time subset analyses are not yet supported; subset the input data first.")
    prepared <- continuous_prepared_data(x)
    if (is.null(prepared) || is.null(x$model_formula_options) || !length(x$models))
        stop("Run prepare_rtmle_data and model_formula before run_rtmle.")
    if (!identical(prepared$baseline_snapshot, x$data$baseline_data))
        stop("Baseline data changed since preparation; rerun prepare_rtmle_data and model_formula.")
    if (is.null(time_horizon)) time_horizon <- max(x$time_grid)
    if (!is.numeric(time_horizon) || !length(time_horizon) || any(!is.finite(time_horizon)) ||
        anyDuplicated(time_horizon) || !all(time_horizon %in% x$time_grid[-1L]))
        stop("time_horizon must select positive time-grid node indices.")
    # Public time horizons are grid-node indices; event histories use time values.
    horizon_times <- x$time_grid_scale[time_horizon + 1L]
    if (!length(x$targets)) stop("Define at least one target with target().")
    if (is.null(targets)) targets <- names(x$targets)
    if (!is.character(targets) || !length(targets) || !all(targets %in% names(x$targets))) stop("Unknown targets.")
    regimes <- unique(unlist(lapply(x$targets[targets], `[[`, "regimes")))
    if (!all(regimes %in% names(x$regimes))) stop("A requested regime is not defined.")
    if (any(vapply(x$regimes[regimes], function(regime) !isTRUE(regime$dynamic_intervention), logical(1))))
        continuous_check_static_support(prepared$treatment_support, horizon_times)
    if (!is.null(intervention_hook) && !is.function(intervention_hook)) stop("intervention_hook must be a function.")
    for (flag in list(refit, keep_influence, save_fitted_objects,
                      stratify_sequential_regression, intervene_all_sequential_regression))
        if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) stop("Analysis flags must be TRUE or FALSE.")
    if (intervene_all_sequential_regression &&
        any(vapply(x$regimes[regimes], function(regime) isTRUE(regime$dynamic_intervention), logical(1))))
        stop("intervene_all_sequential_regression is not supported for dynamic continuous-time regimes.")
    parsed <- continuous_nuisance_learner(learners$outcome)
    parsed_grid <- if (!conservative) continuous_nuisance_learner(learners$grid)
    for (spec in list(parsed, parsed_grid)) {
        if (any(vapply(spec$learners, is_weighted_ipcw_learner, logical(1)))) {
            stop("Weighted IPCW learners must be specified as a single continuous-time outcome or grid learner.")
        }
    }
    weighted_outcome <- is_weighted_ipcw_learner(parsed)
    fit_propensity <- estimator != "sequential_regression"
    if (fit_propensity && is.null(learners$propensity))
        stop("Specify learner$propensity for TMLE or one-step estimation.")
    parsed_propensity <- if (fit_propensity) continuous_nuisance_learner(learners$propensity)
    if (is_weighted_ipcw_learner(parsed_propensity)) stop("Weighted IPCW learners are outcome learners.")
    model_options <- x$model_formula_options
    lag <- model_options$lag
    # Cache only nuisance fits, which do not depend on the outcome learner.
    specification <- list(propensity = parsed_propensity,
                           censoring = continuous_censoring_specification(learners$censoring, model_options),
                           lag = lag, gbound = if (fit_propensity) gbound, model_options = model_options,
                           exclude_latest_covariate = if (fit_propensity) exclude_latest_covariate,
                           seed = seed, save_fitted_objects = save_fitted_objects)
    if (!conservative) specification$event_learner <- continuous_nuisance_learner(learners$event)
    if (weighted_outcome || !conservative) specification$keep_censoring_prediction_models <- TRUE
    # Changing the outcome analysis invalidates results, but can leave the
    # nuisance fits reusable. Changing their specification invalidates both.
    analysis_specification <- list(nuisance = specification, learner = parsed,
                                    estimator = estimator,
                                    minority_threshold = minority_threshold,
                                    weight_truncation = weight_truncation,
                                    stratify = stratify_sequential_regression,
                                    intervene_all = intervene_all_sequential_regression,
                                    intervention_hook = intervention_hook)
    if (!conservative) {
        analysis_specification$integration_grid_size <- integration_grid_size
        analysis_specification$grid_learner <- parsed_grid
    }
    has_censoring <- any(prepared$info$is_censored)
    experimental <- continuous_experimental_features(analysis_specification, x$regimes[regimes], has_censoring)
    if (length(experimental)) {
        message("The continuous-time RTMLE implementation is experimental for the feature(s) ",
                paste(experimental, collapse = ", "), ".")
    }
    previous <- x$analysis_specification
    if (!identical(analysis_specification, previous)) {
        x$estimate <- x$IC <- x$sequential_outcome_regression <- NULL
        x$run_time_horizons <- NULL
        for (block in grep("^time_", names(x$models), value = TRUE)) {
            x$models[[block]]$outcome <- lapply(x$models[[block]]$outcome, function(model) {
                model$fit <- NULL
                model
            })
        }
        for (name in names(x$regimes)) x$regimes[[name]]$cumulative_intervention_probs <- NULL
    }
    if (!identical(specification, previous$nuisance)) {
        for (name in names(x$regimes)) x$regimes[[name]]$nuisance_cache <- NULL
        censoring <- specification$censoring
        shared_model <- if (isTRUE(censoring$time_varying)) "time_varying" else if (isTRUE(censoring$marginal)) "marginal"
        template <- if (!is.null(shared_model)) x$models$censoring[[shared_model]]
        x$models$censoring <- NULL
        if (!is.null(template))
            x$models$censoring[[shared_model]] <- template[c("formula", "input_formula")]
        for (block in grep("^time_", names(x$models), value = TRUE)) {
            for (name in intersect(names(x$models[[block]]), names(x$regimes))) {
                x$models[[block]][[name]] <- lapply(x$models[[block]][[name]], function(model) {
                    model[c("fit", "fit_summary", "fitted_formula")] <- NULL
                    model
                })
            }
        }
    }
    results <- list()
    diagnostics <- list()
    for (regime_name in regimes) {
        regime <- x$regimes[[regime_name]]
        regime$continuous_baseline_covariates <- prepared$baseline_covariates
        regime$continuous_time_covariates <- prepared$time_covariates
        a <- regime$static_intervention
        if (refit || is.null(regime$nuisance_cache)) {
            nuisance <- continuous_propensity(
                prepared, learner = if (fit_propensity) learners$propensity,
                censoring_learner = learners$censoring, lag = lag, static_intervention = a,
                exclude_latest_covariate = specification$exclude_latest_covariate,
                gbound = specification$gbound, seed = seed, save_fitted_objects = save_fitted_objects,
                regime = regime, model_options = model_options,
                event_learner = if (!conservative) learners$event,
                keep_censoring_prediction_models = weighted_outcome,
                model_formulas = x$models, regime_name = regime_name)
            x <- continuous_store_nuisance_models(x, nuisance$models, regime_name, save_fitted_objects)
            for (model in nuisance$models$treatment)
                nuisance$diagnostics <- continuous_merge_diagnostics(nuisance$diagnostics, model$diagnostics)
            cache <- nuisance
            cache$models <- cache$prepared_data_object <- cache$marginal_censoring_fit <- NULL
            x$regimes[[regime_name]]$nuisance_cache <- cache
        } else {
            nuisance <- regime$nuisance_cache
            nuisance$prepared_data_object <- prepared
        }
        diagnostics <- continuous_merge_diagnostics(diagnostics, nuisance$diagnostics)
        # Nuisance models are shared across horizons for the same regime.
        for (node in time_horizon) {
            th <- x$time_grid_scale[node + 1L]
            grid <- if (!conservative && has_censoring)
                seq(0, th, length.out = integration_grid_size + 1)
            if (verbose || progressbar) message("Continuous time: ", regime_name, ", horizon ", th)
            fitted <- continuous_sequential_regression(
                nuisance, th, a, parsed, estimator, lag, seed,
                x$tuning_parameters$prediction_range,
                stratify_sequential_regression, intervene_all_sequential_regression,
                intervention_hook, save_fitted_objects, regime,
                model_options = model_options, q_grid = grid,
                grid_learner = parsed_grid, minority_threshold = minority_threshold,
                weight_truncation = weight_truncation, model_formulas = x$models, keep_weights = TRUE)
            if (fit_propensity) {
                probability <- fitted$weights
                active <- probability > 0
                probability[active] <- 1 / probability[active]
                probability[!active] <- NA_real_
                x$regimes[[regime_name]]$cumulative_intervention_probs[[paste0("time_horizon_", node)]] <- probability
            }
            outcome_name <- model_options$node_names$outcome
            if (!length(outcome_name)) outcome_name <- "Y"
            for (event in names(fitted$models)) {
                k <- as.integer(sub("^event_", "", event))
                x$models[[paste0("time_", k - 1L)]]$outcome[[paste0(outcome_name, "_", k)]]$
                    fit[[regime_name]][[paste0("sequence_time_", node)]] <- fitted$models[[event]]
            }
            if (!is.null(grid)) {
                phi_c <- withr::with_preserve_seed(
                    continuous_censoring_correction(nuisance, th, grid, fitted$q_grid, fitted$weights))
                fitted$ic <- fitted$ic + phi_c
                fitted$estimate <- fitted$ice_ipcw + mean(fitted$ic)
                fitted$se <- stats::sd(fitted$ic) / sqrt(length(fitted$ic))
            }
            diagnostics <- continuous_merge_diagnostics(diagnostics, fitted$diagnostics)
            for (target_name in targets) {
                if (!regime_name %in% x$targets[[target_name]]$regimes) next
                results[[length(results) + 1L]] <- data.table::data.table(
                    Target = factor(target_name), Regime = factor(regime_name),
                    Target_parameter = factor("Risk"), Time_horizon = node,
                    Estimator = factor(estimator), Estimate = fitted$estimate,
                    P_value = NA_real_, Standard_error = fitted$se,
                    Lower = pmax(0, fitted$estimate - stats::qnorm(.975) * fitted$se),
                    Upper = pmin(1, fitted$estimate + stats::qnorm(.975) * fitted$se),
                    ICE_IPCW = fitted$ice_ipcw, IPW = fitted$ipw)
                horizon_name <- paste0("time_horizon_", node)
                # summary.rtmle uses these subject-aligned curves for contrasts.
                x$IC[[target_name]][[regime_name]][[horizon_name]] <- fitted$ic
                x$sequential_outcome_regression[[target_name]][[regime_name]][[horizon_name]] <- fitted$models
            }
        }
    }
    # Replace only the requested result rows when adding horizons to a fit.
    new_results <- data.table::rbindlist(results)
    old <- x$estimate$Main_analysis
    if (!is.null(old)) {
        keys <- c("Target", "Regime", "Time_horizon", "Estimator")
        old <- old[!new_results, on = keys]
        new_results <- data.table::rbindlist(list(old, new_results), fill = TRUE)
    }
    data.table::setkeyv(new_results, c("Target", "Regime", "Target_parameter", "Time_horizon", "Estimator"))
    x$estimate$Main_analysis <- new_results
    x$learner <- parsed
    x$unparsed_learner <- learner
    x$analysis_specification <- analysis_specification
    x$tuning_parameters$conservative <- conservative
    x$tuning_parameters$integration_grid_size <- if (!conservative) integration_grid_size
    x$run_time_horizons <- sort(unique(c(x$run_time_horizons, time_horizon)))
    x$save_fitted_objects <- save_fitted_objects
    x$diagnostics <- diagnostics
    x
}
