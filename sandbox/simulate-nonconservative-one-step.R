# Run from the repository root with Rscript.
#   Rscript sandbox/simulate-nonconservative-one-step.R
#   Rscript sandbox/simulate-nonconservative-one-step.R 10 1000 20,100 one-step.rds 4 4
# The optional arguments are replications, sample sizes, grid sizes, an RDS
# output path, maximum treatment reassessments, and workers (Unix only).
# The defaults are 500 replications per sample size and four reassessments.
# Follow-up is measured in years. The default horizon is one year.
# To use the functions interactively, load the package checkout and source this file.

event_rates <- function(W, L, A, can_visit) {
    multiplier <- exp(0.85 * W + 0.75 * L - 0.55 * A)
    list(outcome = 0.19 * multiplier, competing = 0.08 * multiplier,
         visit = 3 * multiplier * can_visit)
}

probability_L <- function(W, A) plogis(-0.65 + 1.15 * W - 0.65 * A)
dropout_rate <- function(W) ifelse(W == 1, 0.85, 0.12)

simulate_one_step_cohort <- function(n, tau, dropout = TRUE, max_visits = 4L) {
    id <- seq_len(n)
    W <- rbinom(n, 1, 0.5)
    A0 <- rbinom(n, 1, plogis(-0.6 + 0.9 * W))
    baseline <- data.frame(id = id, W = W, A_0 = A0, L_0 = 0)

    # Draw dropout once from its baseline-only hazard. Generate the complete
    # outcome and treatment history before applying this observation cutoff.
    censoring <- rexp(n, dropout_rate(W))
    if (!dropout) censoring[] <- Inf
    active <- id
    time <- numeric(n)
    A <- observed_A <- A0
    L <- observed_L <- integer(n)
    terminal_time <- rep(tau, n)
    terminal <- rep("tauend", n)
    visit_count <- integer(n)
    visits <- vector("list", max_visits)
    for (j in 0:max_visits) {
        if (!length(active)) break
        rates <- event_rates(W[active], L[active], A[active], can_visit = j < max_visits)
        total <- rates$outcome + rates$competing + rates$visit
        time[active] <- time[active] + rexp(length(active), total)
        cause <- runif(length(active)) * total
        before_end <- time[active] < tau
        failed <- before_end & cause < rates$outcome + rates$competing
        terminal_time[active[failed]] <- time[active[failed]]
        terminal[active[failed]] <- ifelse(cause[failed] < rates$outcome[failed], "Y", "D")
        if (j == max_visits) break
        active <- active[before_end & !failed]
        if (!length(active)) break

        # Measure L before updating treatment at each reassessment.
        L[active] <- rbinom(length(active), 1, probability_L(W[active], A[active]))
        # Treatment persistence retains support for both sustained regimes.
        A[active] <- rbinom(length(active), 1,
                           plogis(0.7 * (W[active] - 0.5) + 0.8 * (L[active] - 0.5) +
                                  1.5 * (A[active] - 0.5)))
        seen <- active[time[active] < censoring[active]]
        visit_count[seen] <- visit_count[seen] + 1L
        observed_A[seen] <- A[seen]
        observed_L[seen] <- L[seen]
        visits[[j + 1L]] <- data.frame(id = seen, time = time[seen], event = rep("A", length(seen)),
                                       A = A[seen], L = L[seen])
    }
    censored <- censoring < terminal_time
    terminal[censored] <- "C"
    ends <- data.frame(id = id, time = pmin(terminal_time, censoring), event = terminal,
                       A = observed_A, L = observed_L)
    events <- do.call(rbind, c(list(ends), visits))
    list(baseline = baseline, events = events, terminal = terminal, visit_count = visit_count)
}

one_step_truth <- function(tau, max_visits = 4L) {
    risk_given_W <- function(W, A) {
        # Transient states record the visit count and current L under fixed A.
        # The last two states are absorbing outcome and competing events.
        states <- expand.grid(L = 0:1, visits = 0:max_visits)
        outcome <- nrow(states) + 1L
        competing <- outcome + 1L
        generator <- matrix(0, competing, competing)
        rates <- event_rates(W, states$L, A, states$visits < max_visits)
        generator[seq_len(nrow(states)), outcome] <- rates$outcome
        generator[seq_len(nrow(states)), competing] <- rates$competing
        probability <- probability_L(W, A)
        for (i in which(states$visits < max_visits)) {
            next_states <- which(states$visits == states$visits[i] + 1L)
            generator[i, next_states] <- rates$visit[i] * c(1 - probability, probability)
        }
        diag(generator) <- -rowSums(generator)
        Matrix::expm(Matrix::Matrix(tau * generator, sparse = FALSE))[1L, outcome]
    }
    risk <- vapply(0:1, function(A) mean(vapply(0:1, risk_given_W, numeric(1), A = A)), numeric(1))
    c(Never_A = risk[1L], Always_A = risk[2L], Risk_difference = diff(risk))
}

prepare_one_step_cohort <- function(cohort, tau, max_visits = 4L) {
    x <- rtmle::rtmle_init(c(0, tau), name_id = "id", name_time = "time",
                          name_outcome = "Y", name_competing = "D", name_censoring = "C",
                          continuous_time = TRUE)
    x <- rtmle::add_baseline_data(x, cohort$baseline)
    x <- rtmle::add_continuous_data(x, event_data = cohort$events, time_covariates = "L",
                                   treatment_events = "A", covariate_events = NULL)
    x <- rtmle::prepare_rtmle_data(x, last_non_terminal_event = max_visits)
    x <- rtmle::regime(x, "Never_A", intervention = 0, treatment_variables = "A")
    x <- rtmle::regime(x, "Always_A", intervention = 1, treatment_variables = "A")
    x <- rtmle::target(x, "risk", regimes = c("Never_A", "Always_A"))
    rtmle::model_formula(x, Markov = c("A", "L"), verbose = FALSE)
}

fit_one_step_cohort <- function(x, grid_size) {
    censoring <- list(name = "baseline_cox", fun = "learn_coxph", marginal_censoring = TRUE,
                      marginal_censoring_formula = ~ W)
    # The package reports the experimental status of the correction on each fit.
    # Hide that repeated message and retain learner warnings below.
    fit <- suppressMessages(rtmle::run_rtmle(
        x, estimator = "one-step", conservative = is.na(grid_size), time_horizon = 1L,
        learner = "learn_oipcw", grid_learner = "learn_oipcw", propensity_learner = "learn_glm", lag = 1L,
        event_learner = "learn_coxph", censoring_learner = censoring,
        integration_grid_size = if (is.na(grid_size)) 100L else grid_size))
    result <- as.data.frame(summary(fit, reference = list(risk = "Never_A")))
    result <- result[result$Target_parameter %in% c("Risk", "Risk_difference"), ]
    if (nrow(result) != 3L || any(!is.finite(as.matrix(result[c("Estimate", "Standard_error", "Lower", "Upper")]))) ||
        any(result$Upper < result$Lower)) stop("Invalid one-step estimates or confidence intervals.")
    data.frame(estimand = ifelse(result$Target_parameter == "Risk", as.character(result$Regime), "Risk_difference"),
               estimate = result$Estimate, se = result$Standard_error,
               lower = result$Lower, upper = result$Upper,
               warnings = paste(unique(fit$diagnostics$learner_warnings$warning), collapse = "\n"),
               error = NA_character_)
}

run_one_step_simulation <- function(reps = 500L, sample_sizes = c(1000L, 4000L),
                                    grid_sizes = 100L, tau = 1, seed = 20261203L,
                                    dropout = TRUE, progress = TRUE, max_visits = 4L, workers = 1L) {
    stopifnot(length(reps) == 1L, is.finite(reps), reps >= 1, reps == floor(reps),
              length(sample_sizes) > 0L, all(is.finite(sample_sizes)), all(sample_sizes >= 1),
              all(sample_sizes == floor(sample_sizes)), !anyDuplicated(sample_sizes),
              length(grid_sizes) > 0L, all(is.finite(grid_sizes)), all(grid_sizes >= 2),
              all(grid_sizes == floor(grid_sizes)), !anyDuplicated(grid_sizes),
              length(tau) == 1L, is.finite(tau), tau > 0,
              length(max_visits) == 1L, is.finite(max_visits), max_visits >= 1, max_visits == floor(max_visits),
              length(workers) == 1L, is.finite(workers), workers >= 1, workers == floor(workers))
    if (workers > 1L && .Platform$OS.type == "windows") stop("Parallel workers require Unix.")
    previous_threads <- data.table::setDTthreads(1L)
    on.exit(data.table::setDTthreads(previous_threads), add = TRUE)
    truth <- one_step_truth(tau, max_visits)
    design <- expand.grid(replication = seq_len(reps), n = sample_sizes)
    design$seed <- withr::with_seed(seed, sample.int(.Machine$integer.max, nrow(design)))
    grids <- c(NA_integer_, grid_sizes)
    run_replication <- function(i) {
        row <- design[i, ]
        cohort <- withr::with_seed(row$seed, simulate_one_step_cohort(row$n, tau, dropout, max_visits))
        W <- cohort$baseline$W
        cohort_summary <- cbind(row, observed_dropout_W0 = mean(cohort$terminal[W == 0] == "C"),
                                observed_dropout_W1 = mean(cohort$terminal[W == 1] == "C"),
                                observed_dropout = mean(cohort$terminal == "C"),
                                observed_competing = mean(cohort$terminal == "D"),
                                observed_mean_visits = mean(cohort$visit_count),
                                observed_multiple_visits = mean(cohort$visit_count >= 2L),
                                observed_max_visits = mean(cohort$visit_count == max_visits))
        x <- tryCatch(prepare_one_step_cohort(cohort, tau, max_visits), error = identity)
        fits <- lapply(grids, function(grid_size) {
            notes <- character()
            result <- tryCatch(withCallingHandlers({
                if (inherits(x, "error")) stop(x)
                fit_one_step_cohort(x, grid_size)
            }, warning = function(w) {
                notes <<- c(notes, conditionMessage(w))
                invokeRestart("muffleWarning")
            }), error = function(e) {
                data.frame(estimand = names(truth), estimate = NA_real_, se = NA_real_,
                           lower = NA_real_, upper = NA_real_, warnings = "", error = conditionMessage(e))
            })
            result$warnings <- vapply(result$warnings, function(w) {
                notes <- unique(c(notes, w))
                paste(notes[nzchar(notes)], collapse = "\n")
            }, character(1))
            data.frame(replication = row$replication, n = row$n, seed = row$seed, grid_size = grid_size,
                       method = if (is.na(grid_size)) "Conservative" else paste("Non-conservative", grid_size),
                       result, row.names = NULL)
        })
        if (progress && (row$replication %% 10L == 0L || row$replication == reps)) {
            message("n = ", row$n, ", finished replication ", row$replication, " of ", reps)
        }
        list(cohort = cohort_summary, estimates = data.table::rbindlist(fits))
    }

    indices <- seq_len(nrow(design))
    replications <- if (workers == 1L) lapply(indices, run_replication) else
        parallel::mclapply(indices, run_replication, mc.cores = workers, mc.set.seed = FALSE)
    if (!all(vapply(replications, is.list, logical(1)))) stop("At least one replication worker failed.")
    results <- data.table::rbindlist(lapply(replications, `[[`, "estimates"))
    results$truth <- unname(truth[results$estimand])
    results$covered <- with(results, lower <= truth & truth <= upper)
    results$width <- with(results, upper - lower)
    cohorts <- data.table::rbindlist(lapply(replications, `[[`, "cohort"))
    performance <- results[, {
        ok <- is.na(error)
        empirical_sd <- sd(estimate[ok])
        coverage <- mean(covered[ok])
        list(truth = truth[1L], completed = sum(ok), failed = sum(!ok), warned = sum(nzchar(warnings)),
             bias = mean(estimate[ok] - truth[ok]), bias_mcse = empirical_sd / sqrt(sum(ok)),
             empirical_sd = empirical_sd, mean_se = mean(se[ok]),
             se_ratio = mean(se[ok]) / empirical_sd,
             rmse = sqrt(mean((estimate[ok] - truth[ok])^2)),
             coverage = coverage, coverage_mcse = sqrt(coverage * (1 - coverage) / sum(ok)),
             mean_width = mean(width[ok]))
    }, by = .(n, method, estimand)]

    control <- results[method == "Conservative" & is.na(error),
                       .(n, replication, estimand, control_estimate = estimate,
                         control_width = width, control_covered = covered)]
    paired <- merge(results[method != "Conservative" & is.na(error)], control,
                    by = c("n", "replication", "estimand"))
    comparison <- paired[, .(pairs = .N, mean_estimate_change = mean(estimate - control_estimate),
                             mean_width_change = mean(width - control_width),
                             coverage_change = mean(covered - control_covered)),
                         by = .(n, method, estimand)]
    censoring <- data.frame(W = 0:1, dropout_hazard = if (dropout) dropout_rate(0:1) else 0,
                            survival_at_tau = if (dropout) exp(-tau * dropout_rate(0:1)) else 1)
    list(settings = list(reps = reps, sample_sizes = sample_sizes, grid_sizes = grid_sizes,
                         tau = tau, seed = seed, dropout = dropout, max_visits = max_visits,
                         learner = "learn_oipcw"),
         truth = truth, censoring = censoring, performance = performance,
         paired_comparison = comparison, replications = results, cohorts = cohorts)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) > 6L) stop("Expected at most six arguments. See the options at the top of this script.")
    input <- function(index, default) {
        if (length(args) < index) default else as.numeric(strsplit(args[index], ",", fixed = TRUE)[[1L]])
    }
    script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
    pkgload::load_all(file.path(dirname(script), ".."), export_all = FALSE, quiet = TRUE)
    study <- run_one_step_simulation(reps = input(1L, 500L), sample_sizes = input(2L, c(1000L, 4000L)),
                                    grid_sizes = input(3L, 100L), max_visits = input(5L, 4L),
                                    workers = input(6L, 1L))
    print(study$censoring, row.names = FALSE)
    print(study$cohorts[, lapply(.SD, mean, na.rm = TRUE), by = n, .SDcols = patterns("^observed_")], digits = 4)
    print(study$performance, digits = 4)
    print(study$paired_comparison, digits = 4)
    failures <- unique(study$replications$error[!is.na(study$replications$error)])
    if (length(failures)) message("Fit errors:\n", paste(failures, collapse = "\n"))
    if (length(args) >= 4L && nzchar(args[4L])) saveRDS(study, args[4L])
    if (any(study$performance$completed == 0L)) stop("At least one comparison has no successful fits.")
}
