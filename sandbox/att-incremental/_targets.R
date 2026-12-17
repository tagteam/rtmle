library(targets)

# Run from sandbox/att-incremental.
tar_source("simulation.R")
tar_source("dual.R")
rtmle_path <- normalizePath("../..", mustWork = TRUE)
load_local_rtmle(rtmle_path)

workers <- 8L
tar_option_set(
    seed = 20261214L,
    controller = crew::crew_controller_local(workers = workers),
    deployment = "main"
)

# Study settings
n <- 1000
repetitions <- 2000
n_truth <- 2000000

list(
    tar_target(rtmle_source, c("../../DESCRIPTION", "../../NAMESPACE",
                               list.files("../../R", pattern = "[.]R$", full.names = TRUE)),
               format = "file"),
    tar_target(policy, list(delta = 0.5, reduction = 0.2)),
    tar_target(dual_policy, c(SGLT2 = 0.20, DPP4 = 0.20)),
    tar_target(rep_id, seq_len(repetitions)),

    tarchetypes::tar_map(
        values = data.frame(setting = c("original", "normal"), suffix = c("", "_normal")),
        names = suffix, delimiter = "",
        tar_target(dgm, function(n, ...) data_generating_mechanism(n, setting, ...)),
        # The reference population is independent of all estimation samples.
        tar_target(truth_population, draw_population(n_truth, setting)),
        tar_target(outcome_risk_among_initiators_truth, true_initiator_risks(truth_population, dgm)),
        tar_target(baseline_truth, true_incremental(truth_population, dgm, policy, TRUE)),
        tar_target(followup_truth, true_incremental(truth_population, dgm, policy, FALSE)),

        tar_target(dual_truth, true_dual(truth_population, dgm, dual_policy)),

        # The single-treatment analyses share a cohort. The dual cohort has its own treatment law.
        tar_target(cohort, list(rep_id = rep_id, data = dgm(n)),
                   pattern = map(rep_id), iteration = "list"),
        tar_target(dual_cohort, list(rep_id = rep_id, data = dgm(n, dual = TRUE)),
                   pattern = map(rep_id), iteration = "list"),
        tar_target(dual_fit, {
            rtmle_source
            load_local_rtmle(rtmle_path, compile = FALSE)
            data.table::setDTthreads(1L)
            fit_dual(dual_cohort, dual_policy)
        }, pattern = map(dual_cohort), deployment = "worker"),
        tar_target(outcome_risk_among_initiators_fit, {
            rtmle_source
            load_local_rtmle(rtmle_path, compile = FALSE)
            data.table::setDTthreads(1L)
            fit_replicate(cohort, "outcome_risk_among_initiators")
        }, pattern = map(cohort), deployment = "worker"),
        tar_target(baseline_fit, {
            rtmle_source
            load_local_rtmle(rtmle_path, compile = FALSE)
            data.table::setDTthreads(1L)
            fit_replicate(cohort, "baseline", policy)
        }, pattern = map(cohort), deployment = "worker"),
        tar_target(followup_fit, {
            rtmle_source
            load_local_rtmle(rtmle_path, compile = FALSE)
            data.table::setDTthreads(1L)
            fit_replicate(cohort, "followup", policy)
        }, pattern = map(cohort), deployment = "worker"),

        tar_target(dual_summary, performance(dual_fit, dual_truth)),
        tar_target(dual_boxplots, plot_estimates(dual_fit, dual_truth, "Calibrated SGLT2 versus DPP4")),
        tar_target(outcome_risk_among_initiators_summary,
                   performance(outcome_risk_among_initiators_fit, outcome_risk_among_initiators_truth)),
        tar_target(baseline_summary, performance(baseline_fit, baseline_truth)),
        tar_target(followup_summary, performance(followup_fit, followup_truth)),
        tar_target(outcome_risk_among_initiators_boxplots,
                   plot_estimates(outcome_risk_among_initiators_fit, outcome_risk_among_initiators_truth,
                                  "Outcome risks among initiators")),
        tar_target(baseline_boxplots,
                   plot_estimates(baseline_fit, baseline_truth, "Incremental intervention including baseline")),
        tar_target(followup_boxplots,
                   plot_estimates(followup_fit, followup_truth, "Incremental intervention at follow-up only")),
        tar_target(setting_results, data.frame(covariates = setting,
            rbind(outcome_risk_among_initiators_summary, baseline_summary, followup_summary, dual_summary)))
    ),
    tar_target(results, rbind(setting_results, setting_results_normal)),
    tar_target(results_csv, {
        output <- data.frame(n, repetitions, n_truth, results)
        write.csv(output, "results.csv", row.names = FALSE)
        "results.csv"
    }, format = "file")
)
