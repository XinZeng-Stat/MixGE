get_project_root <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg)) {
    return(dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = TRUE))))
  }

  wd <- normalizePath(getwd())
  if (file.exists(file.path(wd, "sim_scheme.csv"))) dirname(wd) else wd
}

as_logical_arg <- function(x) {
  if (is.logical(x)) return(isTRUE(x))
  tolower(as.character(x)) %in% c("1", "true", "t", "yes", "y")
}

fit_with_warning_log <- function(expr, log_file) {
  withCallingHandlers(expr, warning = function(w) {
    cat("Warning: ", conditionMessage(w), "\n", sep = "", file = log_file, append = TRUE)
    invokeRestart("muffleWarning")
  })
}

PROJECT_ROOT <- get_project_root()

source(file.path(PROJECT_ROOT, "R", "00_utils.R"))
source(file.path(PROJECT_ROOT, "R", "01_design.R"))
source(file.path(PROJECT_ROOT, "R", "02_dgp.R"))
source(file.path(PROJECT_ROOT, "R", "03_penalty.R"))
source(file.path(PROJECT_ROOT, "R", "04_fit_em_admm.R"))
source(file.path(PROJECT_ROOT, "R", "05_fit_baselines.R"))
source(file.path(PROJECT_ROOT, "R", "06_tuning.R"))
source(file.path(PROJECT_ROOT, "R", "07_metrics.R"))
source(file.path(PROJECT_ROOT, "R", "sim_once.R"))

args <- commandArgs(trailingOnly = TRUE)

sim_row <- if (length(args) >= 1) as.integer(args[1]) else 1
n_reps <- if (length(args) >= 2) as.integer(args[2]) else 100
n_cores <- if (length(args) >= 3) as.integer(args[3]) else 1
lambda1_max_arg <- if (length(args) >= 4) as.numeric(args[4]) else NA_real_
init_method <- if (length(args) >= 5) args[5] else "multi"
run_oracle <- if (length(args) >= 6) as_logical_arg(args[6]) else TRUE
run_true_init <- if (length(args) >= 7) as_logical_arg(args[7]) else FALSE

scheme <- read.csv(file.path(PROJECT_ROOT, "R", "sim_scheme.csv"), encoding = "UTF-8")

if (sim_row > nrow(scheme)) {
  stop(sprintf("sim_row %d exceeds number of rows in scheme (%d)", sim_row, nrow(scheme)))
}

row <- scheme[sim_row, ]

pi_vec <- c(row$pi1, row$pi2)
sigma_vec <- c(row$sigma1, row$sigma2)

lambda1_min <- 0.01
lambda1_max <- if (row$p <= 100) 0.15 else if (row$p <= 400) 0.10 else 0.06
if (is.finite(lambda1_max_arg)) {
  lambda1_max <- lambda1_max_arg
}
lambda1_set <- seq_log(lambda1_min, lambda1_max, length.out = 6)
lambda2_set <- seq_log(lambda1_min, lambda1_max, length.out = 4)

do_tune_K <- (row$scenario == 5)

set.seed(as.integer(row$sim_id))
seeds <- sample.int(1e6, n_reps)

log_dir <- file.path(PROJECT_ROOT, "results", "simulation", "logs")
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
progress_file <- file.path(log_dir,
                           sprintf("sim%d_p%d_progress.log", row$sim_id, row$p))
run_id <- format(Sys.time(), "%Y%m%d_%H%M%S")
partial_dir <- file.path(PROJECT_ROOT, "results", "simulation", "partial",
                         sprintf("sim%d_p%d_%s", row$sim_id, row$p, run_id))
dir.create(partial_dir, showWarnings = FALSE, recursive = TRUE)
cat(sprintf("[%s] start simulation %d, n_reps=%d, n_cores=%d\n",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
            row$sim_id, n_reps, n_cores),
    file = progress_file)
cat(sprintf("[%s] partial results dir: %s\n",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"), partial_dir),
    file = progress_file, append = TRUE)

if (n_cores > 1) {
  cl <- parallel::makeCluster(n_cores)
  doParallel::registerDoParallel(cl)
  `%dopar%` <- foreach::`%dopar%`

  jobs <- foreach::foreach(rep_idx = seq_along(seeds), .combine = rbind,
                         .packages = c("MASS", "Matrix", "ncvreg", "grpreg",
                                       "mclust", "cluster", "gtools"),
                         .export = c("sim_once",
                                     "fit_gmr_sgmcp", "fit_gmr_mcp", "fit_gmr_grmcp",
                                     "fit_homogeneous", "fit_kmeans_mcp",
                                     "fit_kmeans_grmcp", "fit_kmeans_sgmcp",
                                     "fit_kmeans_penalized",
                                     "calc_ebic_from_bic", "select_lambda_index",
                                     "fit_oracle", "fit_init_regression",
                                     "refine_gmr_init",
                                     "init_gmr", "init_gmr_from_member",
                                     "init_gmr_kmeans", "init_gmr_kmeans_ypc",
                                     "init_gmr_kmeans_yApc",
                                     "init_gmr_yApc_split",
                                     "init_gmr_yApc_split_candidates",
                                     "init_gmr_quantile", "init_gmr_random",
                                     "init_gmr_true_class", "init_gmr_true_param",
                                     "init_gmr_multi", "init_gmr_multi_candidates",
                                     "init_loglik",
                                     "evaluate_result", "evaluate_homogeneous",
                                     "calc_rmse_y",
                                     "compute_truth_bounds", "align_labels",
                                     "solve_phi_admm", "update_D_sgmcp",
                                     "update_D_group", "mcp", "scad", "St",
                                     "mcp.d", "mcp.d.pos", "scad.d", "scad.d.pos",
                                     "log_sum_exp", "log_sum_exp_mat", "seq_log",
                                     "format_metric_output",
                                     "prepare_gmr_starts",
                                     "tune_gmr_sgmcp", "tune_gmr_mcp", "tune_gmr_grmcp",
                                     "tune_gmr_with_K", "dgp_gmr"))
  results_all <- fit_with_warning_log(jobs %dopar% {
    s <- seeds[rep_idx]
    tic <- proc.time()[3]
    start_line <- sprintf("[%s] pid=%d start replicate %d/%d seed=%d\n",
                          format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                          Sys.getpid(), rep_idx, n_reps, s)
    cat(start_line, file = progress_file, append = TRUE)

    res <- fit_with_warning_log(sim_once(seed = s,
                    n = row$n, p = row$p, q = row$q, K = row$K,
                    pi_vec = pi_vec,
                    cor_type = row$cor_type, rho = row$rho,
                    sigma_vec = sigma_vec,
                    n_main = row$n_main, n_interactions = row$n_interactions,
                    signal = row$signal,
                    lambda1_set = lambda1_set,
                    lambda2_set = lambda2_set,
                    metric = "ebic",
                    init_method = init_method,
                    do_tune_K = do_tune_K,
                    run_oracle = run_oracle,
                    run_true_init = run_true_init), progress_file)

    partial_base <- file.path(partial_dir, sprintf("rep%03d_seed%d", rep_idx, s))
    saveRDS(res, paste0(partial_base, ".rds"))
    write.csv(format_metric_output(res), paste0(partial_base, ".csv"),
              row.names = FALSE)

    elapsed_min <- (proc.time()[3] - tic) / 60
    done_line <- sprintf("[%s] pid=%d done replicate %d/%d seed=%d elapsed=%.2f min\n",
                         format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                         Sys.getpid(), rep_idx, n_reps, s, elapsed_min)
    cat(done_line, file = progress_file, append = TRUE)
    res
  }, progress_file)

  parallel::stopCluster(cl)
} else {
  results_all <- NULL
  for (rep_idx in seq_along(seeds)) {
    s <- seeds[rep_idx]
    tic <- proc.time()[3]
    cat(sprintf("[%s] start replicate %d/%d seed=%d\n",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                rep_idx, n_reps, s),
        file = progress_file, append = TRUE)
    res <- fit_with_warning_log(sim_once(seed = s,
                    n = row$n, p = row$p, q = row$q, K = row$K,
                    pi_vec = pi_vec,
                    cor_type = row$cor_type, rho = row$rho,
                    sigma_vec = sigma_vec,
                    n_main = row$n_main, n_interactions = row$n_interactions,
                    signal = row$signal,
                    lambda1_set = lambda1_set,
                    lambda2_set = lambda2_set,
                    metric = "ebic",
                    init_method = init_method,
                    do_tune_K = do_tune_K,
                    run_oracle = run_oracle,
                    run_true_init = run_true_init), progress_file)
    partial_base <- file.path(partial_dir, sprintf("rep%03d_seed%d", rep_idx, s))
    saveRDS(res, paste0(partial_base, ".rds"))
    write.csv(format_metric_output(res), paste0(partial_base, ".csv"),
              row.names = FALSE)
    elapsed_min <- (proc.time()[3] - tic) / 60
    cat(sprintf("[%s] done replicate %d/%d seed=%d elapsed=%.2f min\n",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                rep_idx, n_reps, s, elapsed_min),
        file = progress_file, append = TRUE)
    results_all <- rbind(results_all, res)
  }
}

result_dir <- file.path(PROJECT_ROOT, "results", "simulation", "runs")
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)

outfile <- file.path(result_dir,
                     sprintf("sim%d_p%d_results.csv", row$sim_id, row$p))
write.csv(format_metric_output(results_all), file = outfile, row.names = FALSE)

message("Results saved to ", outfile)
