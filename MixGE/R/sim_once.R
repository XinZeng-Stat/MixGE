sim_once <- function(seed, n, p, q, K, pi_vec, cor_type, rho,
                     sigma_vec, n_main, n_interactions, signal,
                     lambda1_set, lambda2_set, metric = "ebic",
                     init_method = "multi",
                     do_tune_K = FALSE, K_candidates = 2:4,
                     run_oracle = TRUE,
                     run_true_init = FALSE,
                     verbose = FALSE) {

  data <- dgp_gmr(
    n_ = n, p = p, q = q, K = K,
    mixture_props = pi_vec,
    cor_type = cor_type, rho = rho,
    signal = signal,
    n_main = n_main, n_interactions = n_interactions,
    mu0 = 0,
    sigma_k = sigma_vec,
    n_val = 0, n_tes = 200,
    seed = seed
  )

  truth <- list(
    phi_true = data$phi1_all,
    sigma_true = data$sigma,
    prob_true = data$prob,
    comp_true = data$comp
  )

  truth_bounds <- compute_truth_bounds(data)
  for (nm in names(truth_bounds)) truth[[nm]] <- truth_bounds[[nm]]

  n_multi_starts <- 3
  if (init_method %in% c("multi", "multi_fast")) {
    init_start <- init_gmr_multi_candidates(
      data, K, n_keep = n_multi_starts,
      refine = (init_method == "multi")
    )
    if (verbose) {
      cat("  Multi-start candidates:",
          paste(attr(init_start, "selected_names"), collapse = ", "), "\n")
    }
  } else {
    init_start <- init_gmr(data, K, method = init_method)
    n_multi_starts <- 1
  }

  n_em_inner <- if (p <= 100) 80 else if (p <= 400) 60 else 50
  n_admm_inner <- if (p <= 100) 150 else if (p <= 400) 120 else 100

  metrics_cols <- c("method", "ARI", "RMSE_PHI", "RMSE_SIGMA", "RMSE_PROB",
                    "TP", "FP", "TPR", "FPR", "FNR",
                    "TP_main", "FP_main", "TP_inter", "FP_inter",
                    "RMSE_Y",
                    "lambda1", "lambda2", "K_hat", "bic", "ebic", "icl")
  results_list <- list()

  collect_result <- function(fit, method_name, K_hat = K) {
    eval <- evaluate_result(fit, data, truth, align = TRUE)
    c(
      method = method_name,
      ARI = eval$ARI,
      RMSE_PHI = eval$RMSE_PHI,
      RMSE_SIGMA = eval$RMSE_SIGMA,
      RMSE_PROB = eval$RMSE_PROB,
      TP = eval$TP, FP = eval$FP,
      TPR = eval$TPR, FPR = eval$FPR, FNR = eval$FNR,
      TP_main = eval$TP_main, FP_main = eval$FP_main,
      TP_inter = eval$TP_inter, FP_inter = eval$FP_inter,
      RMSE_Y = if (!is.null(fit$RMSE_Y)) fit$RMSE_Y else calc_rmse_y(fit, data),
      lambda1 = if (!is.null(fit$lambda1)) fit$lambda1 else NA,
      lambda2 = if (!is.null(fit$lambda2)) fit$lambda2 else NA,
      K_hat = K_hat,
      bic = if (!is.null(fit$bic)) fit$bic else NA,
      ebic = if (!is.null(fit$ebic)) fit$ebic else NA,
      icl = if (!is.null(fit$icl)) fit$icl else NA
    )
  }

  collect_homogeneous <- function(fit, method_name) {
    eval <- evaluate_homogeneous(fit, data, truth)
    c(
      method = method_name,
      ARI = eval$ARI,
      RMSE_PHI = eval$RMSE_PHI,
      RMSE_SIGMA = eval$RMSE_SIGMA,
      RMSE_PROB = eval$RMSE_PROB,
      TP = eval$TP, FP = eval$FP,
      TPR = eval$TPR, FPR = eval$FPR, FNR = eval$FNR,
      TP_main = eval$TP_main, FP_main = eval$FP_main,
      TP_inter = eval$TP_inter, FP_inter = eval$FP_inter,
      RMSE_Y = calc_rmse_y(fit, data),
      lambda1 = eval$lambda1,
      lambda2 = NA,
      K_hat = 1L,
      bic = NA, ebic = NA, icl = NA
    )
  }

  if (!do_tune_K) {
    if (verbose) cat("  Tuning gmr_sgmcp...\n")
    tune_sgmcp <- tune_gmr_sgmcp(
      data = data, K = K,
      lambda1_set = lambda1_set,
      lambda2_set = lambda2_set,
      metric = metric,
      init = init_start,
      n_starts = n_multi_starts,
      n_em = n_em_inner, n_admm = n_admm_inner,
      penalty = "sgmcp",
      verbose = verbose
    )
    if (!is.null(tune_sgmcp$best_model)) {
      results_list[["gmr_sgmcp"]] <- collect_result(tune_sgmcp$best_model, "gmr_sgmcp")
    }

    if (run_true_init) {
      if (verbose) cat("  Tuning gmr_sgmcp with true-class init...\n")
      init_true <- init_gmr(data, K, method = "true_class")
      tune_sgmcp_true <- tune_gmr_sgmcp(
        data = data, K = K,
        lambda1_set = lambda1_set,
        lambda2_set = lambda2_set,
        metric = metric,
        init = init_true,
        n_starts = 1,
        n_em = n_em_inner, n_admm = n_admm_inner,
        penalty = "sgmcp",
        verbose = verbose
      )
      if (!is.null(tune_sgmcp_true$best_model)) {
        results_list[["gmr_sgmcp_true_init"]] <-
          collect_result(tune_sgmcp_true$best_model, "gmr_sgmcp_true_init")
      }

      if (verbose) cat("  Tuning gmr_sgmcp with true-parameter init...\n")
      init_true_param <- init_gmr(data, K, method = "true_param")
      tune_sgmcp_true_param <- tune_gmr_sgmcp(
        data = data, K = K,
        lambda1_set = lambda1_set,
        lambda2_set = lambda2_set,
        metric = metric,
        init = init_true_param,
        n_starts = 1,
        n_em = n_em_inner, n_admm = n_admm_inner,
        penalty = "sgmcp",
        verbose = verbose
      )
      if (!is.null(tune_sgmcp_true_param$best_model)) {
        results_list[["gmr_sgmcp_true_param_init"]] <-
          collect_result(tune_sgmcp_true_param$best_model,
                         "gmr_sgmcp_true_param_init")
      }
    }

    if (verbose) cat("  Tuning gmr_grmcp...\n")
    tune_grmcp <- tune_gmr_grmcp(
      data = data, K = K,
      lambda1_set = lambda1_set,
      metric = metric,
      init = init_start,
      n_starts = n_multi_starts,
      n_em = n_em_inner, n_admm = n_admm_inner,
      verbose = verbose
    )
    if (!is.null(tune_grmcp$best_model)) {
      results_list[["gmr_grmcp"]] <- collect_result(tune_grmcp$best_model, "gmr_grmcp")
    }

    if (verbose) cat("  Tuning gmr_mcp...\n")
    tune_mcp <- tune_gmr_mcp(
      data = data, K = K,
      lambda1_set = lambda1_set,
      metric = metric,
      init = init_start,
      n_starts = n_multi_starts,
      n_em = n_em_inner, n_admm = n_admm_inner,
      verbose = verbose
    )
    if (!is.null(tune_mcp$best_model)) {
      results_list[["gmr_mcp"]] <- collect_result(tune_mcp$best_model, "gmr_mcp")
    }
  } else {
    if (verbose) cat("  Tuning gmr_sgmcp with K selection...\n")
    tune_K <- tune_gmr_with_K(
      data = data, K_set = K_candidates,
      lambda1_set = lambda1_set,
      lambda2_set = lambda2_set,
      metric = metric,
      init_method = init_method,
      n_starts = n_multi_starts,
      n_em = n_em_inner, n_admm = n_admm_inner,
      penalty = "sgmcp",
      verbose = verbose
    )
    if (!is.null(tune_K$best_model)) {
      K_sel <- tune_K$K_selected
      results_list[["gmr_sgmcp"]] <- collect_result(tune_K$best_model, "gmr_sgmcp", K_hat = K_sel)
    }
  }

  if (verbose) cat("  Fitting k-means based methods...\n")
  km_mcp <- tryCatch({
    fit_kmeans_mcp(data, K, metric = metric)
  }, error = function(e) NULL)
  if (!is.null(km_mcp)) {
    km_mcp$tau <- matrix(0, n, K)
    for (i in 1:n) km_mcp$tau[i, km_mcp$member[i]] <- 1
    results_list[["kmeans_mcp"]] <- collect_result(km_mcp, "kmeans_mcp")
  }

  km_grmcp <- tryCatch({
    fit_kmeans_grmcp(data, K, metric = metric)
  }, error = function(e) NULL)
  if (!is.null(km_grmcp)) {
    km_grmcp$tau <- matrix(0, n, K)
    for (i in 1:n) km_grmcp$tau[i, km_grmcp$member[i]] <- 1
    results_list[["kmeans_grmcp"]] <- collect_result(km_grmcp, "kmeans_grmcp")
  }

  km_sgmcp <- tryCatch({
    fit_kmeans_sgmcp(data, K, metric = metric)
  }, error = function(e) NULL)
  if (!is.null(km_sgmcp)) {
    km_sgmcp$tau <- matrix(0, n, K)
    for (i in 1:n) km_sgmcp$tau[i, km_sgmcp$member[i]] <- 1
    results_list[["kmeans_sgmcp"]] <- collect_result(km_sgmcp, "kmeans_sgmcp")
  }

  if (verbose) cat("  Fitting homogeneous methods...\n")
  hom_mcp <- fit_homogeneous(data, penalty = "MCP", metric = metric,
                             lambda1_set = lambda1_set)
  if (!is.null(hom_mcp$phi)) {
    results_list[["mcp"]] <- collect_homogeneous(hom_mcp, "mcp")
  }

  hom_grmcp <- fit_homogeneous(data, penalty = "grMCP", metric = metric,
                               lambda1_set = lambda1_set)
  if (!is.null(hom_grmcp$phi)) {
    results_list[["grmcp"]] <- collect_homogeneous(hom_grmcp, "grmcp")
  }

  hom_sgmcp <- fit_homogeneous(data, penalty = "sgmcp", metric = metric,
                               lambda1_set = lambda1_set,
                               lambda2_set = lambda2_set)
  if (!is.null(hom_sgmcp$phi)) {
    results_list[["sgmcp"]] <- collect_homogeneous(hom_sgmcp, "sgmcp")
  }

  if (run_oracle) {
    oracle_class <- fit_oracle(data, use_true_support = FALSE)
    oracle_class$tau <- matrix(0, n, K)
    for (i in 1:n) oracle_class$tau[i, oracle_class$member[i]] <- 1
    results_list[["oracle_class"]] <- collect_result(oracle_class, "oracle_class")

    oracle_support <- fit_oracle(data, use_true_support = TRUE)
    oracle_support$tau <- matrix(0, n, K)
    for (i in 1:n) oracle_support$tau[i, oracle_support$member[i]] <- 1
    results_list[["oracle_class_support"]] <-
      collect_result(oracle_support, "oracle_class_support")
  }

  result_df <- do.call(rbind, results_list)
  rownames(result_df) <- NULL
  result_df <- as.data.frame(result_df, stringsAsFactors = FALSE)
  for (col in setdiff(names(result_df), "method")) {
    result_df[[col]] <- as.numeric(result_df[[col]])
  }

  result_df$seed <- seed
  result_df
}
