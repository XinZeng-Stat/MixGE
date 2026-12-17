prepare_gmr_starts <- function(data, K, init = NULL,
                               init_method = "multi",
                               n_starts = 3) {

  if (!is.null(init)) {
    if (is.list(init) && is.null(init$phi) &&
        length(init) > 0 && !is.null(init[[1]]$phi)) {
      starts <- init
    } else {
      starts <- list(init)
    }
  } else if (init_method %in% c("multi", "multi_fast")) {
    starts <- init_gmr_multi_candidates(
      data = data, K = K,
      n_keep = max(1, n_starts),
      refine = (init_method == "multi")
    )
  } else {
    starts <- list(init_gmr(data, K, method = init_method))
  }

  if (length(starts) > n_starts) {
    starts <- starts[seq_len(n_starts)]
  }
  if (is.null(names(starts))) {
    names(starts) <- vapply(seq_along(starts), function(i) {
      nm <- attr(starts[[i]], "candidate_name")
      if (is.null(nm) || is.na(nm)) paste0("start", i) else nm
    }, character(1))
  }
  starts
}

tune_gmr_sgmcp <- function(data, K,
                           lambda1_set, lambda2_set = NULL,
                           metric = "ebic",
                           kappa = 3, rho = 1,
                           init = NULL,
                           init_method = "multi",
                           n_starts = 3,
                           n_em = 100, n_admm = 200,
                           tol_em = 1e-4, tol_admm = 1e-4,
                           penalty = "sgmcp",
                           verbose = FALSE) {

  metric <- tolower(metric)

  if (is.null(lambda2_set)) {
    lambda2_set <- lambda1_set
  }
  starts <- prepare_gmr_starts(data, K, init = init,
                              init_method = init_method,
                              n_starts = n_starts)

  n_l1 <- length(lambda1_set)
  n_l2 <- length(lambda2_set)

  best_model <- NULL
  best_val <- Inf
  grid <- matrix(NA, nrow = n_l1, ncol = n_l2,
                 dimnames = list(paste0("l1=", lambda1_set),
                                 paste0("l2=", lambda2_set)))
  start_grid <- matrix(NA_character_, nrow = n_l1, ncol = n_l2,
                       dimnames = dimnames(grid))

  if (verbose) {
    cat(sprintf("Starting grid search for %s with %d start(s) ...\n",
                penalty, length(starts)))
  }

  for (i in 1:n_l1) {
    for (j in 1:n_l2) {
      l1 <- lambda1_set[i]
      l2 <- lambda2_set[j]

      if (verbose) cat(sprintf("  l1=%.4f, l2=%.4f", l1, l2))

      lambda_best_fit <- NULL
      lambda_best_val <- Inf
      lambda_best_start <- NA_character_

      for (s_idx in seq_along(starts)) {
        start_name <- names(starts)[s_idx]
        fit <- tryCatch({
          fit_gmr_sgmcp(data = data, K = K,
                        lambda1 = l1, lambda2 = l2,
                        kappa = kappa, rho = rho,
                        init = starts[[s_idx]],
                        n_em = n_em, n_admm = n_admm,
                        tol_em = tol_em, tol_admm = tol_admm,
                        penalty = penalty,
                        verbose = FALSE)
        }, error = function(e) {
          if (verbose) cat(sprintf(" [%s ERROR: %s]", start_name, e$message))
          NULL
        })

        if (is.null(fit)) next

        cur_val <- fit[[metric]]
        if (is.null(cur_val) || is.na(cur_val) || !is.finite(cur_val)) {
          cur_val <- Inf
        }

        if (cur_val < lambda_best_val) {
          lambda_best_val <- cur_val
          lambda_best_fit <- fit
          lambda_best_start <- start_name
        }
      }

      if (is.null(lambda_best_fit)) {
        grid[i, j] <- NA
        if (verbose) cat(" -> all starts failed\n")
        next
      }

      lambda_best_fit$start_name <- lambda_best_start
      lambda_best_fit$n_starts <- length(starts)
      grid[i, j] <- lambda_best_val
      start_grid[i, j] <- lambda_best_start

      if (verbose) {
        cat(sprintf(" -> best %s=%.2f (start=%s)\n",
                    metric, lambda_best_val, lambda_best_start))
      }

      if (lambda_best_val < best_val) {
        best_val <- lambda_best_val
        best_model <- lambda_best_fit
        if (verbose) cat("    *** new best ***\n")
      }
    }
  }

  if (is.null(best_model)) {
    warning("Grid search failed to find any valid model")
  }

  list(best_model = best_model, grid = grid, start_grid = start_grid,
       starts = starts, best_val = best_val)
}

tune_gmr_with_K <- function(data, K_set = 2:4,
                            lambda1_set, lambda2_set = NULL,
                            metric = "ebic",
                            kappa = 3, rho = 1,
                            init_method = "multi",
                            n_starts = 3,
                            n_em = 100, n_admm = 200,
                            tol_em = 1e-4, tol_admm = 1e-4,
                            penalty = "sgmcp",
                            verbose = FALSE) {

  best_overall <- NULL
  best_overall_val <- Inf
  all_models <- list()

  for (K in K_set) {
    if (verbose) cat("\n--- Tuning for K =", K, "---\n")

    tune_res <- tune_gmr_sgmcp(
      data = data, K = K,
      lambda1_set = lambda1_set,
      lambda2_set = lambda2_set,
      metric = metric,
      kappa = kappa, rho = rho,
      init_method = init_method,
      n_starts = n_starts,
      n_em = n_em, n_admm = n_admm,
      tol_em = tol_em, tol_admm = tol_admm,
      penalty = penalty,
      verbose = verbose
    )

    all_models[[as.character(K)]] <- tune_res

    if (!is.null(tune_res$best_model) && tune_res$best_val < best_overall_val) {
      best_overall_val <- tune_res$best_val
      best_overall <- tune_res$best_model
      best_overall$K_selected <- K
      if (verbose) cat(sprintf("*** K=%d is new best with %s=%.2f ***\n",
                               K, metric, best_overall_val))
    }
  }

  list(best_model = best_overall, all_models = all_models,
       best_val = best_overall_val, K_selected = if (!is.null(best_overall)) best_overall$K_selected else NA)
}

tune_gmr_mcp <- function(data, K,
                         lambda1_set,
                         metric = "ebic",
                         kappa = 3, rho = 1,
                         init = NULL,
                         init_method = "multi",
                         n_starts = 3,
                         n_em = 100, n_admm = 200,
                         tol_em = 1e-4, tol_admm = 1e-4,
                         verbose = FALSE) {
  tune_gmr_sgmcp(data = data, K = K,
                 lambda1_set = lambda1_set,
                 lambda2_set = NA_real_,
                 metric = metric,
                 kappa = kappa, rho = rho,
                 init = init,
                 init_method = init_method,
                 n_starts = n_starts,
                 n_em = n_em, n_admm = n_admm,
                 tol_em = tol_em, tol_admm = tol_admm,
                 penalty = "mcp",
                 verbose = verbose)
}

tune_gmr_grmcp <- function(data, K,
                           lambda1_set,
                           metric = "ebic",
                           kappa = 3, rho = 1,
                           init = NULL,
                           init_method = "multi",
                           n_starts = 3,
                           n_em = 100, n_admm = 200,
                           tol_em = 1e-4, tol_admm = 1e-4,
                           verbose = FALSE) {
  tune_gmr_sgmcp(data = data, K = K,
                 lambda1_set = lambda1_set,
                 lambda2_set = NA_real_,
                 metric = metric,
                 kappa = kappa, rho = rho,
                 init = init,
                 init_method = init_method,
                 n_starts = n_starts,
                 n_em = n_em, n_admm = n_admm,
                 tol_em = tol_em, tol_admm = tol_admm,
                 penalty = "grmcp",
                 verbose = verbose)
}
