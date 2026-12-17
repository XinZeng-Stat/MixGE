rmse <- function(estimate, truth) sqrt(mean((estimate - truth)^2))

adjusted_rand <- function(estimate, truth) {
  pair_count <- function(x) sum(x * (x - 1) / 2)
  counts <- table(estimate, truth)
  row_pairs <- pair_count(rowSums(counts))
  col_pairs <- pair_count(colSums(counts))
  observed <- pair_count(counts)
  all_pairs <- pair_count(length(truth))
  if (all_pairs == 0) return(1)
  expected <- row_pairs * col_pairs / all_pairs
  denominator <- (row_pairs + col_pairs) / 2 - expected
  if (abs(denominator) < 1e-12) return(as.numeric(observed == row_pairs && observed == col_pairs))
  (observed - expected) / denominator
}

# Align the fitted component labels before scoring coefficient recovery.
align_two_groups <- function(fit, sim) {
  identity <- c(1L, 2L)
  swap <- c(2L, 1L)
  same <- fit$cluster == sim$train$z
  if (sum(same) > sum(!same)) return(identity)
  if (sum(same) < sum(!same)) return(swap)
  if (rmse(fit$phi, sim$truth$phi) <= rmse(fit$phi[, swap], sim$truth$phi)) identity else swap
}

selection_measures <- function(phi_hat, phi_true, layout, tolerance) {
  selected <- abs(phi_hat) > tolerance
  active <- phi_true != 0
  counts <- function(rows, group) {
    c(TP = sum(selected[rows, group] & active[rows, group]),
      FP = sum(selected[rows, group] & !active[rows, group]))
  }

  per_group <- numeric()
  for (k in seq_len(ncol(active))) {
    pair <- c(counts(layout$main, k), counts(layout$interaction, k))
    names(pair) <- paste0(c("M_TP_", "M_FP_", "I_TP_", "I_FP_"), k)
    per_group <- c(per_group, pair)
  }
  G <- layout$gene
  true_positive <- sum(selected[G, ] & active[G, ])
  false_positive <- sum(selected[G, ] & !active[G, ])
  positive <- sum(active[G, ])
  negative <- length(active[G, ]) - positive
  c(per_group,
    TPR = if (positive > 0) true_positive / positive else NA_real_,
    FPR = if (negative > 0) false_positive / negative else NA_real_)
}

measure_fit <- function(fit, sim, selection_tol, prediction = "marginal") {
  prediction <- match.arg(prediction, c("marginal", "given_z"))
  K_true <- ncol(sim$truth$phi)
  homogeneous <- length(fit$pi) == 1L
  if (homogeneous) {
    phi <- fit$phi[, rep(1L, K_true), drop = FALSE]
    sigma <- rep(fit$sigma, K_true)
    rmse_pi <- NA_real_
    ari <- NA_real_
  } else {
    order <- align_two_groups(fit, sim)
    phi <- fit$phi[, order, drop = FALSE]
    sigma <- fit$sigma[order]
    rmse_pi <- rmse(fit$pi[order], sim$truth$pi)
    ari <- adjusted_rand(fit$cluster, sim$train$z)
  }
  if (prediction == "marginal") {
    predicted_y <- as.vector(sim$test$A %*% (fit$phi %*% fit$pi))
  } else {
    means <- sim$test$A %*% phi
    predicted_y <- means[cbind(seq_along(sim$test$z), sim$test$z)]
  }

  c(selection_measures(phi, sim$truth$phi, sim$train$layout, selection_tol),
    RMSE_phi = rmse(phi, sim$truth$phi),
    RMSE_pi = rmse_pi,
    RMSE_sigma = rmse(sigma, sim$truth$sigma),
    ARI = ari,
    RMSE_Y = rmse(predicted_y, sim$test$y))
}

measure_k_selection <- function(best_by_K, true_K) {
  do.call(rbind, lapply(c("AIC", "BIC", "ICL"), function(criterion) {
    winner <- which.min(best_by_K[[criterion]])
    selected <- best_by_K$K[winner]
    data.frame(criterion = criterion, selected_K = selected, true_K = true_K,
               correct = selected == true_K)
  }))
}

summarize_metrics <- function(metrics) {
  columns <- setdiff(names(metrics), c("scenario", "replicate", "data_seed", "method",
                                       "converged", "prediction"))
  groups <- split(metrics, list(metrics$scenario, metrics$method), drop = TRUE)
  do.call(rbind, lapply(groups, function(group) {
    result <- lapply(group[columns], function(value) {
      observed <- value[!is.na(value)]
      data.frame(mean = if (length(observed)) mean(observed) else NA_real_,
                 sd = if (length(observed) > 1L) sd(observed) else NA_real_,
                 n_valid = length(observed), n_fit = nrow(group),
                 n_converged = sum(group$converged))
    })
    data.frame(scenario = group$scenario[1L], method = group$method[1L],
               prediction = group$prediction[1L], measure = columns,
               do.call(rbind, result), row.names = NULL)
  }))
}

summarize_k_selection <- function(selection) {
  groups <- split(selection, list(selection$scenario, selection$criterion), drop = TRUE)
  do.call(rbind, lapply(groups, function(group) {
    data.frame(scenario = group$scenario[1L], criterion = group$criterion[1L],
               true_K = group$true_K[1L], correct_n = sum(group$correct),
               n_valid = nrow(group), correct_rate = mean(group$correct))
  }))
}
