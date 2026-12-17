evaluate_result <- function(fit, data, truth, align = TRUE) {
  K <- data$K
  p <- data$p
  q <- data$q
  P_tot <- data$P_tot
  idx_main <- data$idx_main
  idx_gene_main <- data$idx_gene_main
  idx_interact <- data$idx_interact
  idx_env <- data$idx_env

  phi_est <- fit$phi
  sigma_est <- fit$sigma
  prob_est <- fit$prob
  member_est <- fit$member
  tau_est <- fit$tau

  phi_est[!is.finite(phi_est)] <- 0
  sigma_est[!is.finite(sigma_est) | sigma_est <= 0] <- 1e-3
  prob_est[!is.finite(prob_est) | prob_est < 0] <- 0
  if (sum(prob_est) > 0) prob_est <- prob_est / sum(prob_est)

  phi_true <- truth$phi_true
  sigma_true <- truth$sigma_true
  prob_true <- truth$prob_true
  comp_true <- truth$comp_true

  K_est <- nrow(phi_est)
  if (K_est != K) {
    ari <- if (!is.null(comp_true)) mclust::adjustedRandIndex(comp_true, member_est) else NA
    return(list(
      ARI = ari,
      RMSE_PHI = NA,
      RMSE_SIGMA = NA,
      RMSE_PROB = NA,
      TP = NA, FP = NA, FN = NA, TN = NA,
      TPR = NA, FPR = NA, FNR = NA,
      TP_main = NA, FP_main = NA,
      TP_inter = NA, FP_inter = NA,
      RMSE_Y = NA,
      lambda1 = fit$lambda1,
      lambda2 = fit$lambda2,
      K = K_est
    ))
  }

  if (isTRUE(align) && K > 1) {
    aligned <- align_labels(phi_est, sigma_est, prob_est, member_est,
                            phi_true, K)
    phi_est <- aligned$phi
    sigma_est <- aligned$sigma
    prob_est <- aligned$prob
    member_est <- aligned$member
    if (!is.null(tau_est)) {
      tau_est <- tau_est[, aligned$perm, drop = FALSE]
    }
  }

  ari <- if (!is.null(comp_true)) mclust::adjustedRandIndex(comp_true, member_est) else NA

  rmse_phi <- sqrt(mean((phi_est - phi_true)^2))
  rmse_sigma <- sqrt(mean((sigma_est - sigma_true)^2))
  rmse_prob <- sqrt(mean((prob_est - prob_true)^2))

  Y <- data$Y
  A <- data$A
  n <- length(Y)

  if (is.null(tau_est)) {
    tau_est <- matrix(0, nrow = n, ncol = K)
    for (i in 1:n) tau_est[i, member_est[i]] <- 1
  }
  Y_pred_train <- rowSums(A %*% t(phi_est) * tau_est)
  RMSE_Y <- sqrt(mean((Y - Y_pred_train)^2))

  tp_main <- fp_main <- tp_inter <- fp_inter <- tp_total <- fp_total <- 0
  fn_total <- tn_total <- 0

  for (k in 1:K) {
    pred_bool <- abs(phi_est[k, idx_main]) > 1e-6
    true_bool <- abs(phi_true[k, idx_main]) > 0

    tp_total <- tp_total + sum(pred_bool & true_bool)
    fp_total <- fp_total + sum(pred_bool & !true_bool)
    fn_total <- fn_total + sum(!pred_bool & true_bool)
    tn_total <- tn_total + sum(!pred_bool & !true_bool)

    pred_main <- abs(phi_est[k, idx_gene_main]) > 1e-6
    true_main <- abs(phi_true[k, idx_gene_main]) > 0
    tp_main <- tp_main + sum(pred_main & true_main)
    fp_main <- fp_main + sum(pred_main & !true_main)

    pred_inter <- abs(phi_est[k, idx_interact]) > 1e-6
    true_inter <- abs(phi_true[k, idx_interact]) > 0
    tp_inter <- tp_inter + sum(pred_inter & true_inter)
    fp_inter <- fp_inter + sum(pred_inter & !true_inter)
  }

  eps <- 1e-10
  tpr <- tp_total / (tp_total + fn_total + eps)
  fpr <- fp_total / (fp_total + tn_total + eps)
  fnr <- fn_total / (tp_total + fn_total + eps)

  tpr_main <- if (!is.null(truth$tp_main_max)) tp_main / max(truth$tp_main_max, eps) else NA
  fpr_main <- if (!is.null(truth$fp_main_max)) fp_main / max(truth$fp_main_max, eps) else NA

  list(
    ARI = ari,
    RMSE_PHI = rmse_phi,
    RMSE_SIGMA = rmse_sigma,
    RMSE_PROB = rmse_prob,
    TP = tp_total, FP = fp_total, FN = fn_total, TN = tn_total,
    TPR = tpr, FPR = fpr, FNR = fnr,
    TP_main = tp_main, FP_main = fp_main,
    TP_inter = tp_inter, FP_inter = fp_inter,
    RMSE_Y = RMSE_Y,
    lambda1 = fit$lambda1,
    lambda2 = fit$lambda2,
    K = K
  )
}

calc_rmse_y <- function(fit, data) {
  if (is.null(data$Y_tes) || is.null(data$A_tes) || is.null(fit$phi)) {
    return(NA_real_)
  }

  phi <- fit$phi
  phi[!is.finite(phi)] <- 0

  if (is.matrix(phi)) {
    prob <- fit$prob
    if (is.null(prob)) {
      prob <- rep(1 / nrow(phi), nrow(phi))
    }
    prob[!is.finite(prob) | prob < 0] <- 0
    if (sum(prob) <= 0) {
      prob <- rep(1 / nrow(phi), nrow(phi))
    } else {
      prob <- prob / sum(prob)
    }
    pred <- as.vector((data$A_tes %*% t(phi)) %*% prob)
  } else {
    pred <- as.vector(data$A_tes %*% phi)
  }

  sqrt(mean((data$Y_tes - pred)^2))
}

evaluate_homogeneous <- function(fit, data, truth) {
  p <- data$p
  q <- data$q
  idx_main <- data$idx_main
  idx_gene_main <- data$idx_gene_main
  idx_interact <- data$idx_interact

  phi_est <- fit$phi
  sigma_est <- fit$sigma

  phi_est[!is.finite(phi_est)] <- 0
  sigma_est[!is.finite(sigma_est) | sigma_est <= 0] <- 1e-3

  phi_true_k1 <- truth$phi_true[1, ]
  sigma_true_k1 <- truth$sigma_true[1]

  rmse_phi <- sqrt(mean((phi_est - phi_true_k1)^2))
  rmse_sigma <- sqrt(mean((sigma_est - sigma_true_k1)^2))

  A <- data$A
  Y <- data$Y
  Y_pred <- A %*% phi_est
  RMSE_Y <- sqrt(mean((Y - Y_pred)^2))

  pred_bool <- abs(phi_est[idx_main]) > 1e-6
  true_bool <- abs(phi_true_k1[idx_main]) > 0

  tp <- sum(pred_bool & true_bool)
  fp <- sum(pred_bool & !true_bool)
  fn <- sum(!pred_bool & true_bool)
  tn <- sum(!pred_bool & !true_bool)

  eps <- 1e-10
  tpr <- tp / (tp + fn + eps)
  fpr <- fp / (fp + tn + eps)
  fnr <- fn / (tp + fn + eps)

  pred_main <- abs(phi_est[idx_gene_main]) > 1e-6
  true_main <- abs(phi_true_k1[idx_gene_main]) > 0
  tp_main <- sum(pred_main & true_main)
  fp_main <- sum(pred_main & !true_main)

  pred_inter <- abs(phi_est[idx_interact]) > 1e-6
  true_inter <- abs(phi_true_k1[idx_interact]) > 0
  tp_inter <- sum(pred_inter & true_inter)
  fp_inter <- sum(pred_inter & !true_inter)

  list(
    ARI = NA, RMSE_PHI = rmse_phi, RMSE_SIGMA = rmse_sigma, RMSE_PROB = NA,
    TP = tp, FP = fp, FN = fn, TN = tn,
    TPR = tpr, FPR = fpr, FNR = fnr,
    TP_main = tp_main, FP_main = fp_main,
    TP_inter = tp_inter, FP_inter = fp_inter,
    RMSE_Y = RMSE_Y,
    lambda1 = fit$lambda1, lambda2 = NA,
    K = 1
  )
}

compute_truth_bounds <- function(data) {
  phi_true <- data$phi1_all
  K <- data$K
  idx_main <- data$idx_main
  idx_gene_main <- data$idx_gene_main
  idx_interact <- data$idx_interact

  tp_main_max <- 0
  fp_main_max <- 0

  for (k in 1:K) {
    tp_main_max <- tp_main_max + sum(abs(phi_true[k, idx_gene_main]) > 0)
    fp_main_max <- fp_main_max + length(idx_gene_main) - sum(abs(phi_true[k, idx_gene_main]) > 0)
  }

  list(tp_main_max = tp_main_max, fp_main_max = fp_main_max,
       n_main_total = K * length(idx_gene_main),
       n_inter_total = K * length(idx_interact))
}
