calc_ebic_from_bic <- function(bic_val, nnz, p_total, gamma = 0.5) {
  bic_val + 2 * gamma * lchoose(p_total, min(nnz, p_total))
}

select_lambda_index <- function(fit, metric, idx_main, p_total, gamma = 0.5) {
  if (is.null(fit$lambda) || length(fit$lambda) == 0) {
    return(integer(0))
  }

  metric <- tolower(metric)
  if (metric == "aic") {
    vals <- AIC(fit)
  } else {
    vals <- BIC(fit)
    if (metric == "ebic") {
      coef_mat <- tryCatch(as.matrix(coef(fit))[-1, , drop = FALSE],
                           error = function(e) NULL)
      if (!is.null(coef_mat) && max(idx_main) <= nrow(coef_mat)) {
        nnz <- colSums(abs(coef_mat[idx_main, , drop = FALSE]) > 1e-6)
        vals <- vals + 2 * gamma * lchoose(p_total, pmin(nnz, p_total))
      }
    }
  }

  which.min(vals)
}

fit_gmr_mcp <- function(data, K, lambda1,
                        kappa = 3, rho = 1,
                        init = NULL,
                        n_em = 100, n_admm = 200,
                        tol_em = 1e-4, tol_admm = 1e-4,
                        verbose = FALSE) {
  fit_gmr_sgmcp(data = data, K = K,
                lambda1 = lambda1, lambda2 = lambda1,
                kappa = kappa, rho = rho,
                init = init,
                n_em = n_em, n_admm = n_admm,
                tol_em = tol_em, tol_admm = tol_admm,
                penalty = "mcp",
                verbose = verbose)
}

fit_gmr_grmcp <- function(data, K, lambda1,
                          kappa = 3, rho = 1,
                          init = NULL,
                          n_em = 100, n_admm = 200,
                          tol_em = 1e-4, tol_admm = 1e-4,
                          verbose = FALSE) {
  fit_gmr_sgmcp(data = data, K = K,
                lambda1 = lambda1, lambda2 = lambda1,
                kappa = kappa, rho = rho,
                init = init,
                n_em = n_em, n_admm = n_admm,
                tol_em = tol_em, tol_admm = tol_admm,
                penalty = "grmcp",
                verbose = verbose)
}

fit_homogeneous <- function(data, penalty = "MCP", metric = "ebic",
                            lambda1_set = NULL,
                            lambda2_set = NULL,
                            kappa = 3,
                            n_lambda = 100) {
  Y <- data$Y
  A <- data$A
  n <- nrow(A)
  p <- data$p
  q <- data$q
  P_tot <- data$P_tot
  idx_main <- data$idx_main
  idx_env <- data$idx_env

  is_group <- penalty %in% c("grLasso", "grMCP", "grSCAD", "cMCP")

  result <- list(phi = NULL, sigma = NULL, bic = NA, aic = NA, ebic = NA,
                 lambda1 = NA, penalty = penalty)

  if (penalty == "sgmcp") {
    if (is.null(lambda1_set)) {
      lambda1_set <- seq_log(0.01, 0.3, length.out = 10)
    }
    if (is.null(lambda2_set)) {
      lambda2_set <- seq_log(0.01, 0.3, length.out = 5)
    }

    best_val <- Inf
    for (l1 in lambda1_set) {
      for (l2 in lambda2_set) {
        rho_vec <- rep(0, P_tot)
        rho_vec[idx_main] <- 1

        phi <- rep(0, P_tot)
        H <- matrix(phi[idx_main], q + 1, p, byrow = TRUE)
        V <- matrix(0, q + 1, p)

        for (i_admm in 1:200) {
          H0 <- H

          w <- rep(1 / n, n)
          target <- rep(0, P_tot)
          target[idx_main] <- as.vector(t(H + V))

          rhs <- as.vector(crossprod(A, w * Y)) + target

          phi <- solve_phi_admm(A, w, rhs, rho_vec)

          B <- matrix(phi[idx_main], q + 1, p, byrow = TRUE)

          for (j in 1:p) {
            H[, j] <- update_D_sgmcp(B[, j] - V[, j], l1, l2, kappa = kappa)
          }

          V <- V + H - B

          if (mean((H - B)^2) <= 1e-4 && mean((H - H0)^2) <= 1e-4) break
        }

        phi[idx_main] <- as.vector(t(H))
        resid <- Y - A %*% phi
        nnz <- sum(abs(phi[idx_main]) > 1e-6)
        sigma_hat <- sqrt(sum(resid^2) / max(n - nnz, 1))
        if (!is.finite(sigma_hat) || sigma_hat <= 0) {
          sigma_hat <- max(sd(as.numeric(Y)), 1e-3)
        }

        loglik <- sum(dnorm(resid, 0, sigma_hat, log = TRUE))
        aic_val <- -2 * loglik + 2 * nnz
        bic_val <- -2 * loglik + log(n) * nnz
        ebic_val <- calc_ebic_from_bic(bic_val, nnz, length(idx_main))

        cur_val <- switch(tolower(metric), aic = aic_val, bic = bic_val,
                          ebic = ebic_val, bic_val)
        if (is.null(cur_val) || !is.finite(cur_val)) {
          next
        }

        if (cur_val < best_val) {
          best_val <- cur_val
          result$phi <- phi
          result$sigma <- sigma_hat
          result$aic <- aic_val
          result$bic <- bic_val
          result$ebic <- ebic_val
          result$lambda1 <- l1
          result$lambda2 <- l2
        }
      }
    }
    return(result)
  }

  tryCatch({
    if (!is_group) {
      pf <- c(rep(1, (q + 1) * p), rep(0, q))
      fit <- ncvreg::ncvreg(A, Y, family = "gaussian", penalty = penalty,
                            penalty.factor = pf,
                            max.iter = 5000, alpha = 1, nlambda = n_lambda)
    } else {
      group <- c(rep(1:p, q + 1), rep(0, q))
      fit <- grpreg::grpreg(A, Y, group = group, family = "gaussian",
                            penalty = penalty,
                            max.iter = 5000, alpha = 1, nlambda = n_lambda)
    }

    best_idx <- select_lambda_index(fit, metric, idx_main, length(idx_main))

    if (length(best_idx) == 0) best_idx <- length(fit$lambda)

    phi <- as.vector(coef(fit, which = best_idx)[-1])
    Y_pred <- predict(fit, A, which = best_idx)
    resid <- Y - Y_pred
    sigma_hat <- sqrt(sum(resid^2) / max(n - sum(abs(phi) > 1e-6), 1))
    if (!is.finite(sigma_hat) || sigma_hat <= 0) {
      sigma_hat <- max(sd(as.numeric(Y)), 1e-3)
    }

    result$phi <- phi
    result$sigma <- sigma_hat
    result$aic <- AIC(fit)[best_idx]
    result$bic <- BIC(fit)[best_idx]
    result$ebic <- calc_ebic_from_bic(result$bic, sum(abs(phi[idx_main]) > 1e-6),
                                      length(idx_main))
    result$lambda1 <- fit$lambda[best_idx]
  }, silent = TRUE)

  result
}

fit_kmeans_penalized <- function(data, K, penalty = "MCP", metric = "ebic",
                                 kmeans_nstart = 25) {
  Y <- data$Y
  A <- data$A
  n <- nrow(A)
  p <- data$p
  q <- data$q
  P_tot <- data$P_tot
  idx_main <- data$idx_main

  km <- kmeans(Y, centers = K, nstart = kmeans_nstart)
  member <- km$cluster
  L <- model.matrix(~ as.factor(member) - 1)
  prob <- colMeans(L)

  phi <- matrix(0, nrow = K, ncol = P_tot)
  sigma <- numeric(K)

  is_group <- penalty %in% c("grLasso", "grMCP", "grSCAD", "cMCP")

  for (k in 1:K) {
    idx <- which(member == k)
    nk <- length(idx)
    Yk <- Y[idx]
    Ak <- A[idx, , drop = FALSE]

    if (penalty == "sgmcp") {
      rho_vec <- rep(0, P_tot)
      rho_vec[idx_main] <- 1

      phi_k <- rep(0, P_tot)
      H <- matrix(phi_k[idx_main], q + 1, p, byrow = TRUE)
      V <- matrix(0, q + 1, p)

      for (i_admm in 1:200) {
        H0 <- H
        w <- rep(1 / nk, nk)
        target <- rep(0, P_tot)
        target[idx_main] <- as.vector(t(H + V))
        rhs <- as.vector(crossprod(Ak, w * Yk)) + target
        phi_k <- solve_phi_admm(Ak, w, rhs, rho_vec)
        B <- matrix(phi_k[idx_main], q + 1, p, byrow = TRUE)
        for (j in 1:p) {
          H[, j] <- update_D_sgmcp(B[, j] - V[, j], 0.05, 0.05, kappa = 3)
        }
        V <- V + H - B
        if (mean((H - B)^2) <= 1e-3 && mean((H - H0)^2) <= 1e-3) break
      }
      phi_k[idx_main] <- as.vector(t(H))
      phi[k, ] <- phi_k
      resid <- Yk - Ak %*% phi_k
      sigma[k] <- sqrt(sum(resid^2) / max(nk - sum(abs(phi_k[idx_main]) > 1e-6), 1))
    } else {
      tryCatch({
        if (!is_group) {
          pf <- c(rep(1, (q + 1) * p), rep(0, q))
          fit <- ncvreg::ncvreg(Ak, Yk, family = "gaussian", penalty = penalty,
                                penalty.factor = pf,
                                max.iter = 5000, alpha = 1, nlambda = 100)
        } else {
          group <- c(rep(1:p, q + 1), rep(0, q))
          fit <- grpreg::grpreg(Ak, Yk, group = group, family = "gaussian",
                                penalty = penalty,
                                max.iter = 5000, alpha = 1, nlambda = 100)
        }

        best_idx <- select_lambda_index(fit, metric, idx_main, length(idx_main))
        if (length(best_idx) == 0) best_idx <- length(fit$lambda)

        phi[k, ] <- as.vector(coef(fit, which = best_idx)[-1])
        Y_pred_k <- predict(fit, Ak, which = best_idx)
        sigma[k] <- sqrt(sum((Yk - Y_pred_k)^2) / nk)
      }, silent = TRUE)
    }
    sigma[k] <- max(sigma[k], 1e-3)
  }

  sigma[is.na(sigma)] <- sd(Y)
  sigma <- pmax(sigma, 1e-3)

  list(phi = phi, sigma = sigma, prob = prob, member = member, L = L)
}

fit_kmeans_mcp <- function(data, K, metric = "ebic") {
  fit_kmeans_penalized(data, K, penalty = "MCP", metric = metric)
}

fit_kmeans_grmcp <- function(data, K, metric = "ebic") {
  fit_kmeans_penalized(data, K, penalty = "grMCP", metric = metric)
}

fit_kmeans_sgmcp <- function(data, K, metric = "ebic") {
  fit_kmeans_penalized(data, K, penalty = "sgmcp", metric = metric)
}

fit_oracle <- function(data, use_true_support = FALSE) {
  Y <- data$Y
  A <- data$A
  n <- nrow(A)
  K <- data$K
  P_tot <- data$P_tot
  idx_main <- data$idx_main

  comp <- data$comp
  phi <- matrix(0, nrow = K, ncol = P_tot)
  sigma <- numeric(K)
  prob <- numeric(K)

  L <- matrix(0, n, K)
  for (i in 1:n) L[i, comp[i]] <- 1
  prob <- colMeans(L)

  for (k in 1:K) {
    idx <- which(comp == k)
    Yk <- Y[idx]
    Ak <- A[idx, , drop = FALSE]

    if (use_true_support) {
      support <- which(abs(data$phi1_all[k, ]) > 0)
      if (length(support) > 0) {
        Ak_sub <- Ak[, support, drop = FALSE]
        phi[k, support] <- fit_init_regression(Ak_sub, Yk)
      }
    } else {
      phi[k, ] <- fit_init_regression(Ak, Yk)
    }

    resid <- Yk - Ak %*% phi[k, ]
    sigma[k] <- sqrt(sum(resid^2) / max(length(idx) - 1, 1))
  }

  sigma <- pmax(sigma, 1e-3)

  result <- list(phi = phi, sigma = sigma, prob = prob, member = comp, L = L,
                 oracle_type = if (use_true_support) "class_support" else "class")

  if (!is.null(data$Y_tes) && !is.null(data$A_tes) && !is.null(data$comp_tes)) {
    pred <- numeric(length(data$Y_tes))
    for (i in seq_along(pred)) {
      pred[i] <- sum(data$A_tes[i, ] * phi[data$comp_tes[i], ])
    }
    result$RMSE_Y <- sqrt(mean((data$Y_tes - pred)^2))
  }

  result
}
