solve_phi_admm <- function(A, w, Y_target, rho_vec, ridge = 1e-4) {
  n <- nrow(A)
  p_dim <- ncol(A)

  if (any(is.na(Y_target)) || any(!is.finite(Y_target))) {
    return(rep(0, p_dim))
  }

  rho_vec2 <- rho_vec
  zero_idx <- rho_vec2 < ridge
  rho_vec2[zero_idx] <- ridge

  w_safe <- pmax(w, 1e-12)
  w_safe[!is.finite(w_safe)] <- 1e-12

  Aw <- A * sqrt(w_safe)

  if (p_dim <= n) {
    M <- crossprod(Aw) + diag(rho_vec2)

    if (any(is.na(M)) || any(!is.finite(M))) {
      return(rep(0, p_dim))
    }

    phi <- tryCatch(
      as.numeric(solve(M, Y_target)),
      error = function(e) {
        tryCatch(
          as.numeric(MASS::ginv(M) %*% Y_target),
          error = function(e2) rep(0, p_dim)
        )
      }
    )
  } else {
    d_inv_b <- Y_target / rho_vec2
    Aw_Dinv <- sweep(Aw, 2, rho_vec2, "/")
    M <- diag(1, n) + tcrossprod(Aw_Dinv, Aw)

    if (any(is.na(M)) || any(!is.finite(M))) {
      return(rep(0, p_dim))
    }

    rhs_dual <- as.vector(Aw %*% d_inv_b)
    u <- tryCatch(
      as.numeric(solve(M, rhs_dual)),
      error = function(e) {
        tryCatch(
          as.numeric(MASS::ginv(M) %*% rhs_dual),
          error = function(e2) rep(0, n)
        )
      }
    )
    phi <- d_inv_b - as.numeric(crossprod(Aw, u)) / rho_vec2
  }

  phi[!is.finite(phi)] <- 0

  phi
}

refine_gmr_init <- function(data, K, init, n_iter = 12, ridge = 1e-2,
                            sigma_floor = NULL, prob_floor = NULL) {
  Y <- data$Y
  A <- data$A
  n <- nrow(A)
  P_tot <- data$P_tot

  phi <- init$phi
  sigma <- pmax(init$sigma, 1e-3)
  prob <- init$prob / sum(init$prob)

  if (is.null(sigma_floor)) {
    sigma_floor <- max(0.05 * sd(as.numeric(Y)), 1e-3)
  }
  if (is.null(prob_floor)) {
    prob_floor <- 0.02 / K
  }

  tau <- matrix(1 / K, nrow = n, ncol = K)

  for (iter in 1:n_iter) {
    log_dens <- matrix(0, nrow = n, ncol = K)
    for (k in 1:K) {
      log_dens[, k] <- log(pmax(prob[k], 1e-16)) +
        dnorm(Y, mean = A %*% phi[k, ], sd = sigma[k], log = TRUE)
    }
    log_dens[!is.finite(log_dens)] <- -700

    log_tau <- log_dens - log_sum_exp_mat(log_dens)
    tau <- exp(log_tau)
    tau[!is.finite(tau)] <- 0
    tau <- tau / pmax(rowSums(tau), 1e-16)

    prob <- pmax(colMeans(tau), prob_floor)
    prob <- prob / sum(prob)

    for (k in 1:K) {
      w <- tau[, k]
      if (sum(w) <= 5) {
        next
      }
      phi[k, ] <- fit_init_regression(A, Y, ridge = ridge, w = w)
      resid <- as.numeric(Y - A %*% phi[k, ])
      sigma[k] <- sqrt(sum(w * resid^2) / max(sum(w), 1e-12))
      sigma[k] <- max(sigma[k], sigma_floor)
    }
  }

  member <- apply(tau, 1, which.max)
  L <- matrix(0, nrow = n, ncol = K)
  L[cbind(seq_len(n), member)] <- 1

  list(sigma = sigma, prob = prob, member = member, phi = phi, L = L,
       tau = tau)
}

fit_init_regression <- function(Ak, Yk, ridge = 1e-4, w = NULL) {
  n <- nrow(Ak)
  p <- ncol(Ak)

  if (n == 0 || p == 0) {
    return(rep(0, p))
  }

  if (is.null(w)) {
    w <- rep(1, n)
  }
  w <- pmax(as.numeric(w), 1e-10)
  w[!is.finite(w)] <- 1e-10

  sw <- sqrt(w)
  Aw <- Ak * sw
  Yw <- Yk * sw

  scale_ridge <- mean(rowSums(Aw^2)) / max(p, 1)
  if (!is.finite(scale_ridge) || scale_ridge <= 0) {
    scale_ridge <- 1
  }
  ridge_val <- ridge * scale_ridge

  if (p <= n) {
    XtX <- crossprod(Aw)
    Xty <- crossprod(Aw, Yw)
    M <- XtX + diag(ridge_val, p)
    coef <- tryCatch(
      as.numeric(solve(M, Xty)),
      error = function(e) {
        tryCatch(as.numeric(MASS::ginv(M) %*% Xty),
                 error = function(e2) rep(0, p))
      }
    )
  } else {
    Kmat <- tcrossprod(Aw) + diag(ridge_val, n)
    alpha <- tryCatch(
      as.numeric(solve(Kmat, Yw)),
      error = function(e) {
        tryCatch(as.numeric(MASS::ginv(Kmat) %*% Yw),
                 error = function(e2) rep(0, n))
      }
    )
    coef <- as.numeric(crossprod(Aw, alpha))
  }

  coef[!is.finite(coef)] <- 0
  coef
}

init_gmr_from_member <- function(data, K, member) {
  n <- length(data$Y)
  p <- data$p
  q <- data$q
  P_tot <- data$P_tot

  member <- as.integer(member)
  if (length(member) != n || any(!member %in% 1:K) || length(unique(member)) < K) {
    member <- sample(rep(1:K, length.out = n))
  }

  L <- matrix(0, nrow = n, ncol = K)
  L[cbind(seq_len(n), member)] <- 1
  prob <- colMeans(L)

  phi <- matrix(0, nrow = K, ncol = P_tot)
  sigma <- numeric(K)

  for (k in 1:K) {
    idx <- which(member == k)
    nk <- length(idx)
    Ak <- data$A[idx, , drop = FALSE]
    Yk <- data$Y[idx]
    phi[k, ] <- fit_init_regression(Ak, Yk)
    resid <- Yk - Ak %*% phi[k, ]
    sigma[k] <- sqrt(mean(resid^2))
  }

  sigma[!is.finite(sigma) | sigma <= 0] <- sd(as.numeric(data$Y))
  sigma <- pmax(sigma, 1e-3)
  prob[!is.finite(prob) | prob <= 0] <- 1 / K
  prob <- prob / sum(prob)

  list(sigma = sigma, prob = prob, member = member, phi = phi, L = L)
}

init_loglik <- function(data, init) {
  K <- nrow(init$phi)
  log_dens <- matrix(0, nrow = length(data$Y), ncol = K)
  prob <- init$prob / sum(init$prob)
  sigma <- pmax(init$sigma, 1e-3)
  for (k in 1:K) {
    log_dens[, k] <- log(pmax(prob[k], 1e-16)) +
      dnorm(data$Y, mean = data$A %*% init$phi[k, ], sd = sigma[k], log = TRUE)
  }
  sum(log_sum_exp_mat(log_dens))
}

init_gmr_kmeans <- function(data, K, nstart = 25) {
  km <- kmeans(data$Y, centers = K, nstart = nstart)
  init_gmr_from_member(data, K, km$cluster)
}

init_gmr_kmeans_ypc <- function(data, K, nstart = 25, n_pc = 3) {
  pc <- tryCatch({
    stats::prcomp(data$A, center = TRUE, scale. = FALSE, rank. = n_pc)$x
  }, error = function(e) NULL)
  if (is.null(pc)) {
    return(init_gmr_kmeans(data, K, nstart = nstart))
  }
  feat <- scale(cbind(Y = data$Y, pc))
  feat[!is.finite(feat)] <- 0
  km <- kmeans(feat, centers = K, nstart = nstart)
  init_gmr_from_member(data, K, km$cluster)
}

init_gmr_kmeans_yApc <- function(data, K, nstart = 25, n_pc = 5) {
  y_center <- as.numeric(data$Y - mean(data$Y))
  YA <- data$A * y_center
  pc <- tryCatch({
    stats::prcomp(YA, center = TRUE, scale. = FALSE,
                  rank. = min(n_pc, nrow(YA) - 1, ncol(YA)))$x
  }, error = function(e) NULL)
  if (is.null(pc)) {
    return(init_gmr_kmeans_ypc(data, K, nstart = nstart))
  }
  feat <- scale(pc)
  feat[!is.finite(feat)] <- 0
  km <- kmeans(feat, centers = K, nstart = nstart)
  init_gmr_from_member(data, K, km$cluster)
}

init_gmr_yApc_split_candidates <- function(data, K, n_pc = 5) {
  y_center <- as.numeric(data$Y - mean(data$Y))
  YA <- data$A * y_center
  pc <- tryCatch({
    stats::prcomp(YA, center = TRUE, scale. = TRUE,
                  rank. = min(n_pc, nrow(YA) - 1, ncol(YA)))$x
  }, error = function(e) NULL)
  if (is.null(pc) || K != 2) {
    return(list(init_gmr_kmeans_yApc(data, K, n_pc = n_pc)))
  }

  out <- list()
  for (h in seq_len(ncol(pc))) {
    cut_h <- stats::median(pc[, h], na.rm = TRUE)
    member <- ifelse(pc[, h] > cut_h, 1L, 2L)
    out[[length(out) + 1]] <- init_gmr_from_member(data, K, member)
  }
  out
}

init_gmr_yApc_split <- function(data, K, n_pc = 5) {
  candidates <- init_gmr_yApc_split_candidates(data, K, n_pc = n_pc)
  scores <- vapply(candidates, function(x) {
    val <- tryCatch(init_loglik(data, x), error = function(e) -Inf)
    ifelse(is.finite(val), val, -Inf)
  }, numeric(1))
  candidates[[which.max(scores)]]
}

init_gmr_quantile <- function(data, K) {
  cuts <- unique(quantile(data$Y, probs = seq(0, 1, length.out = K + 1),
                          na.rm = TRUE, type = 8))
  if (length(cuts) <= 2) {
    return(init_gmr_kmeans(data, K))
  }
  member <- as.integer(cut(data$Y, breaks = cuts, include.lowest = TRUE, labels = FALSE))
  init_gmr_from_member(data, K, member)
}

init_gmr_random <- function(data, K) {
  member <- sample(rep(1:K, length.out = length(data$Y)))
  init_gmr_from_member(data, K, member)
}

init_gmr_true_class <- function(data, K) {
  if (is.null(data$comp)) {
    stop("true_class init requires data$comp")
  }
  init_gmr_from_member(data, K, data$comp)
}

init_gmr_true_param <- function(data, K) {
  if (is.null(data$comp) || is.null(data$phi1_all)) {
    stop("true_param init requires data$comp and data$phi1_all")
  }
  n <- length(data$Y)
  member <- as.integer(data$comp)
  L <- matrix(0, nrow = n, ncol = K)
  L[cbind(seq_len(n), member)] <- 1
  prob <- if (!is.null(data$prob)) data$prob else colMeans(L)
  sigma <- if (!is.null(data$sigma)) data$sigma else rep(sd(as.numeric(data$Y)), K)
  list(
    sigma = pmax(sigma, 1e-3),
    prob = prob / sum(prob),
    member = member,
    phi = data$phi1_all,
    L = L
  )
}

init_gmr_multi_candidates <- function(data, K,
                                      n_keep = 3,
                                      methods = c("yApc_split", "kmeans_yApc",
                                                  "kmeans_y", "kmeans_ypc",
                                                  "quantile", "random"),
                                      n_random = NULL,
                                      nstart = 25,
                                      refine = TRUE,
                                      n_refine = NULL,
                                      ridge = 1e-2) {
  if (is.null(n_random)) {
    n_random <- if (data$p <= 100) 8 else 5
  }
  if (is.null(n_refine)) {
    n_refine <- if (data$p <= 100) 12 else 6
  }

  candidates <- list()
  candidate_names <- character()
  for (method in methods) {
    if (method == "yApc_split") {
      split_candidates <- init_gmr_yApc_split_candidates(data, K)
      for (i in seq_along(split_candidates)) {
        candidates[[length(candidates) + 1]] <- split_candidates[[i]]
        candidate_names <- c(candidate_names, paste0("yApc_split", i))
      }
    } else if (method == "kmeans_yApc") {
      candidates[[length(candidates) + 1]] <- init_gmr_kmeans_yApc(data, K, nstart = nstart)
      candidate_names <- c(candidate_names, "kmeans_yApc")
    } else if (method == "kmeans_y") {
      candidates[[length(candidates) + 1]] <- init_gmr_kmeans(data, K, nstart = nstart)
      candidate_names <- c(candidate_names, "kmeans_y")
    } else if (method == "kmeans_ypc") {
      candidates[[length(candidates) + 1]] <- init_gmr_kmeans_ypc(data, K, nstart = nstart)
      candidate_names <- c(candidate_names, "kmeans_ypc")
    } else if (method == "quantile") {
      candidates[[length(candidates) + 1]] <- init_gmr_quantile(data, K)
      candidate_names <- c(candidate_names, "quantile")
    } else if (method == "random") {
      for (i in 1:n_random) {
        candidates[[length(candidates) + 1]] <- init_gmr_random(data, K)
        candidate_names <- c(candidate_names, paste0("random", i))
      }
    }
  }

  if (length(candidates) == 0) {
    stop("No initialization candidates were generated")
  }

  if (refine) {
    candidates <- lapply(candidates, function(x) {
      tryCatch(
        refine_gmr_init(data, K, x, n_iter = n_refine, ridge = ridge),
        error = function(e) x
      )
    })
  }

  scores <- vapply(candidates, function(x) {
    val <- tryCatch(init_loglik(data, x), error = function(e) -Inf)
    ifelse(is.finite(val), val, -Inf)
  }, numeric(1))

  ord <- order(scores, decreasing = TRUE)
  keep <- ord[seq_len(min(n_keep, length(ord)))]
  out <- candidates[keep]
  for (i in seq_along(out)) {
    attr(out[[i]], "candidate_name") <- candidate_names[keep[i]]
    attr(out[[i]], "score") <- scores[keep[i]]
  }
  attr(out, "candidate_names") <- candidate_names
  attr(out, "scores") <- scores
  attr(out, "selected_names") <- candidate_names[keep]
  attr(out, "selected_scores") <- scores[keep]
  out
}

init_gmr_multi <- function(data, K,
                           methods = c("yApc_split", "kmeans_yApc", "kmeans_y",
                                       "kmeans_ypc", "quantile", "random"),
                           n_random = NULL,
                           nstart = 25,
                           refine = TRUE,
                           n_refine = NULL,
                           ridge = 1e-2) {
  candidates <- init_gmr_multi_candidates(
    data = data, K = K, n_keep = 1,
    methods = methods, n_random = n_random, nstart = nstart,
    refine = refine, n_refine = n_refine, ridge = ridge
  )
  best <- candidates[[1]]
  scores <- attr(candidates, "scores")
  candidate_names <- attr(candidates, "candidate_names")
  attr(best, "scores") <- scores
  attr(best, "candidate_names") <- candidate_names
  attr(best, "best_candidate") <- attr(candidates, "selected_names")[1]
  best
}

init_gmr <- function(data, K, method = "multi", nstart = 25,
                     n_random = NULL, n_refine = NULL) {
  if (method == "multi") {
    return(init_gmr_multi(data, K, nstart = nstart,
                          n_random = n_random, n_refine = n_refine,
                          refine = TRUE))
  }
  if (method == "multi_fast") {
    return(init_gmr_multi(data, K, nstart = nstart,
                          n_random = n_random, n_refine = n_refine,
                          refine = FALSE))
  }
  if (method == "yApc_split") return(init_gmr_yApc_split(data, K))
  if (method == "kmeans_yApc") return(init_gmr_kmeans_yApc(data, K, nstart = nstart))
  if (method == "kmeans_y") return(init_gmr_kmeans(data, K, nstart = nstart))
  if (method == "kmeans_ypc") return(init_gmr_kmeans_ypc(data, K, nstart = nstart))
  if (method == "quantile") return(init_gmr_quantile(data, K))
  if (method == "random") return(init_gmr_random(data, K))
  if (method == "true_class") return(init_gmr_true_class(data, K))
  if (method %in% c("true_param", "truth")) return(init_gmr_true_param(data, K))
  stop("Unknown init method: ", method)
}

fit_gmr_sgmcp <- function(data, K, lambda1, lambda2,
                          kappa = 3, rho = 1,
                          init = NULL,
                          init_method = "multi",
                          n_em = 100, n_admm = 200,
                          tol_em = 1e-4, tol_admm = 1e-4,
                          penalty = "sgmcp",
                          verbose = FALSE) {

  Y <- data$Y
  A <- data$A
  n <- nrow(A)
  p <- data$p
  q <- data$q
  P_tot <- data$P_tot
  idx_main <- data$idx_main
  idx_env <- data$idx_env
  idx_gene_main <- data$idx_gene_main
  idx_interact <- data$idx_interact

  rho_vec <- rep(0, P_tot)
  rho_vec[idx_main] <- rho

  if (is.null(init)) {
    init <- init_gmr(data, K, method = init_method)
  }

  prob <- init$prob
  sigma <- init$sigma
  phi <- init$phi
  member <- init$member

  sigma <- pmax(sigma, 1e-3)
  prob <- prob / sum(prob)

  H <- array(0, dim = c(q + 1, p, K))
  V <- array(0, dim = c(q + 1, p, K))
  for (k in 1:K) {
    H[, , k] <- matrix(phi[k, idx_main], q + 1, p, byrow = TRUE)
  }

  nll_trace <- rep(NA, n_em)
  primal_trace_all <- list()
  dual_trace_all <- list()

  for (t in 1:n_em) {
    prob_old <- prob
    sigma_old <- sigma
    phi_old <- phi

    log_dens <- matrix(0, nrow = n, ncol = K)
    for (k in 1:K) {
      resid_k <- Y - A %*% phi[k, ]
      log_dens[, k] <- log(pmax(prob[k], 1e-16)) +
        dnorm(resid_k, mean = 0, sd = sigma[k], log = TRUE)
    }

    log_dens[!is.finite(log_dens)] <- -700

    log_tau <- log_dens - log_sum_exp_mat(log_dens)
    tau <- exp(log_tau)
    tau[!is.finite(tau)] <- 0
    tau <- tau / pmax(rowSums(tau), 1e-16)

    prob <- colMeans(tau)

    primal_trace_k <- list()
    dual_trace_k <- list()

    for (k in 1:K) {
      w_k <- tau[, k] / (n * sigma[k]^2)

      for (i_admm in 1:n_admm) {
        H0 <- H[, , k]

        target <- rep(0, P_tot)
        target[idx_main] <- as.vector(t(H[, , k] + V[, , k]))

        rhs <- as.vector(crossprod(A, w_k * Y)) + rho * target

        phi[k, ] <- solve_phi_admm(A, w_k, rhs, rho_vec)

        if (any(!is.finite(phi[k, ]))) {
          phi[k, ] <- phi_old[k, ]
          break
        }

        B <- matrix(phi[k, idx_main], q + 1, p, byrow = TRUE)

        for (j in 1:p) {
          if (penalty == "sgmcp") {
            H[, j, k] <- update_D_sgmcp(
              B[, j] - V[, j, k],
              lambda1 / rho, lambda2 / rho,
              kappa = kappa
            )
          } else if (penalty == "grmcp") {
            H[, j, k] <- update_D_group(
              B[, j] - V[, j, k],
              lambda1 / rho,
              penalty = "grMCP", kappa = kappa
            )
          } else if (penalty == "mcp") {
            H[, j, k] <- mcp(B[, j] - V[, j, k], lambda1 / rho, gamma = kappa)
          }
        }

        V[, , k] <- V[, , k] + H[, , k] - B

        stop_primal <- mean((H[, , k] - B)^2, na.rm = TRUE)
        stop_dual <- mean((H[, , k] - H0)^2, na.rm = TRUE)

        if (!is.finite(stop_primal)) stop_primal <- 999
        if (!is.finite(stop_dual)) stop_dual <- 999

        if (i_admm == 1) {
          primal_trace_k[[k]] <- stop_primal
          dual_trace_k[[k]] <- stop_dual
        } else {
          primal_trace_k[[k]] <- c(primal_trace_k[[k]], stop_primal)
          dual_trace_k[[k]] <- c(dual_trace_k[[k]], stop_dual)
        }

        if (stop_primal <= tol_admm && stop_dual <= tol_admm) {
          break
        }
      }

      phi[k, idx_main] <- as.vector(t(H[, , k]))

      mean_k <- A %*% phi[k, ]
      sigma[k] <- sqrt(sum(tau[, k] * (Y - mean_k)^2) / sum(tau[, k]))
      sigma[k] <- max(sigma[k], 1e-3)
      if (is.na(sigma[k])) sigma[k] <- sigma_old[k]
    }

    primal_trace_all[[t]] <- primal_trace_k
    dual_trace_all[[t]] <- dual_trace_k

    nll <- 0
    for (i in 1:n) {
      ll_i <- 0
      for (k in 1:K) {
        ll_i <- ll_i + prob[k] * dnorm(Y[i], mean = A[i, ] %*% phi[k, ],
                                       sd = sigma[k])
      }
      nll <- nll - log(max(ll_i, 1e-30))
    }
    nll_trace[t] <- nll / n

    diff_phi <- sqrt(mean((phi - phi_old)^2, na.rm = TRUE)) /
      (sqrt(mean(phi^2, na.rm = TRUE)) + 1e-6)
    diff_sigma <- sqrt(mean((sigma - sigma_old)^2, na.rm = TRUE)) /
      (sqrt(mean(sigma_old^2, na.rm = TRUE)) + 1e-6)

    if (!is.finite(diff_phi)) diff_phi <- 999
    if (!is.finite(diff_sigma)) diff_sigma <- 999

    if (verbose && t %% 10 == 0) {
      cat(sprintf("EM iter %d: diff_phi=%.6f, diff_sigma=%.6f, nll=%.6f\n",
                  t, diff_phi, diff_sigma, nll_trace[t]))
    }

    if (diff_phi + diff_sigma <= tol_em) {
      if (verbose) cat(sprintf("EM converged at iteration %d\n", t))
      break
    }
  }

  if (t == n_em) {
    warning(sprintf("EM did not converge in %d iterations.", n_em))
  }

  member <- apply(tau, 1, which.max)

  loglik <- 0
  for (i in 1:n) {
    ll_i <- 0
    for (k in 1:K) {
      ll_i <- ll_i + prob[k] * dnorm(Y[i], mean = A[i, ] %*% phi[k, ],
                                     sd = sigma[k])
    }
    loglik <- loglik + log(max(ll_i, 1e-30))
  }

  result <- list(
    phi = phi,
    sigma = sigma,
    prob = prob,
    tau = tau,
    member = member,
    n_iter = t,
    nll_trace = nll_trace[1:t],
    primal_trace = primal_trace_all,
    dual_trace = dual_trace_all,
    lambda1 = lambda1,
    lambda2 = lambda2,
    penalty = penalty,
    init = init
  )

  num_nonzero <- sum(abs(phi[, idx_main]) > 1e-6)
  p_total <- K * (q + 1) * p
  result$aic <- -2 * loglik + 2 * num_nonzero
  result$bic <- -2 * loglik + log(n) * num_nonzero
  result$ebic <- -2 * loglik + log(n) * num_nonzero +
    2 * 0.5 * lchoose(p_total, min(num_nonzero, p_total))
  entropy <- -sum(tau * log(pmax(tau, 1e-16)))
  result$icl <- result$bic + 2 * entropy

  if (!is.null(data$Y_tes)) {
    A_tes <- data$A_tes
    Y_tes <- data$Y_tes
    n_tes <- length(Y_tes)

    log_dens_tes <- matrix(0, nrow = n_tes, ncol = K)
    for (k in 1:K) {
      log_dens_tes[, k] <- log(prob[k] + 1e-300) +
        dnorm(Y_tes, mean = A_tes %*% phi[k, ], sd = sigma[k], log = TRUE)
    }
    loglik_tes <- sum(log_sum_exp_mat(log_dens_tes))
    result$loglik_tes <- loglik_tes

    prob_safe <- prob / sum(prob)
    mean_tes <- A_tes %*% t(phi)
    Y_pred_tes <- as.vector(mean_tes %*% prob_safe)
    result$RMSE_Y <- sqrt(mean((Y_tes - Y_pred_tes)^2))
  }

  result
}
