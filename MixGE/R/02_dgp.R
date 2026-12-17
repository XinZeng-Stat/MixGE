dgp_gmr <- function(n_, p, q, K,
                     mixture_props = rep(1/K, K),
                     cor_type = 1, rho = 0.3,
                     signal = 0.8,
                     n_main = 16, n_interactions = 12,
                     mu0 = 0,
                     sigma_k = rep(1, K),
                     n_val = 0, n_tes = 0,
                     seed = 0,
                     normal_draw = MASS::mvrnorm) {

  n <- n_ + n_val + n_tes

  stopifnot(length(mixture_props) == K, length(sigma_k) == K)
  stopifnot(abs(sum(mixture_props) - 1) < 1e-12)
  stopifnot(q >= 2)

  if (!is.null(seed)) set.seed(seed)

  idx_gene <- 1:p
  idx_main <- 1:((q + 1) * p)
  idx_gene_main <- 1:p
  idx_interact <- (p + 1):((q + 1) * p)
  idx_env <- ((q + 1) * p + 1):((q + 1) * p + q)
  P_tot <- (q + 1) * p + q

  n_main_actual <- min(n_main, p)
  max_inter <- n_main_actual * q
  n_inter_actual <- min(n_interactions, max_inter)

  phi1_all <- matrix(0, nrow = K, ncol = P_tot)
  beta_pos <- sample(1:p, n_main_actual, replace = FALSE)
  inter_pairs <- NULL
  if (n_inter_actual > 0) {
    possible <- expand.grid(env = 1:q, pos = 1:n_main_actual)
    chosen <- sample(1:nrow(possible), n_inter_actual, replace = FALSE)
    inter_pairs <- possible[chosen, , drop = FALSE]
  }

  for (k in 1:K) {
    phi_k <- numeric(P_tot)

    sign_k <- if (k %% 2 == 1) 1 else -1

    phi_k[beta_pos] <- runif(n_main_actual, signal / 2, signal) * sign_k

    if (!is.null(inter_pairs)) {
      for (idx in 1:n_inter_actual) {
        env_idx <- inter_pairs$env[idx]
        gene_pos <- beta_pos[inter_pairs$pos[idx]]
        col_pos <- p + (env_idx - 1) * p + gene_pos
        phi_k[col_pos] <- runif(1, signal / 2, signal) * sign_k
      }
    }

    phi_k[idx_env] <- runif(q, signal / 2, signal) * sign_k

    phi1_all[k, ] <- phi_k
  }

  Sigma_X <- rho^(abs(outer(1:p, 1:p, "-")))
  Sigma_E <- rho^(abs(outer(1:q, 1:q, "-")))

  X <- normal_draw(n, mu = rep(mu0, p), Sigma = Sigma_X)
  E <- normal_draw(n, mu = rep(mu0, q), Sigma = Sigma_E)

  bin_idx <- (q - 1):q
  E[, bin_idx] <- ifelse(E[, bin_idx] > -0.7, 1, 0)

  comp <- sample(1:K, n, replace = TRUE, prob = mixture_props)

  A <- matrix(0, nrow = n, ncol = P_tot)
  col_idx <- 1
  for (j in 1:p) {
    A[, col_idx] <- X[, j]
    col_idx <- col_idx + 1
  }
  for (i in 1:q) {
    for (j in 1:p) {
      A[, col_idx] <- X[, j] * E[, i]
      col_idx <- col_idx + 1
    }
  }
  A[, (P_tot - q + 1):P_tot] <- E

  Y <- numeric(n)
  for (i in 1:n) {
    k <- comp[i]
    Y[i] <- sum(A[i, ] * phi1_all[k, ]) + rnorm(1, 0, sigma_k[k])
  }

  train_idx <- 1:n_
  res <- list(
    Y = Y[train_idx],
    X = X[train_idx, , drop = FALSE],
    E = E[train_idx, , drop = FALSE],
    A = A[train_idx, , drop = FALSE],
    comp = comp[train_idx],
    phi1_all = phi1_all,
    sigma = sigma_k,
    prob = mixture_props,
    n = n_,
    p = p,
    q = q,
    K = K,
    P_tot = P_tot,
    idx_gene_main = idx_gene_main,
    idx_interact = idx_interact,
    idx_env = idx_env,
    idx_main = idx_main
  )

  if (n_val > 0) {
    val_idx <- (n_ + 1):(n_ + n_val)
    res$Y_val <- Y[val_idx]
    res$X_val <- X[val_idx, , drop = FALSE]
    res$E_val <- E[val_idx, , drop = FALSE]
    res$A_val <- A[val_idx, , drop = FALSE]
    res$comp_val <- comp[val_idx]
  }

  if (n_tes > 0) {
    tes_idx <- (n_ + n_val + 1):(n_ + n_val + n_tes)
    res$Y_tes <- Y[tes_idx]
    res$X_tes <- X[tes_idx, , drop = FALSE]
    res$E_tes <- E[tes_idx, , drop = FALSE]
    res$A_tes <- A[tes_idx, , drop = FALSE]
    res$comp_tes <- comp[tes_idx]
  }

  res
}
