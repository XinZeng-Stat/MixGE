revision_control <- function() {
  control <- default_control()
  control$heredity_min <- 0
  control$coefficient_solver <- fit_weighted_admm
  control$lambda1 <- c(0.065, 0.032, 0.016)
  control$lambda2 <- c(0.09, 0.035)
  control$n_starts <- 2L
  control$pilot_em <- 8L
  control$m_max <- 14L
  control$em_max <- 65L
  control$admm_max <- 25L
  control$admm_abs <- 2e-5
  control$admm_rel <- 2e-3
  control$admm_rho_scale <- 2
  control
}

cache_kernel <- function(data) {
  if (is.null(data$gene_kernel)) data$gene_kernel <- tcrossprod(data$G)
  data
}

# Solve the convex surrogate of the MCP penalty by ADMM.
fit_weighted_admm <- function(data, phi, w, sigma, reg, control) {
  if (reg$heredity_min != 0) stop("The convex ADMM surrogate requires heredity_min=0.")
  layout <- data$layout
  design <- if (reg$penalize_env) data$A else data$G
  sw <- sqrt(w / length(w)) / sigma
  env <- if (reg$penalize_env) NULL else qr(sw * data$E)
  project <- function(x) if (is.null(env)) x else qr.resid(env, x)
  y <- project(sw * data$y)

  kernel <- if (!reg$penalize_env && !is.null(data$gene_kernel)) {
    data$gene_kernel
  } else {
    tcrossprod(design)
  }
  kernel <- project(kernel * tcrossprod(sw))
  kernel <- project(t(kernel))
  kernel <- (kernel + t(kernel)) / 2
  rho <- max(0.05, control$admm_rho_scale * sum(sw^2))
  diag(kernel) <- diag(kernel) + rho
  factor <- chol(kernel)

  pen_rows <- seq_len(ncol(design))
  old <- phi[pen_rows]
  if (reg$type == "individual") {
    cut <- pmax(reg$lambda1 - abs(old) / reg$s, 0) / rho
    shrink <- function(x) soft_threshold(x, cut)
  } else {
    blocks <- matrix(old, nrow = layout$block_size)
    group_cut <- pmax(reg$lambda_group - sqrt(colSums(blocks^2)) / reg$s, 0) / rho
    int_cut <- pmax(reg$lambda2 - abs(blocks[-1L, , drop = FALSE]) / reg$s, 0) / rho
    shrink <- function(x) {
      as.vector(sparse_group_prox(matrix(x, nrow = layout$block_size), group_cut, int_cut, 0))
    }
  }

  d <- old
  dual <- numeric(length(d))
  relaxation <- if (is.null(control$admm_relaxation)) 1 else control$admm_relaxation
  if (isTRUE(control$admm_warm_dual)) {
    residual <- y - project(sw * as.vector(design %*% old))
    dual <- as.vector(crossprod(design, sw * residual)) / rho
  }
  abs_tol <- sqrt(length(d)) * control$admm_abs
  inner_converged <- FALSE
  for (step in seq_len(control$admm_max)) {
    v <- d - dual
    rhs <- y - project(sw * as.vector(design %*% v))
    adjusted <- backsolve(factor, backsolve(factor, rhs, transpose = TRUE))
    b <- v + as.vector(crossprod(design, sw * project(adjusted)))
    previous <- d
    relaxed <- relaxation * b + (1 - relaxation) * previous
    d <- shrink(relaxed + dual)
    primal <- b - d
    dual <- dual + relaxed - d
    if (l2(primal) <= abs_tol + control$admm_rel * max(l2(b), l2(d)) &&
        rho * l2(d - previous) <= abs_tol + control$admm_rel * rho * l2(dual)) {
      inner_converged <- TRUE
      break
    }
  }

  complete_phi <- function(b) {
    if (is.null(env)) return(b)
    alpha <- safe_qr_coef(env, sw * (data$y - as.vector(design %*% b)))
    c(b, alpha)
  }
  score <- function(candidate) {
    r <- sw * (data$y - as.vector(data$A %*% candidate))
    sum(r^2) / 2 + penalty_value(matrix(candidate, ncol = 1L), layout, reg)
  }
  old_score <- score(phi)
  limit <- old_score + 1e-12 * (1 + abs(old_score))
  proposal <- complete_phi(d)
  fallback <- score(proposal) > limit
  kept <- FALSE
  if (fallback) {
    proposal <- fit_weighted(data, phi, w, sigma, reg, control)
    if (score(proposal) > limit) {
      proposal <- phi
      kept <- TRUE
    }
  }
  attr(proposal, "inner") <- c(steps = step, capped = !inner_converged,
                               fallback = fallback, kept = kept, calls = 1L)
  proposal
}

# Use the fitted mixture proportions for a new observation.
predict_gaussian_mixture <- function(fit, A, y = NULL) {
  mu <- A %*% fit$phi
  marginal_mean <- as.vector(mu %*% fit$pi)
  variance <- as.vector((sweep(mu^2, 2L, fit$sigma^2, "+")) %*% fit$pi) - marginal_mean^2
  result <- list(mean = marginal_mean, variance = pmax(variance, 0), component_mean = mu)
  if (!is.null(y)) {
    log_components <- sweep(sweep(mu, 1L, y, "-"), 2L, fit$sigma, "/")
    log_joint <- sweep(-0.5 * (log(2 * pi) + log_components^2),
                       2L, log(fit$pi) - log(fit$sigma), "+")
    largest <- apply(log_joint, 1L, max)
    result$log_density <- largest + log(rowSums(exp(log_joint - largest)))
  }
  result
}

predict_survival_mixture <- function(fit, A, time) {
  if (any(!is.finite(time) | time <= 0)) stop("Prediction horizons must be positive.")
  mu <- A %*% fit$phi
  columns <- lapply(time, function(t) {
    scaled <- sweep(log(t) - mu, 2L, fit$sigma, "/")
    as.vector(pnorm(scaled, lower.tail = FALSE) %*% fit$pi)
  })
  matrix(unlist(columns), nrow(A), length(time), dimnames = list(NULL, as.character(time)))
}

predict_measures <- function(fit, test) {
  prediction <- predict_gaussian_mixture(fit, test$A, test$y)
  c(RMSE_Y = rmse(prediction$mean, test$y), NLPD = -mean(prediction$log_density))
}

audit_fit <- function(fit, elapsed) {
  decreases <- function(trace) {
    increments <- diff(trace)
    sum(increments < -1e-8 * (1 + abs(utils::head(trace, -1L))))
  }
  data.frame(elapsed_s = unname(elapsed), iterations = fit$iterations,
             converged = fit$converged,
             start_objective = fit$trace[1L], final_objective = utils::tail(fit$trace, 1L),
             penalized_decreases = decreases(fit$trace), raw_decreases = decreases(fit$raw_trace),
             inner_calls = fit$inner[["calls"]], inner_steps = fit$inner[["steps"]],
             inner_capped = fit$inner[["capped"]], fallbacks = fit$inner[["fallback"]],
             kept = fit$inner[["kept"]])
}

fit_with_timing <- function(expr) {
  start <- proc.time()[["elapsed"]]
  fit <- force(expr)
  list(fit = fit, elapsed = proc.time()[["elapsed"]] - start)
}

subset_mixture_data <- function(data, rows) {
  list(A = data$A[rows, , drop = FALSE], G = data$G[rows, , drop = FALSE],
       E = data$E[rows, , drop = FALSE], y = data$y[rows], layout = data$layout)
}

cv_gaussian <- function(train, method, K, control, fold_id,
                        criterion = c("NLPD", "RMSE_Y")) {
  criterion <- match.arg(criterion)
  if (length(fold_id) != nrow(train$A) || length(unique(fold_id)) < 2L ||
      anyNA(fold_id)) stop("Supply one fold ID per row and at least two folds.")
  if (!all(vapply(control[c("lambda1", "lambda2", "s")], length, integer(1L)) > 0L)) {
    stop("Set the absolute lambda grid before cross-validation.")
  }
  grid <- expand.grid(lambda1 = control$lambda1, lambda2 = control$lambda2, s = control$s)
  scores <- matrix(NA_real_, nrow(grid), length(fold_id))
  for (fold in unique(fold_id)) {
    validation <- fold_id == fold
    fit_data <- cache_kernel(subset_mixture_data(train, !validation))
    val_data <- subset_mixture_data(train, validation)
    starts <- prepare_starts(fit_data, K, control)
    for (r in seq_len(nrow(grid))) {
      one <- modifyList(control, as.list(grid[r, , drop = FALSE]))
      tuned <- fit_method(method, fit_data, K, one, starts)
      prediction <- predict_gaussian_mixture(tuned$model, val_data$A, val_data$y)
      scores[r, validation] <- if (criterion == "NLPD") -prediction$log_density else {
        (val_data$y - prediction$mean)^2
      }
    }
  }
  grid$loss <- rowMeans(scores)
  if (criterion == "RMSE_Y") grid$loss <- sqrt(grid$loss)
  grid$selected <- seq_len(nrow(grid)) == which.min(grid$loss)
  grid
}
