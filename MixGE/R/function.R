method_table <- function() {
  data.frame(
    method = c("Proposed", "Oracle", "gmr_grMCP", "gmr_MCP",
               "KM_MCP", "KM_grMCP", "KM_sgMCP", "MCP", "grMCP", "sgMCP"),
    membership = c("EM", "Oracle", "EM", "EM", "KM", "KM", "KM",
                   "single", "single", "single"),
    penalty = c("sg", "sg", "group", "individual", "individual", "group",
                "sg", "individual", "group", "sg"),
    penalize_env = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
                     TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
}

make_scenarios <- function() {
  scenario <- function(id, example, p = 600L, rho = 0.3, sigma = c(1, 1),
                       n_main = 12L, n_interaction = 10L) {
    list(id = id, example = example, n = 600L, p = p, q = 5L, rho = rho,
         sigma = sigma, pi = c(0.5, 0.5), n_main = n_main,
         n_interaction = n_interaction, n_binary = 2L)
  }

  sizes <- list(baseline = c(16L, 12L), sparse = c(8L, 6L),
                main_only = c(12L, 0L), interaction_heavy = c(4L, 20L))
  settings <- list()
  for (name in names(sizes)) {
    for (rho in c(0.3, 0.7)) {
      id <- paste0("ex1_", name, "_r", round(rho * 10))
      settings[[id]] <- scenario(id, 1L, rho = rho, n_main = sizes[[name]][1],
                                 n_interaction = sizes[[name]][2])
    }
  }
  for (p in c(30L, 400L, 600L, 800L)) {
    id <- paste0("ex2_p", p)
    settings[[id]] <- scenario(id, 2L, p = p)
  }
  for (noise in c(0.5, 1, 2)) {
    id <- paste0("ex3_sigma", noise)
    settings[[id]] <- scenario(id, 3L, sigma = rep(noise, 2L))
  }
  settings[["ex4"]] <- scenario("ex4", 4L)
  settings[["ex5"]] <- scenario("ex5", 5L)
  settings
}

ar1_normal <- function(n, d, rho) {
  x <- matrix(rnorm(n * d), nrow = n)
  for (j in seq_len(d)[-1L]) {
    x[, j] <- rho * x[, j - 1L] + sqrt(1 - rho^2) * x[, j]
  }
  x
}

make_layout <- function(p, q) {
  block_size <- q + 1L
  gene <- seq_len(p * block_size)
  block <- matrix(gene, nrow = block_size)
  list(p = p, q = q, block_size = block_size, block = block, gene = gene,
       main = block[1L, ], interaction = as.vector(block[-1L, , drop = FALSE]),
       env = length(gene) + seq_len(q), dimension = length(gene) + q)
}

make_design <- function(X, E, layout) {
  G <- matrix(0, nrow(X), length(layout$gene))
  G[, layout$main] <- X
  for (j in seq_len(layout$q)) {
    G[, layout$block[j + 1L, ]] <- X * E[, j]
  }
  list(G = G, E = E, A = cbind(G, E), layout = layout)
}

simulate_data <- function(scenario, n_test, support_mode = "independent", overlap = NULL) {
  p <- scenario$p
  q <- scenario$q
  stopifnot(p >= scenario$n_main, q >= scenario$n_binary,
            scenario$n_interaction <= q * scenario$n_main,
            length(scenario$pi) == 2L, length(scenario$sigma) == 2L,
            all(scenario$pi > 0), abs(sum(scenario$pi) - 1) < 1e-8,
            all(scenario$sigma > 0), abs(scenario$rho) < 1)
  support_mode <- match.arg(support_mode, c("independent", "shared"))
  layout <- make_layout(p, q)
  sample_support <- function() {
    main <- sample.int(p, scenario$n_main)
    possible <- as.vector(layout$block[-1L, main, drop = FALSE])
    interaction <- possible[sample.int(length(possible), scenario$n_interaction)]
    c(layout$main[main], interaction, layout$env)
  }

  phi <- matrix(0, layout$dimension, 2L)
  support <- if (is.null(overlap)) NULL else {
    overlap_supports(layout, scenario$n_main, scenario$n_interaction, overlap)
  }
  if (is.null(support)) nonzero <- sample_support()
  for (k in 1:2) {
    if (!is.null(support)) {
      nonzero <- support[[k]]
    } else if (k == 2L && support_mode == "independent") {
      nonzero <- sample_support()
    }
    phi[nonzero, k] <- (3 - 2 * k) * runif(length(nonzero), 0.4, 0.8)
  }
  binary <- sample.int(q, scenario$n_binary)

  draw <- function(n) {
    X <- ar1_normal(n, p, scenario$rho)
    E <- ar1_normal(n, q, scenario$rho)
    E[, binary] <- 1 * (E[, binary, drop = FALSE] > 0)
    data <- make_design(X, E, layout)
    data$z <- sample.int(2L, n, replace = TRUE, prob = scenario$pi)
    mu <- data$A %*% phi
    data$y <- mu[cbind(seq_len(n), data$z)] + rnorm(n, sd = scenario$sigma[data$z])
    data
  }

  list(train = draw(scenario$n), test = draw(n_test),
       truth = list(phi = phi, sigma = scenario$sigma, pi = scenario$pi,
                    binary = binary,
                    overlap = c(main = sum(rowSums(phi[layout$main, ] != 0) == 2L),
                                interaction = sum(rowSums(phi[layout$interaction, ] != 0) == 2L))))
}

# Construct the requested overlap between the two nonzero sets.
overlap_supports <- function(layout, n_main, n_interaction, overlap) {
  stopifnot(length(overlap) == 2L, all(is.finite(overlap)),
            all(overlap >= 0), all(overlap == floor(overlap)),
            overlap[1L] <= n_main, overlap[2L] <= n_interaction,
            overlap[2L] <= layout$q * overlap[1L],
            2L * n_main - overlap[1L] <= layout$p,
            2L * n_interaction - overlap[2L] <= layout$q * (2L * n_main - overlap[1L]))
  take <- function(x, n) x[sample.int(length(x), n)]
  common_genes <- take(seq_len(layout$p), overlap[1L])
  pool_genes <- setdiff(seq_len(layout$p), common_genes)
  unique_count <- n_main - overlap[1L]
  first_genes <- take(pool_genes, unique_count)
  second_genes <- take(setdiff(pool_genes, first_genes), unique_count)
  interaction_ids <- function(genes) as.vector(layout$block[-1L, genes, drop = FALSE])
  common_pool <- interaction_ids(common_genes)
  common_interactions <- take(common_pool, overlap[2L])
  left <- setdiff(common_pool, common_interactions)
  need <- n_interaction - overlap[2L]
  first_exclusive <- interaction_ids(first_genes)
  second_exclusive <- interaction_ids(second_genes)
  common_to_first <- max(0L, need - length(first_exclusive))
  common_to_second <- max(0L, need - length(second_exclusive))
  stopifnot(common_to_first + common_to_second <= length(left))
  first_private <- c(take(first_exclusive, need - common_to_first),
                     take(left, common_to_first))
  second_private <- c(take(second_exclusive, need - common_to_second),
                      take(setdiff(left, first_private), common_to_second))
  list(c(layout$main[c(common_genes, first_genes)], common_interactions, first_private, layout$env),
       c(layout$main[c(common_genes, second_genes)], common_interactions, second_private, layout$env))
}

l2 <- function(x) sqrt(sum(x^2))

subgroup_weights <- function(z, K) {
  w <- matrix(0, length(z), K)
  w[cbind(seq_along(z), z)] <- 1
  w
}

regression_loglik <- function(data, state, fixed_z = NULL) {
  K <- length(state$pi)
  mu <- data$A %*% state$phi
  log_gaussian <- sweep(mu, 1L, data$y, "-")
  log_gaussian <- sweep(log_gaussian, 2L, state$sigma, "/")
  log_joint <- sweep(-0.5 * (log(2 * pi) + log_gaussian^2), 2L,
                     log(state$pi) - log(state$sigma), "+")
  if (!is.null(fixed_z)) {
    return(list(loglik = sum(log_joint[cbind(seq_along(fixed_z), fixed_z)]),
                weights = subgroup_weights(fixed_z, K)))
  }

  row_max <- log_joint[, 1L]
  for (k in seq_len(K)[-1L]) row_max <- pmax(row_max, log_joint[, k])
  centered <- exp(log_joint - row_max)
  total <- rowSums(centered)
  list(loglik = sum(row_max + log(total)), weights = centered / total)
}

safe_qr_coef <- function(factor, y) {
  result <- as.vector(qr.coef(factor, y))
  result[is.na(result)] <- 0
  result
}

pca_scores <- function(X, components) {
  X <- sweep(X, 2L, colMeans(X), "-")
  rank <- min(components, nrow(X) - 1L, ncol(X))
  width <- min(rank + 5L, nrow(X), ncol(X))
  basis <- qr.Q(qr(X %*% matrix(rnorm(ncol(X) * width), ncol(X))))
  for (i in 1:2) basis <- qr.Q(qr(X %*% crossprod(X, basis)))
  small_svd <- svd(crossprod(basis, X), nu = rank, nv = 0L)
  sweep(basis %*% small_svd$u, 2L, small_svd$d[seq_len(rank)], "*")
}

cluster_kmeans <- function(x, K) {
  partition <- function(x) {
    stats::kmeans(x, centers = K, nstart = 10L,
                  iter.max = 100L, algorithm = "Lloyd")$cluster
  }
  x <- as.matrix(x)
  cluster <- partition(x)
  if (min(tabulate(cluster, K)) >= 2L) return(cluster)
  partition(apply(x, 2L, rank, ties.method = "average"))
}

initial_memberships <- function(data, K, schemes, pc_count) {
  if (K == 1L) return(list(single = rep.int(1L, length(data$y))))
  y <- data$y
  centered_y <- y - mean(y)
  quantile_groups <- function(x) {
    as.integer(1 + floor((rank(x, ties.method = "first") - 1) * K / length(x)))
  }
  env_scores <- if (any(schemes %in% c("response_env", "response_env_rank"))) {
    pca_scores(data$E * centered_y, 1L)
  }
  memberships <- lapply(schemes, function(scheme) {
    switch(scheme,
           response = cluster_kmeans(y, K),
           quantile = quantile_groups(y),
           design_pc = cluster_kmeans(pca_scores(data$A, pc_count), K),
           response_pc = cluster_kmeans(pca_scores(data$A * centered_y, pc_count), K),
           response_env = cluster_kmeans(env_scores, K),
           response_env_rank = quantile_groups(env_scores),
           stop("Unknown initialization scheme: ", scheme))
  })
  setNames(memberships, schemes)
}

ridge_state <- function(data, z, K, control, sigma_min) {
  phi <- matrix(0, data$layout$dimension, K)
  sigma <- numeric(K)
  for (k in seq_len(K)) {
    rows <- which(z == k)
    G <- data$G[rows, , drop = FALSE]
    E <- data$E[rows, , drop = FALSE]
    y <- data$y[rows]
    env <- qr(E)
    G_partial <- qr.resid(env, G)
    y_partial <- qr.resid(env, y)
    ridge <- max(1e-8, control$ridge_fraction * mean(rowSums(G_partial^2)))
    if (ncol(G) > nrow(G)) {
      kernel <- tcrossprod(G_partial)
      diag(kernel) <- diag(kernel) + ridge
      factor <- chol(kernel)
      b <- crossprod(G_partial, backsolve(factor, forwardsolve(t(factor), y_partial)))
    } else {
      gram <- crossprod(G_partial)
      diag(gram) <- diag(gram) + ridge
      factor <- chol(gram)
      b <- backsolve(factor, forwardsolve(t(factor), crossprod(G_partial, y_partial)))
    }
    residual <- y - as.vector(G %*% b)
    alpha <- safe_qr_coef(env, residual)
    phi[, k] <- c(b, alpha)
    sigma[k] <- max(sigma_min, sqrt(mean((residual - E %*% alpha)^2)))
  }
  list(phi = phi, sigma = sigma, pi = tabulate(z, K) / length(z))
}

prepare_starts <- function(data, K, control, needed = NULL) {
  schemes <- if (is.null(needed)) control$init_schemes else needed
  sigma_min <- residual_floor(data$y, control)
  groups <- initial_memberships(data, K, schemes, control$init_pcs)
  viable <- vapply(groups, function(z) min(tabulate(z, K)) >= 2L, logical(1L))
  groups <- groups[viable]
  if (length(groups) == 0L) stop("No starting partition has at least two rows per component.")
  states <- lapply(groups, ridge_state, data = data, K = K, control = control,
                   sigma_min = sigma_min)
  loglik <- vapply(states, function(state) regression_loglik(data, state)$loglik, numeric(1L))
  list(groups = groups, states = states, ranked = names(sort(loglik, decreasing = TRUE)))
}

residual_floor <- function(y, control) {
  max(1e-8, control$sigma_floor * stats::sd(y))
}

null_state <- function(data, z, K, penalize_env, control) {
  phi <- matrix(0, data$layout$dimension, K)
  sigma <- numeric(K)
  for (k in seq_len(K)) {
    rows <- which(z == k)
    y <- data$y[rows]
    if (!penalize_env) {
      E <- data$E[rows, , drop = FALSE]
      alpha <- safe_qr_coef(qr(E), y)
      phi[data$layout$env, k] <- alpha
      y <- y - E %*% alpha
    }
    sigma[k] <- max(residual_floor(data$y, control), sqrt(mean(y^2)))
  }
  list(phi = phi, sigma = sigma, pi = tabulate(z, K) / length(z))
}

mcp_value <- function(x, lambda, s) {
  if (is.infinite(s)) return(lambda * sum(abs(x)))
  z <- pmin(abs(x), s * lambda)
  sum(lambda * z - z^2 / (2 * s))
}

penalty_value <- function(phi, layout, reg) {
  if (reg$type == "individual") {
    rows <- if (reg$penalize_env) seq_len(nrow(phi)) else layout$gene
    return(mcp_value(phi[rows, , drop = FALSE], reg$lambda1, reg$s))
  }
  groups <- matrix(phi[layout$gene, , drop = FALSE], nrow = layout$block_size)
  value <- mcp_value(sqrt(colSums(groups^2)), reg$lambda_group, reg$s)
  if (reg$type == "sg") value <- value + mcp_value(groups[-1L, ], reg$lambda2, reg$s)
  value
}

soft_threshold <- function(x, threshold) sign(x) * pmax(abs(x) - threshold, 0)

# Apply the sparse-group proximal map to each gene block.
sparse_group_prox <- function(g, group_cut, interaction_cut, heredity_min) {
  soft <- g
  soft[-1L, ] <- soft_threshold(g[-1L, , drop = FALSE], interaction_cut)
  norm <- sqrt(colSums(soft^2))
  result <- sweep(soft, 2L, pmax(1 - group_cut / pmax(norm, 1e-300), 0), "*")
  if (heredity_min <= 0) return(result)

  repair <- which(abs(result[1L, ]) < heredity_min &
                    colSums(result[-1L, , drop = FALSE] != 0) > 0)
  if (length(repair) == 0L) return(result)

  a <- group_cut[repair]
  main_input <- abs(g[1L, repair])
  main_sign <- ifelse(g[1L, repair] < 0, -1, 1)
  main_only <- pmax(main_input - a, 0)
  direction <- soft[-1L, repair, drop = FALSE]
  t <- sqrt(colSums(direction^2))
  lo <- t * 0
  hi <- t
  for (iteration in seq_len(30L)) {
    r <- (lo + hi) / 2
    below <- r * (1 + a / sqrt(heredity_min^2 + r^2)) < t
    lo[below] <- r[below]
    hi[!below] <- r[!below]
  }
  r <- (lo + hi) / 2
  loss_difference <- 0.5 * ((heredity_min - main_input)^2 -
                             (main_only - main_input)^2 + r^2 - 2 * t * r) +
    a * (sqrt(heredity_min^2 + r^2) - main_only)
  with_interaction <- loss_difference < 0

  result[-1L, repair] <- sweep(direction, 2L, (r / t) * with_interaction, "*")
  result[1L, repair] <- main_sign * ifelse(with_interaction, heredity_min, main_only)
  result
}

mcp_majorizing_step <- function(b, gradient, curvature, layout, reg) {
  g <- b - gradient / curvature
  if (reg$type == "individual") {
    cut <- pmax(reg$lambda1 - abs(b) / reg$s, 0) / curvature
    return(soft_threshold(g, cut))
  }
  old <- matrix(b, nrow = layout$block_size)
  group_cut <- pmax(reg$lambda_group - sqrt(colSums(old^2)) / reg$s, 0) / curvature
  individual_cut <- pmax(reg$lambda2 - abs(old[-1L, , drop = FALSE]) / reg$s, 0) / curvature
  as.vector(sparse_group_prox(matrix(g, nrow = layout$block_size), group_cut,
                              individual_cut, reg$heredity_min))
}

# Profile out the environmental main effects by weighted QR.
fit_weighted <- function(data, phi, w, sigma, reg, control) {
  layout <- data$layout
  design <- if (reg$penalize_env) data$A else data$G
  scale_w <- sqrt(w / length(w)) / sigma
  y_weighted <- scale_w * data$y
  env <- if (reg$penalize_env) NULL else qr(scale_w * data$E)
  project <- function(x) if (is.null(env)) x else qr.resid(env, x)

  beta <- phi[seq_len(ncol(design))]
  residual <- project(scale_w * (as.vector(design %*% beta) - data$y))
  curvature <- max(1e-8, sum(scale_w^2))
  work <- integer()
  refresh <- TRUE
  for (iteration in seq_len(control$m_max)) {
    full_scan <- refresh || ((iteration - 1L) %% control$scan_every == 0L)
    if (full_scan) {
      gradient_all <- as.vector(crossprod(design, scale_w * residual))
      proposal <- mcp_majorizing_step(beta, gradient_all, curvature, layout, reg)
      used <- (beta[layout$gene] != 0) | (proposal[layout$gene] != 0)
      groups <- which(colSums(matrix(used, nrow = layout$block_size)) > 0L)
      columns <- as.vector(layout$block[, groups, drop = FALSE])
      if (reg$penalize_env) columns <- c(columns, layout$env)
      if (!length(columns)) break
      if (!identical(columns, work)) {
        work <- columns
        X_work <- project(scale_w * design[, work, drop = FALSE])
      }
    }
    gradient <- if (full_scan) gradient_all[work] else as.vector(crossprod(X_work, residual))
    old <- beta[work]
    repeat {
      new <- mcp_majorizing_step(old, gradient, curvature, layout, reg)
      change <- new - old
      movement <- as.vector(X_work %*% change)
      if (sum(movement^2) <= curvature * sum(change^2) * (1 + 1e-10)) break
      curvature <- 2 * curvature
    }

    beta[work] <- new
    residual <- residual + movement
    small_step <- curvature * l2(change) <= control$m_tol * (1 + l2(new))
    if (small_step && full_scan) break
    refresh <- small_step
    curvature <- max(1e-8, curvature / 1.25)
  }

  if (reg$penalize_env) return(beta)
  alpha <- safe_qr_coef(env, y_weighted - scale_w * as.vector(design %*% beta))
  c(beta, alpha)
}

fit_em <- function(data, start, reg, control, fixed_z = NULL, max_iter = control$em_max) {
  sigma_min <- residual_floor(data$y, control)
  state <- start
  if (reg$heredity_min > 0) {
    G <- data$layout$gene
    b <- matrix(state$phi[G, , drop = FALSE], nrow = data$layout$block_size)
    b <- sparse_group_prox(b, rep(0, ncol(b)), 0, reg$heredity_min)
    state$phi[G, ] <- b
  }
  likelihood <- regression_loglik(data, state, fixed_z)
  objective <- likelihood$loglik / length(data$y) - penalty_value(state$phi, data$layout, reg)
  trace <- numeric(max_iter + 1L)
  trace[1L] <- objective
  raw_trace <- trace
  raw_trace[1L] <- likelihood$loglik / length(data$y)
  inner <- c(steps = 0L, capped = 0L, fallback = 0L, kept = 0L, calls = 0L)
  coefficient_solver <- if (is.null(control$coefficient_solver)) fit_weighted else control$coefficient_solver
  converged <- FALSE

  for (iteration in seq_len(max_iter)) {
    w <- likelihood$weights
    n_weighted <- colSums(w)
    if (any(n_weighted <= 1e-10)) stop("A component has effectively zero posterior mass.")
    updated <- state
    updated$pi <- colMeans(w)
    for (k in seq_along(state$pi)) {
      proposal <- coefficient_solver(data, state$phi[, k], w[, k], state$sigma[k], reg, control)
      tallies <- attr(proposal, "inner")
      if (!is.null(tallies)) inner <- inner + tallies
      updated$phi[, k] <- proposal
      residual <- data$y - as.vector(data$A %*% updated$phi[, k])
      updated$sigma[k] <- max(sigma_min, sqrt(sum(w[, k] * residual^2) / n_weighted[k]))
    }
    likelihood <- regression_loglik(data, updated, fixed_z)
    new_objective <- likelihood$loglik / length(data$y) -
      penalty_value(updated$phi, data$layout, reg)
    improvement <- new_objective - objective
    if (improvement < -1e-8 * (1 + abs(objective))) {
      stop("The penalized EM objective decreased.")
    }
    change <- max(l2(updated$phi - state$phi) / (1 + l2(state$phi)),
                  max(abs(updated$sigma - state$sigma) / (1 + state$sigma)),
                  max(abs(updated$pi - state$pi)))
    trace[iteration + 1L] <- new_objective
    raw_trace[iteration + 1L] <- likelihood$loglik / length(data$y)
    state <- updated
    objective <- new_objective
    if (change <= control$em_tol && abs(improvement) <= control$em_tol^2) {
      converged <- TRUE
      break
    }
  }

  state$loglik <- likelihood$loglik
  state$posterior <- likelihood$weights
  state$cluster <- if (is.null(fixed_z)) max.col(likelihood$weights, ties.method = "first") else fixed_z
  state$trace <- trace[seq_len(iteration + 1L)]
  state$raw_trace <- raw_trace[seq_len(iteration + 1L)]
  state$inner <- inner
  state$iterations <- iteration
  state$converged <- converged
  state
}

gradient_reference <- function(data, start, penalize_env, fixed_z) {
  w <- regression_loglik(data, start, fixed_z)$weights
  gradient <- matrix(0, if (penalize_env) ncol(data$A) else ncol(data$G), ncol(w))
  if (penalize_env) design <- data$A else design <- data$G
  for (k in seq_len(ncol(w))) {
    w_sqrt <- sqrt(w[, k])
    residual <- w_sqrt * data$y
    if (!penalize_env) residual <- qr.resid(qr(w_sqrt * data$E), residual)
    variance <- max(sum(residual^2) / sum(w[, k]), start$sigma[k]^2)
    gradient[, k] <- crossprod(design, w_sqrt * residual) / (nrow(w) * variance)
  }
  gradient
}

make_grid <- function(data, start, spec, control, fixed_z = NULL) {
  layout <- data$layout
  gradient <- gradient_reference(data, start, spec$penalize_env, fixed_z)
  group_norm <- sqrt(colSums(matrix(gradient[layout$gene, , drop = FALSE],
                                    nrow = layout$block_size)^2))
  ref1 <- if (spec$penalty == "individual") max(abs(gradient)) else {
    max(group_norm) / sqrt(layout$block_size)
  }
  ref2 <- max(abs(gradient[layout$interaction, , drop = FALSE]))
  rel1 <- if (spec$penalty == "sg") control$sg_lambda1_rel else control$lambda1_rel
  lambda1 <- if (is.null(control$lambda1)) pmax(ref1, 1e-8) * rel1 else control$lambda1
  lambda2 <- 0
  if (spec$penalty == "sg") {
    lambda2 <- if (is.null(control$lambda2)) pmax(ref2, 1e-8) * control$lambda2_rel else control$lambda2
  }
  expand.grid(lambda1 = sort(unique(lambda1), decreasing = TRUE),
              lambda2 = sort(unique(lambda2), decreasing = TRUE),
              s = sort(unique(control$s)))
}

regularization <- function(spec, grid_row, layout, control) {
  list(type = spec$penalty, penalize_env = spec$penalize_env,
       lambda1 = grid_row$lambda1, lambda2 = grid_row$lambda2,
       lambda_group = sqrt(layout$block_size) * grid_row$lambda1,
       s = grid_row$s, heredity_min = if (spec$penalty == "sg") control$heredity_min else 0)
}

pilot_start <- function(data, z, K, reg, control, fixed = FALSE) {
  control$coefficient_solver <- NULL
  layout <- data$layout
  start <- null_state(data, z, K, reg$penalize_env, control)
  # Screen genes for initialization and use the full design for the final fit.
  all_groups <- seq_len(layout$p)
  groups <- all_groups
  if (control$pilot_genes < layout$p) {
    gradient <- gradient_reference(data, start, reg$penalize_env, z)
    ranked <- lapply(seq_len(K), function(k) {
      G <- matrix(gradient[layout$gene, k], nrow = layout$block_size)
      utils::head(order(colSums(G^2), decreasing = TRUE), control$pilot_genes)
    })
    groups <- sort(unique(unlist(ranked)))
  }
  columns <- c(as.vector(layout$block[, groups, drop = FALSE]), layout$env)
  reduced <- data
  reduced$layout <- make_layout(length(groups), layout$q)
  reduced$A <- data$A[, columns, drop = FALSE]
  reduced$G <- reduced$A[, reduced$layout$gene, drop = FALSE]
  start$phi <- start$phi[columns, , drop = FALSE]

  convex <- reg
  convex$s <- Inf
  sparse <- fit_em(reduced, start, convex, control, fixed_z = z, max_iter = 1L)
  fixed_z <- if (fixed) z else NULL
  pilot <- fit_em(reduced, sparse, reg, control, fixed_z, max_iter = control$pilot_em)
  phi <- matrix(0, layout$dimension, K)
  phi[columns, ] <- pilot$phi
  pilot$phi <- phi
  pilot
}

fit_criteria <- function(fit, data, spec, control) {
  layout <- data$layout
  n <- length(data$y)
  K <- length(fit$pi)
  penalized <- if (spec$penalize_env) seq_len(layout$dimension) else layout$gene
  active <- abs(fit$phi[penalized, , drop = FALSE]) > control$selection_tol
  selected <- colSums(active)
  model_space <- if (spec$penalty == "individual") {
    lchoose(length(penalized), selected)
  } else {
    active_groups <- vapply(seq_len(K), function(k) {
      sum(colSums(matrix(active[, k], nrow = layout$block_size)) > 0)
    }, integer(1L))
    space <- lchoose(layout$p, active_groups)
    if (spec$penalty == "sg" && control$heredity_min > 0) {
      active_int <- colSums(active[layout$interaction, , drop = FALSE])
      space <- space + lchoose(layout$q * active_groups, active_int)
    } else if (spec$penalty == "sg") {
      space <- space + lchoose(layout$block_size * active_groups, selected)
    }
    space
  }
  unpenalized <- if (spec$penalize_env) 0 else layout$q * K
  df <- sum(selected) + unpenalized + K + (K - 1L)
  loglik <- fit$loglik
  bic <- -2 * loglik + df * log(n)
  w <- fit$posterior[fit$posterior > 0]
  entropy <- -sum(w * log(w))
  data.frame(df = df, loglik = loglik,
             EBIC = bic + 2 * control$ebic_gamma * sum(model_space),
             AIC = -2 * loglik + 2 * df, BIC = bic, ICL = bic + 2 * entropy)
}

fit_oracle_support <- function(data, truth, control) {
  K <- ncol(truth$phi)
  phi <- matrix(0, nrow(truth$phi), K)
  sigma <- numeric(K)
  for (k in seq_len(K)) {
    rows <- which(data$z == k)
    selected <- which(truth$phi[, k] != 0)
    model <- stats::lm.fit(data$A[rows, selected, drop = FALSE], data$y[rows])
    phi[selected, k] <- ifelse(is.na(model$coefficients), 0, model$coefficients)
    sigma[k] <- max(residual_floor(data$y, control), sqrt(mean(model$residuals^2)))
  }
  fit <- list(phi = phi, sigma = sigma, pi = tabulate(data$z, K) / length(data$z),
              cluster = data$z, converged = TRUE, iterations = 0L)
  result <- regression_loglik(data, fit, data$z)
  fit$loglik <- result$loglik
  fit$posterior <- result$weights
  fit
}

fit_method <- function(method, train, K, control, starts = NULL,
                       oracle_support = FALSE, truth = NULL) {
  catalog <- method_table()
  index <- match(method, catalog$method)
  if (is.na(index)) stop("Unknown method: ", method)
  spec <- catalog[index, , drop = FALSE]
  fixed_z <- NULL
  if (spec$membership == "single") K <- 1L

  if (spec$membership == "Oracle") {
    fixed_z <- train$z
    if (is.null(fixed_z) || min(tabulate(fixed_z, K)) < 2L) {
      stop("Oracle requires observed labels with at least two rows per component.")
    }
    if (oracle_support) {
      if (is.null(truth)) stop("oracle_support requires the true coefficient support.")
      fit <- fit_oracle_support(train, truth, control)
      criteria <- fit_criteria(fit, train, spec, control)
      tuning <- cbind(data.frame(lambda1 = NA_real_, lambda2 = NA_real_, s = NA_real_),
                      criteria, start = "true_support", converged = TRUE,
                      iterations = 0L, selected = TRUE, error = NA_character_)
      return(list(model = fit, tuning = tuning))
    }
    start_name <- "true_labels"
    start <- null_state(train, fixed_z, K, spec$penalize_env, control)
  } else {
    if (is.null(starts)) {
      needed <- if (spec$membership == "KM") control$km_features else NULL
      starts <- prepare_starts(train, K, control, needed)
    }
    if (spec$membership == "KM") {
      start_name <- control$km_features
      fixed_z <- starts$groups[[start_name]]
      if (is.null(fixed_z)) stop("The requested K-means partition is too small.")
    } else {
      start_name <- starts$ranked[1L]
    }
    start <- starts$states[[start_name]]
    if (spec$membership != "EM" || K == 1L) {
      start <- null_state(train, starts$groups[[start_name]], K, spec$penalize_env, control)
    }
  }

  grid <- make_grid(train, start, spec, control, fixed_z)
  if ((spec$membership == "EM" && K > 1L) || spec$membership == "Oracle") {
    pilot_partitions <- list(true_labels = fixed_z)
    if (spec$membership == "EM") {
      shortlist <- utils::head(starts$ranked, control$n_starts)
      if (control$n_starts > 1L && "response_env_rank" %in% starts$ranked &&
          !("response_env_rank" %in% shortlist)) {
        shortlist[length(shortlist)] <- "response_env_rank"
      }
      pilot_partitions <- starts$groups[shortlist]
    }
    lambda1 <- unique(grid$lambda1)
    lambda2 <- unique(grid$lambda2)
    pilot_row <- list(lambda1 = lambda1[ceiling(0.75 * length(lambda1))],
                      lambda2 = lambda2[ceiling(length(lambda2) / 2)], s = grid$s[1L])
    pilot_reg <- regularization(spec, pilot_row, train$layout, control)
    pilots <- lapply(pilot_partitions, function(z) {
      tryCatch(pilot_start(train, z, K, pilot_reg, control, fixed = !is.null(fixed_z)),
               error = function(e) NULL)
    })
    scores <- vapply(pilots, function(fit) {
      if (is.null(fit)) -Inf else utils::tail(fit$trace, 1L)
    }, numeric(1L))
    if (any(is.finite(scores))) {
      best <- which.max(scores)
      start <- pilots[[best]]
      start_name <- names(pilots)[best]
    } else if (is.null(fixed_z)) {
      start <- null_state(train, starts$groups[[start_name]], K, spec$penalize_env, control)
    }
  }

  warm <- start
  best_fit <- NULL
  best_ebic <- Inf
  selected <- NA_integer_
  rows <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    if (i == 1L || grid$lambda2[i] != grid$lambda2[i - 1L] || grid$s[i] != grid$s[i - 1L]) {
      warm <- start
    }
    candidate <- grid[i, , drop = FALSE]
    reg <- regularization(spec, candidate, train$layout, control)
    if (!identical(warm, start)) {
      objective <- function(state) {
        state$loglik / length(train$y) - penalty_value(state$phi, train$layout, reg)
      }
      if (!is.null(start$loglik) && objective(start) > objective(warm)) warm <- start
    }
    fit <- tryCatch(fit_em(train, warm, reg, control, fixed_z), error = identity)
    if (inherits(fit, "error")) {
      rows[[i]] <- cbind(candidate, df = NA_real_, loglik = NA_real_, EBIC = NA_real_,
                         AIC = NA_real_, BIC = NA_real_, ICL = NA_real_, start = start_name,
                         converged = FALSE, iterations = NA_integer_,
                         error = conditionMessage(fit))
      warm <- start
      next
    }
    criteria <- fit_criteria(fit, train, spec, control)
    rows[[i]] <- cbind(candidate, criteria, start = start_name, converged = fit$converged,
                       iterations = fit$iterations, error = NA_character_)
    if (is.null(best_fit) || criteria$EBIC < best_ebic) {
      best_fit <- fit
      best_ebic <- criteria$EBIC
      selected <- i
    }
    if (any(fit$phi[train$layout$gene, , drop = FALSE] != 0)) warm <- fit else warm <- start
  }

  tuning <- do.call(rbind, rows)
  tuning$selected <- seq_len(nrow(tuning)) == selected
  if (is.null(best_fit)) stop("All grid fits failed: ", paste(unique(tuning$error), collapse = " | "))
  list(model = best_fit, tuning = tuning, initial = start)
}
