args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else "convergence_100"
reps <- if (length(args) >= 2L) as.integer(args[2L]) else 100L
mode <- if (length(args) >= 3L) args[3L] else "run"
value <- if (length(args) >= 4L) as.integer(args[4L]) else 1L
stopifnot(reps > 0L, mode %in% c("run", "prepare", "worker", "collect"), value > 0L)
prepare <- mode %in% c("prepare", "run")
if (prepare) stopifnot(!file.exists(out), dir.create(out, recursive = TRUE))

source("R/main.R")
source("R/revision_function.R")
source("R/02_dgp.R", encoding = "UTF-8")
scenario <- read.csv("R/sim_scheme.csv", encoding = "UTF-8")[2L, ]
grid <- list(lambda1 = exp(seq(log(0.01), log(0.06), length.out = 6))[3L],
             lambda2 = exp(seq(log(0.01), log(0.06), length.out = 4))[3L], s = 3)
control <- revision_control()
control$init_schemes <- c("response", "design_pc")
control$em_max <- 400L
control$em_tol <- 0.003
control$admm_max <- 250L
control$admm_relaxation <- 1.6
control$admm_warm_dual <- TRUE

RNGkind("L'Ecuyer-CMRG")
streams <- if (!prepare) readRDS(file.path(out, "rng_streams.rds")) else if (length(args) >= 5L) {
  readRDS(args[5L])
} else {
  invisible(runif(1L))
  result <- vector("list", reps)
  result[[1L]] <- .Random.seed
  for (i in seq_len(reps)[-1L]) result[[i]] <- parallel::nextRNGStream(result[[i - 1L]])
  result
}
stopifnot(length(streams) == reps)
if (prepare) {
  saveRDS(streams, file.path(out, "rng_streams.rds"))
  dput(list(scenario = scenario, penalty = grid, replicates = reps, workers = value,
            control = control[setdiff(names(control), "coefficient_solver")],
            R = R.version.string, platform = R.version$platform,
            machine = Sys.getenv("PROCESSOR_IDENTIFIER")), file.path(out, "settings.R"))
}
settings <- dget(file.path(out, "settings.R"))
stopifnot(identical(settings$control, control[setdiff(names(control), "coefficient_solver")]))

# Generate Gaussian predictors using the AR(1) recursion.
draw_ar1 <- function(n, mu, Sigma) {
  d <- length(mu)
  rho <- Sigma[1L, 2L]
  z <- matrix(rnorm(n * d), n, d)
  for (j in 2:d) z[, j] <- rho * z[, j - 1L] + sqrt(1 - rho^2) * z[, j]
  sweep(z, 2L, mu, "+")
}

replicate_fit <- function(i) {
  assign(".Random.seed", streams[[i]], envir = .GlobalEnv)
  d <- dgp_gmr(n_ = scenario$n, p = scenario$p, q = scenario$q, K = scenario$K,
               mixture_props = c(scenario$pi1, scenario$pi2), rho = scenario$rho,
               signal = scenario$signal, n_main = scenario$n_main,
               n_interactions = scenario$n_interactions,
               sigma_k = c(scenario$sigma1, scenario$sigma2), n_tes = 200L, seed = NULL,
               normal_draw = draw_ar1)
  layout <- make_layout(d$p, d$q)
  order <- c(as.integer(outer((0:d$q) * d$p, seq_len(d$p), "+")), d$idx_env)
  train <- cache_kernel(make_design(d$X, d$E, layout))
  train$y <- d$Y
  test <- make_design(d$X_tes, d$E_tes, layout)
  stopifnot(identical(train$A, d$A[, order]), identical(test$A, d$A_tes[, order]))
  truth <- list(phi = t(d$phi1_all[, order]), pi = d$prob, sigma = d$sigma)
  mu <- test$A %*% truth$phi
  risk <- data.frame(replication = i,
                     marginal = rmse(as.vector(mu %*% truth$pi), d$Y_tes),
                     known_label = rmse(mu[cbind(seq_len(nrow(mu)), d$comp_tes)], d$Y_tes))
  reg <- regularization(method_table()[1L, ], grid, layout, control)
  groups <- initial_memberships(train, scenario$K, control$init_schemes, control$init_pcs)
  fits <- lapply(names(groups), function(scheme) {
    id <- data.frame(replication = i, start = scheme)
    tryCatch({
      z <- groups[[scheme]]
      stopifnot(min(tabulate(z, scenario$K)) >= 2L)
      pilot <- pilot_start(train, z, scenario$K, reg, control)
      timed <- fit_with_timing(fit_em(train, pilot, reg, control))
      fit <- timed$fit
      list(metrics = cbind(id, error = NA_character_, audit_fit(fit, timed$elapsed)),
           trace = cbind(id, iteration = seq_along(fit$trace) - 1L,
                         penalized = fit$trace, ordinary = fit$raw_trace))
    }, error = function(e) {
      metrics <- audit_fit(list(iterations = NA_integer_, converged = FALSE,
                                 trace = NA_real_, raw_trace = NA_real_,
                                 inner = setNames(rep(NA_real_, 5L),
                                                  c("calls", "steps", "capped", "fallback", "kept"))), NA_real_)
      metrics$penalized_decreases <- metrics$raw_decreases <- NA_integer_
      list(metrics = cbind(id, error = conditionMessage(e), metrics), trace = NULL)
    })
  })
  result <- list(risk = risk, metrics = do.call(rbind, lapply(fits, "[[", "metrics")),
                 traces = do.call(rbind, lapply(fits, "[[", "trace")))
  saveRDS(result, file.path(out, sprintf("replication_%03d.rds", i)))
  invisible(NULL)
}

if (mode %in% c("run", "worker")) {
  stopifnot(value <= min(reps, settings$workers))
  ids <- seq.int(value, reps, by = settings$workers)
  paths <- file.path(out, sprintf("replication_%03d.rds", ids))
  invisible(lapply(ids[!file.exists(paths)], replicate_fit))
}
if (mode %in% c("run", "collect")) {
  batches <- lapply(file.path(out, sprintf("replication_%03d.rds", seq_len(reps))), readRDS)
  for (name in c("metrics", "traces", "risk")) {
    write.csv(do.call(rbind, lapply(batches, "[[", name)),
              file.path(out, paste0(name, ".csv")), row.names = FALSE)
  }
  message("Results written to ", normalizePath(out))
}
