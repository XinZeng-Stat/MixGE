script_directory <- function() {
  if (sys.nframe() > 1L) {
    frames <- rev(sys.frames())
    for (f in frames) {
      if (!is.null(f$ofile)) return(dirname(normalizePath(f$ofile, mustWork = TRUE)))
    }
  }
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1L]), mustWork = TRUE)))
  getwd()
}

project_dir <- script_directory()
source(file.path(project_dir, "function.R"), local = TRUE)
source(file.path(project_dir, "measure.R"), local = TRUE)

default_control <- function() {
  list(
    # NULL penalty grids are scaled by the training gradient.
    lambda1 = NULL,
    lambda2 = NULL,
    lambda1_rel = c(1.80, 1.15, 0.73, 0.47, 0.30, 0.20),
    sg_lambda1_rel = c(2.00, 1.30, 0.85, 0.55, 0.36, 0.24),
    lambda2_rel = c(1.10, 0.60, 0.33),
    s = 3,
    ebic_gamma = 0.5,
    heredity_min = 0.02,
    selection_tol = 1e-6,
    sigma_floor = 0.06,
    init_schemes = c("response", "quantile", "design_pc", "response_pc",
                     "response_env", "response_env_rank"),
    init_pcs = 3L,
    ridge_fraction = 0.2,
    km_features = "response_pc",
    n_starts = 3L,
    pilot_genes = 20L,
    pilot_em = 12L,
    em_max = 120L,
    em_tol = 1e-3,
    m_max = 24L,
    m_tol = 5e-5,
    scan_every = 5L
  )
}

default_config <- function() {
  list(
    example = "1",
    scenario = "first",
    methods = NULL,
    reps = 1L,
    seed = 20261116L,
    n_test = 600L,
    support_mode = "independent",
    prediction = "marginal",
    oracle_support = FALSE,
    K_grid = 1:4,
    quick = FALSE,
    output_dir = "results",
    control = default_control()
  )
}

default_methods <- function(example) {
  if (example == 4L) return(c("Proposed", "MCP", "grMCP", "sgMCP", "Oracle"))
  if (example == 5L) return("Proposed")
  c("Proposed", "KM_MCP", "KM_grMCP", "KM_sgMCP", "gmr_MCP", "gmr_grMCP", "Oracle")
}

select_scenarios <- function(config, scenarios) {
  if (!config$example %in% c(as.character(1:5), "all")) stop("Choose --example=1 to 5 or all.")
  if (!config$scenario %in% c("first", "all")) {
    if (!config$scenario %in% names(scenarios)) stop("Unknown scenario. See --list.")
    return(scenarios[config$scenario])
  }
  if (config$example == "all") return(scenarios)
  subset <- Filter(function(x) x$example == as.integer(config$example), scenarios)
  if (config$scenario == "first") utils::head(subset, 1L) else subset
}

validate_config <- function(config) {
  whole <- function(x, lower) {
    length(x) > 0L && all(is.finite(x) & x >= lower & x == trunc(x))
  }
  control <- config$control
  stopifnot(whole(config$reps, 1), whole(config$seed, 0), whole(config$n_test, 1),
            whole(config$K_grid, 1), whole(control$em_max, 1),
            whole(control$m_max, 1), whole(control$n_starts, 1),
            whole(control$pilot_genes, 1), whole(control$pilot_em, 1),
            whole(control$scan_every, 1),
            whole(control$init_pcs, 1),
            length(control$s) > 0L, all(is.finite(control$s) & control$s > 0),
            is.finite(control$ebic_gamma), control$ebic_gamma >= 0, control$ebic_gamma <= 1,
            is.finite(control$selection_tol), control$selection_tol > 0,
            is.finite(control$heredity_min), control$heredity_min >= 0,
            control$heredity_min == 0 || control$heredity_min > control$selection_tol,
            is.finite(control$sigma_floor), control$sigma_floor > 0,
            is.finite(control$ridge_fraction), control$ridge_fraction > 0,
            is.finite(control$em_tol), control$em_tol > 0,
            is.finite(control$m_tol), control$m_tol > 0,
            config$prediction %in% c("marginal", "given_z"),
            config$support_mode %in% c("independent", "shared"),
            length(control$init_schemes) > 0L,
            control$km_features %in% c("response", "design_pc", "response_pc", "response_env"))
  for (name in c("lambda1", "lambda2", "lambda1_rel", "sg_lambda1_rel", "lambda2_rel")) {
    values <- control[[name]]
    if (!is.null(values) && (!length(values) || any(!is.finite(values) | values < 0))) {
      stop("Invalid penalty grid: ", name)
    }
  }
  unknown <- setdiff(config$methods, method_table()$method)
  if (length(unknown)) stop("Unknown method: ", paste(unknown, collapse = ", "))
}

quick_settings <- function(scenarios, config) {
  scenarios <- lapply(scenarios, function(scenario) {
    scenario$n <- min(600L, scenario$n)
    scenario$p <- min(30L, scenario$p)
    scenario
  })
  config$n_test <- min(600L, config$n_test)
  config$control$lambda1_rel <- c(1.15, 0.60, 0.30)
  config$control$sg_lambda1_rel <- c(1.30, 0.65, 0.36)
  config$control$lambda2_rel <- c(1.00, 0.55)
  config$control$em_max <- min(75L, config$control$em_max)
  config$control$m_max <- min(20L, config$control$m_max)
  list(scenarios = scenarios, config = config)
}

main <- function(config = default_config()) {
  validate_config(config)
  all_scenarios <- make_scenarios()
  scenarios <- select_scenarios(config, all_scenarios)
  if (config$quick) {
    quick <- quick_settings(scenarios, config)
    scenarios <- quick$scenarios
    config <- quick$config
  }
  control <- config$control
  K_grid <- sort(unique(config$K_grid))
  if (any(vapply(scenarios, function(x) x$example == 5L && max(K_grid) > x$n %/% 2,
                 logical(1L)))) stop("K_grid needs at least two training rows per component.")
  dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(config$output_dir)) stop("Cannot create the output directory.")

  results <- list()
  tuning_rows <- list()
  K_rows <- list()
  failures <- list()
  for (scenario in scenarios) {
    methods <- if (is.null(config$methods)) default_methods(scenario$example) else unique(config$methods)
    known <- as.integer(length(scenario$pi))
    if (scenario$example == 5L && !identical(methods, "Proposed")) {
      stop("Example 5 evaluates the number of components with Proposed.")
    }
    for (replicate in seq_len(config$reps)) {
      scenario_number <- match(scenario$id, names(all_scenarios))
      data_seed <- (as.double(config$seed) + 100003 * scenario_number + replicate) %% 2147483647
      set.seed(data_seed)
      sim <- simulate_data(scenario, config$n_test, config$support_mode)
      id <- data.frame(scenario = scenario$id, replicate = replicate, data_seed = data_seed)

      start_cache <- new.env(parent = emptyenv())
      cached_starts <- function(K) {
        key <- as.character(K)
        if (!exists(key, start_cache, inherits = FALSE)) {
          set.seed((data_seed + 104729 * K) %% 2147483647)
          schemes <- unique(c(control$init_schemes, control$km_features))
          assign(key, prepare_starts(sim$train, K, control, schemes), start_cache)
        }
        get(key, start_cache, inherits = FALSE)
      }

      chosen_K <- list()
      for (method in methods) {
        catalog <- method_table()
        membership <- catalog$membership[match(method, catalog$method)]
        test_K <- if (scenario$example == 5L) K_grid else if (membership == "single") 1L else known
        for (K in test_K) {
          fit <- tryCatch({
            starts <- if (membership == "Oracle") NULL else cached_starts(K)
            fit_method(method, sim$train, K, control, starts,
                       config$oracle_support, sim$truth)
          }, error = identity)
          if (inherits(fit, "error")) {
            reason <- conditionMessage(fit)
            failures[[length(failures) + 1L]] <- cbind(id, method = method, K = K,
                                                       error = reason)
            next
          }
          tuning_rows[[length(tuning_rows) + 1L]] <- cbind(id, method = method, K = K, fit$tuning)
          if (scenario$example == 5L) {
            chosen_K[[length(chosen_K) + 1L]] <- cbind(K = K,
              fit$tuning[fit$tuning$selected, c("AIC", "BIC", "ICL"), drop = FALSE])
          } else {
            metrics <- measure_fit(fit$model, sim, control$selection_tol, config$prediction)
            results[[length(results) + 1L]] <- cbind(
              id, method = method, prediction = config$prediction, converged = fit$model$converged,
              as.data.frame(as.list(metrics)))
          }
        }
      }
      if (scenario$example == 5L && length(chosen_K) == length(K_grid)) {
        k_measures <- measure_k_selection(do.call(rbind, chosen_K), known)
        K_rows[[length(K_rows) + 1L]] <- cbind(id, k_measures)
      }
    }
  }

  scenario_rows <- lapply(scenarios, function(scenario) {
    with(scenario, data.frame(scenario = id, example = example, n = n, p = p, q = q,
                              rho = rho, sigma1 = sigma[1L], sigma2 = sigma[2L],
                              n_main = n_main, n_interaction = n_interaction))
  })
  output <- list(scenarios = do.call(rbind, scenario_rows))
  if (length(results)) {
    output$replicate_metrics <- do.call(rbind, results)
    output$summary <- summarize_metrics(output$replicate_metrics)
  }
  if (length(tuning_rows)) output$tuning <- do.call(rbind, tuning_rows)
  if (length(K_rows)) {
    output$k_selection <- do.call(rbind, K_rows)
    output$k_frequency <- summarize_k_selection(output$k_selection)
  }
  if (length(failures)) output$failures <- do.call(rbind, failures)
  for (name in names(output)) {
    utils::write.csv(output[[name]], file.path(config$output_dir, paste0(name, ".csv")),
                     row.names = FALSE, na = "NA")
  }
  dput(config, file = file.path(config$output_dir, "settings.R"))
  message("Results written to ", normalizePath(config$output_dir))
  invisible(output)
}

show_help <- function() {
  cat(paste(
    "Usage: Rscript main.R [options]",
    "  --list                           List scenarios and methods",
    "  --example=1                      1 to 5, or all",
    "  --scenario=first                  first, all, or the ID shown by --list",
    "  --methods=Proposed,Oracle         Default: the study's methods for the example",
    "  --reps=1 --seed=20261116 --n-test=600 --out=results",
    "  --quick                          Smaller data and grids for a smoke test",
    "  --k-grid=1,2,3,4                 Candidate component counts in Example 5",
    "  --support=independent             independent or shared true support",
    "  --prediction=marginal             marginal or given_z on an independent test set",
    "  --oracle-support                  Give Oracle both labels and true support",
    "  --lambda1=0.1,0.05 --lambda2=0.1,0.05 --s=3 --gamma=0.5",
    "  --heredity-min=0.02 --km-features=response_pc",
    "",
    sep = "\n"
  ))
}

parse_options <- function(args) {
  config <- default_config()
  split_values <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1L]])
  for (arg in args) {
    if (arg == "--quick") {
      config$quick <- TRUE
      next
    }
    if (arg == "--oracle-support") {
      config$oracle_support <- TRUE
      next
    }
    if (!startsWith(arg, "--") || !grepl("=", arg, fixed = TRUE)) {
      stop("Unknown option: ", arg, ". See --help.")
    }
    key <- sub("=.*$", "", substring(arg, 3L))
    value <- sub("^[^=]*=", "", arg)
    if (!nzchar(value)) stop("Empty value for --", key)
    switch(key,
      example = config$example <- value,
      scenario = config$scenario <- value,
      methods = config$methods <- split_values(value),
      reps = config$reps <- as.numeric(value),
      seed = config$seed <- as.numeric(value),
      "n-test" = config$n_test <- as.numeric(value),
      out = config$output_dir <- value,
      "k-grid" = config$K_grid <- as.numeric(split_values(value)),
      support = config$support_mode <- value,
      prediction = config$prediction <- value,
      lambda1 = config$control$lambda1 <- as.numeric(split_values(value)),
      lambda2 = config$control$lambda2 <- as.numeric(split_values(value)),
      s = config$control$s <- as.numeric(split_values(value)),
      gamma = config$control$ebic_gamma <- as.numeric(value),
      "heredity-min" = config$control$heredity_min <- as.numeric(value),
      "km-features" = config$control$km_features <- value,
      stop("Unknown option: --", key, ". See --help.")
    )
  }
  config
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if ("--help" %in% args) {
    show_help()
  } else if ("--list" %in% args) {
    cat("Scenarios\n", paste(names(make_scenarios()), collapse = "\n"),
        "\n\nMethods\n", paste(method_table()$method, collapse = "\n"), "\n", sep = "")
  } else {
    main(parse_options(args))
  }
}
