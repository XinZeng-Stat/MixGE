entry <- grep("^--file=", commandArgs(FALSE), value = TRUE)
r_dir <- dirname(normalizePath(sub("^--file=", "", entry[1L]), mustWork = TRUE))
source(file.path(r_dir, "main.R"))
source(file.path(r_dir, "revision_function.R"))
source(file.path(r_dir, "clinical_function.R"))

opts <- list(input = "", out = "results/cohort", horizons = "", k_grid = "2",
             p = 600L, test_fraction = 0.25, resamples = 0L, seed = 61116L,
             tail = "stop", methods = "Proposed,sgMCP", k_criterion = "BIC")
for (arg in commandArgs(TRUE)) {
  if (arg == "--help") {
    cat(paste0("Rscript R/clinical_main.R --input=cohort.csv --horizons=365,730 --out=results/cohort\n",
               "See README.md for the cohort columns and the prespecified tail option.\n"))
    quit(save = "no")
  }
  eq <- regexpr("=", arg, fixed = TRUE)[1L]
  key <- substr(arg, 3L, eq - 1L)
  if (eq < 1L || !startsWith(arg, "--") || !key %in% names(opts)) stop("Unknown option: ", arg)
  value <- substr(arg, eq + 1L, nchar(arg))
  opts[[key]] <- if (is.numeric(opts[[key]])) as.numeric(value) else value
}
csv_values <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1L]])
horizons <- sort(unique(as.numeric(csv_values(opts$horizons))))
K_grid <- sort(unique(as.integer(csv_values(opts$k_grid))))
methods <- unique(csv_values(opts$methods))
catalog <- method_table()
stopifnot(length(horizons) > 0L, all(is.finite(horizons) & horizons > 0),
          length(K_grid) > 0L, all(K_grid %in% 1:4), length(methods) > 0L,
          all(methods %in% catalog$method[catalog$membership != "Oracle"]),
          opts$test_fraction > 0 && opts$test_fraction < 1, opts$tail %in% c("stop", "exponential"),
          is.finite(opts$p), opts$p >= 1, opts$p == trunc(opts$p),
          is.finite(opts$resamples), opts$resamples >= 0, opts$resamples == trunc(opts$resamples),
          opts$k_criterion %in% c("AIC", "BIC", "ICL"))

cohort <- read_cohort(opts$input)
dir.create(opts$out, recursive = TRUE, showWarnings = FALSE)
write_csv <- function(x, name) utils::write.csv(x, file.path(opts$out, paste0(name, ".csv")), row.names = FALSE)
control <- revision_control()
control$lambda1 <- NULL
control$lambda2 <- NULL
control$em_max <- 100L
dput(opts, file = file.path(opts$out, "settings.R"))

set.seed(opts$seed)
all_rows <- seq_len(nrow(cohort$data))
test_rows <- sort(sample(all_rows, size = max(1L, round(length(all_rows) * opts$test_fraction))))
train_rows <- setdiff(all_rows, test_rows)
stopifnot(length(train_rows) >= 2L * max(K_grid))
train <- cohort$data[train_rows, , drop = FALSE]
test <- cohort$data[test_rows, , drop = FALSE]
write_csv(data.frame(id = cohort$data$id, split = ifelse(all_rows %in% test_rows, "test", "train")),
          "split")
censoring <- censor_curve(train$time, train$event)
imputed <- donor_imputation(train$time, train$event, opts$tail)
scores <- list()
criteria <- list()
tuning <- list()
models <- list()
selected_K <- NULL

for (method in methods) {
  method_K <- if (catalog$membership[match(method, catalog$method)] == "single") 1L else K_grid
  fits <- lapply(method_K, function(K) {
    set.seed(opts$seed + K)
    fit_cohort_split(cohort, train_rows, opts$p, method, K, control, imputed)
  })
  ic <- do.call(rbind, lapply(seq_along(fits), function(k) {
    g <- fits[[k]]$tuning
    cbind(K = method_K[k], method = method, g[g$selected, c("AIC", "BIC", "ICL", "converged")])
  }))
  chosen <- which.min(ic[[opts$k_criterion]])
  ic$selected <- seq_len(nrow(ic)) == chosen
  criteria[[method]] <- ic
  model <- fits[[chosen]]
  models[[method]] <- model
  x <- cohort_matrix(test, model$genes, model$env, model$layout)
  survival <- predict_survival_mixture(model$fit, x$A, horizons)
  scores[[method]] <- cbind(method = method, K = method_K[chosen],
                            tail_imputations_train = imputed$tail_count,
                            brier_ipcw(test$time, test$event, survival, horizons, censoring))
  tuning[[method]] <- do.call(rbind, lapply(seq_along(fits), function(k) {
    cbind(method = method, K = method_K[k], fits[[k]]$tuning)
  }))
  if (method == "Proposed") selected_K <- method_K[chosen]
}
write_csv(do.call(rbind, scores), "test_brier")
write_csv(do.call(rbind, criteria), "training_k_selection")
write_csv(do.call(rbind, tuning), "training_tuning")
saveRDS(models, file.path(opts$out, "training_models.rds"))

if (!is.null(selected_K) && (opts$resamples > 0L || "subtype" %in% names(cohort$data))) {
  set.seed(opts$seed + 1000L)
  yy <- donor_imputation(cohort$data$time, cohort$data$event, opts$tail)
  descriptive <- fit_cohort_split(cohort, all_rows, opts$p, "Proposed",
                                 selected_K, control, yy)
  saveRDS(descriptive, file.path(opts$out, "descriptive_model.rds"))
  if ("subtype" %in% names(cohort$data)) {
    known <- !is.na(cohort$data$subtype) & nzchar(cohort$data$subtype)
    if (any(known)) {
      observed <- cohort$data$subtype[known]
      latent <- descriptive$fit$cluster[known]
      tab <- as.data.frame.matrix(table(latent, observed))
      write_csv(cbind(component = rownames(tab), tab), "subtype_cross_tabulation")
      write_csv(data.frame(matched_cases = sum(known), ARI = adjusted_rand(latent, observed)), "subtype_agreement")
    }
  }
  if (opts$resamples > 0L) {
    stability <- cohort_stability(cohort, descriptive, opts$p, selected_K,
                                  control, opts$tail, opts$resamples)
    write_csv(stability$effects, "effect_stability")
    write_csv(stability$fits, "resampling_diagnostics")
  }
}
