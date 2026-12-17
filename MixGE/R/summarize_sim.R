get_project_root <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg)) {
    return(dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = TRUE))))
  }

  wd <- normalizePath(getwd())
  if (file.exists(file.path(wd, "sim_scheme.csv"))) dirname(wd) else wd
}

PROJECT_ROOT <- get_project_root()

source(file.path(PROJECT_ROOT, "R", "00_utils.R"))

result_dir <- file.path(PROJECT_ROOT, "results", "simulation", "runs")
output_dir <- file.path(PROJECT_ROOT, "results", "simulation", "tables")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

scheme <- read.csv(file.path(PROJECT_ROOT, "R", "sim_scheme.csv"), encoding = "UTF-8")

all_summaries <- list()

for (sim_id in unique(scheme$sim_id)) {
  row <- scheme[scheme$sim_id == sim_id, ][1, ]
  p_val <- row$p
  result_file <- file.path(result_dir,
                           sprintf("sim%d_p%d_results.csv", sim_id, p_val))

  if (!file.exists(result_file)) next

  res <- read.csv(result_file, stringsAsFactors = FALSE)
  if ("rmse_y" %in% names(res) && !"RMSE_Y" %in% names(res)) {
    names(res)[names(res) == "rmse_y"] <- "RMSE_Y"
  }

  methods <- unique(res$method)
  numeric_cols <- setdiff(names(res), c("method", "seed"))

  for (col in numeric_cols) {
    res[[col]] <- as.numeric(res[[col]])
  }

  summary_list <- list()
  for (m in methods) {
    sub <- res[res$method == m, , drop = FALSE]
    if (nrow(sub) == 0) next

    mean_vec <- colMeans(sub[, numeric_cols, drop = FALSE], na.rm = TRUE)
    sd_vec <- apply(sub[, numeric_cols, drop = FALSE], 2, sd, na.rm = TRUE)

    summary_list[[m]] <- data.frame(
      method = m,
      scenario = row$scenario,
      sim_id = sim_id,
      description = row$description,
      n_reps = nrow(sub),
      t(mean_vec),
      stringsAsFactors = FALSE
    )
    names(summary_list[[m]])[(ncol(summary_list[[m]]) - length(numeric_cols) + 1):ncol(summary_list[[m]])] <-
      paste0(numeric_cols, "_mean")

    summary_list[[paste0(m, "_sd")]] <- data.frame(
      method = m,
      scenario = row$scenario,
      sim_id = sim_id,
      description = row$description,
      n_reps = nrow(sub),
      t(sd_vec),
      stringsAsFactors = FALSE
    )
    names(summary_list[[paste0(m, "_sd")]])[(ncol(summary_list[[paste0(m, "_sd")]]) - length(numeric_cols) + 1):ncol(summary_list[[paste0(m, "_sd")]])] <-
      paste0(numeric_cols, "_sd")
  }

  all_summaries[[as.character(sim_id)]] <- summary_list

  mean_rows <- do.call(rbind, summary_list[!grepl("_sd$", names(summary_list))])
  sd_rows <- do.call(rbind, summary_list[grepl("_sd$", names(summary_list))])

  out_mean <- file.path(output_dir,
                        sprintf("sim%d_p%d_mean.csv", sim_id, p_val))
  out_sd <- file.path(output_dir,
                       sprintf("sim%d_p%d_sd.csv", sim_id, p_val))
  write.csv(format_metric_output(mean_rows), out_mean, row.names = FALSE)
  write.csv(format_metric_output(sd_rows), out_sd, row.names = FALSE)
}

if (length(all_summaries)) {
  message("Summaries saved to ", output_dir)
} else {
  message("No simulation results found in ", result_dir)
}
