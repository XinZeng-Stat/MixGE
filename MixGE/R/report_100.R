args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
read_result <- function(stem) read.csv(file.path(args[1L], paste0(stem, ".csv")))
fits <- read_result("metrics")
risk <- read_result("risk")
traces <- read_result("traces")
settings <- dget(file.path(args[1L], "settings.R"))
n <- settings$replicates
schemes <- c(response = "Response clustering", design_pc = "Design PCA")
ids <- expand.grid(replication = seq_len(n), start = names(schemes))
key <- function(d) paste(d$replication, d$start)
stopifnot(identical(sort(key(fits)), sort(key(ids))), identical(risk$replication, seq_len(n)),
          all(is.finite(risk$marginal)), all(is.finite(risk$known_label)),
          all(!fits$converged[!is.na(fits$error)]))
groups <- split(traces, key(traces))
drop_count <- function(x) sum(diff(x) < -1e-8 * (1 + abs(head(x, -1L))))
for (i in seq_len(nrow(fits))) {
  f <- fits[i, ]
  tr <- groups[[key(f)]]
  if (!is.na(f$error)) {
    stopifnot(is.null(tr))
    next
  }
  stopifnot(identical(tr$iteration, seq.int(0L, f$iterations)),
            isTRUE(all.equal(tail(tr$penalized, 1L), f$final_objective)),
            drop_count(tr$penalized) == f$penalized_decreases,
            drop_count(tr$ordinary) == f$raw_decreases,
            f$inner_calls == settings$scenario$K * f$iterations)
}

summary_iqr <- function(x, digits) {
  x <- x[is.finite(x)]
  if (!length(x)) return("--")
  stats <- unname(quantile(x, c(.5, .25, .75)))
  values <- formatC(stats, digits = digits, format = "f")
  sprintf("%s [%s, %s]", values[1L], values[2L], values[3L])
}
end_row <- function(...) paste(paste(..., sep = " & "), "\\\\")
tab_row <- function(scheme) {
  d <- subset(fits, start == scheme)
  end_row(schemes[[scheme]], sum(is.na(d$error)), sum(d$converged),
          paste0(sum(d$inner_capped, na.rm = TRUE), "/", sum(d$inner_calls, na.rm = TRUE)),
          sum(d$penalized_decreases > 0, na.rm = TRUE), sum(d$raw_decreases > 0, na.rm = TRUE),
          summary_iqr(d$iterations, 0L), summary_iqr(d$elapsed_s, 1L))
}
bench_row <- function(label, x) {
  end_row(label, sprintf("%.2f", mean(x)), sprintf("%.2f", sd(x)),
          paste(formatC(range(x), format = "f", digits = 2L), collapse = "--"))
}
paired <- reshape(fits[c("replication", "start", "final_objective")],
                  idvar = "replication", timevar = "start", direction = "wide")
diff_f <- with(paired, final_objective.response - final_objective.design_pc)
paired_n <- sum(is.finite(diff_f))
diff_f <- diff_f[is.finite(diff_f)]
gap <- 1e-4
stopifnot(paired_n > 0L)
stops <- if (all(fits$converged)) {
  sprintf("All %d fits meet the outer stopping rule.", nrow(fits))
} else {
  sprintf("Of %d fits, %d meet the outer stopping rule, %d reach the outer limit, and %d end with errors.",
          nrow(fits), sum(fits$converged),
          sum(!fits$converged & is.na(fits$error)), sum(!is.na(fits$error)))
}
inner <- if (all(fits$inner_capped == 0, na.rm = TRUE)) {
  sprintf("All %s ADMM calls meet both residual criteria within the inner limit.",
          format(sum(fits$inner_calls, na.rm = TRUE), big.mark = ","))
} else {
  sprintf("%s of %s ADMM calls stop at the limit with at least one residual criterion unmet.",
          format(sum(fits$inner_capped, na.rm = TRUE), big.mark = ","),
          format(sum(fits$inner_calls, na.rm = TRUE), big.mark = ","))
}
pen_fits <- sum(fits$penalized_decreases > 0, na.rm = TRUE)
raw_fits <- sum(fits$raw_decreases > 0, na.rm = TRUE)
raw_updates <- sum(fits$raw_decreases, na.rm = TRUE)
likelihood <- paste(if (pen_fits == 0L) "The penalized objective is nondecreasing within tolerance." else
                      sprintf("Fits with a decrease in the penalized objective beyond tolerance: %d.", pen_fits),
                    if (raw_fits == 1L && raw_updates == 1L) {
                      "The ordinary observed-data log-likelihood decreases once in one fit."
                    } else if (raw_fits == 0L) {
                      "The ordinary observed-data log-likelihood is nondecreasing within tolerance."
                    } else {
                      sprintf("The ordinary observed-data log-likelihood decreases in %d fits (%d updates in total).",
                              raw_fits, raw_updates)
                    })
comparison <- sprintf(paste0("The final objectives differ by more than $10^{-4}$ per observation in %d of %d pairs. ",
                             "Response clustering yields the higher objective in %d of these pairs and design PCA in %d. ",
                             "The median absolute difference is %.4f."),
                      sum(abs(diff_f) > gap), paired_n, sum(diff_f > gap), sum(diff_f < -gap), median(abs(diff_f)))
discussion <- paste("Different objective values show that the solution can depend on the initialization.",
                    "The stopping rules measure numerical convergence to the prescribed tolerances. The study gives no global optimality guarantee.")

writeLines(c("\\begin{revisionblock}",
             paste("Table~\\ref{tab:convergence-audit} summarizes the results.", stops, inner, likelihood),
             paste(comparison, discussion),
             "\\end{revisionblock}",
             "\\begin{table}[!htbp]", "\\centering\\color{red}",
             "\\renewcommand{\\baselinestretch}{1}\\small\\setlength{\\tabcolsep}{2.7pt}",
             "\\caption{\\revisiontext{Convergence and runtime over 100 data sets per initialization. Completed counts fits that return a solution. Outer stop counts fits that meet the outer tolerance. Inner limit reports calls that hit the ADMM limit without meeting both residual criteria, divided by all inner calls. Drop columns count fits with at least one decrease beyond tolerance. EM steps and time (seconds) are medians with interquartile ranges.}}",
             "\\label{tab:convergence-audit}",
             "\\begin{tabular}{@{}lrrrrrrr@{}}", "\\toprule",
             "Start & Completed & Outer stop & Inner limit & \\shortstack{Penalized\\\\drops} & \\shortstack{Ordinary\\\\drops} & EM steps & Time \\\\",
             "\\midrule", vapply(names(schemes), tab_row, ""), "\\bottomrule",
             "\\end{tabular}", "\\end{table}",
             "\\subsection{\\revisiontext{Prediction benchmarks with known parameters}}\\label{sec:oracle-risk}",
             "\\begin{revisionblock}",
             paste("Table~\\ref{tab:oracle-risk} reports a prediction benchmark on 200 new observations per replication.",
                   "Both rules use the generating regression coefficients. The marginal rule averages the true component means with the true mixture probabilities. The second rule uses each test subject's simulated group label and its true component mean.",
                   "The difference illustrates how much membership information matters for point prediction in this design. These benchmarks use known parameters and do not measure the accuracy of an estimated model."),
             "\\end{revisionblock}",
             "\\begin{table}[!htbp]", "\\centering\\color{red}",
             "\\renewcommand{\\baselinestretch}{1}\\small",
             "\\caption{\\revisiontext{Held-out response RMSE at the generating parameters across 100 baseline data sets. Each entry summarizes 100 test RMSEs, with 200 new observations per replicate.}}",
             "\\label{tab:oracle-risk}", "\\begin{tabular}{lrrr}", "\\toprule",
             "Prediction rule & Mean & SD & Range \\\\", "\\midrule",
             bench_row("True marginal mean (membership unknown)", risk$marginal),
             bench_row("True component mean (membership supplied)", risk$known_label),
             "\\bottomrule", "\\end{tabular}", "\\end{table}"), args[2L])

writeLines(paste(stops, inner, likelihood, comparison,
                 sprintf(paste0("The median full-design fit times are %.1f seconds for response clustering and %.1f seconds ",
                                "for design PCA. The times exclude initialization and penalty tuning."),
                         median(fits$elapsed_s[fits$start == "response"], na.rm = TRUE),
                         median(fits$elapsed_s[fits$start == "design_pc"], na.rm = TRUE))),
           file.path(args[3L], "convergence_response.tex"))
writeLines(sprintf(paste0("Supporting Information Table~S13 (Section~S4.2) illustrates the point directly. ",
                          "Across 100 baseline data sets with 200 held-out observations each, the mean test RMSE is %.2f ",
                          "for the marginal predictor and %.2f when the predictor is given the simulated test labels. ",
                          "Both rules use the true model parameters, so the difference reflects access to membership information in this design."),
                   mean(risk$marginal), mean(risk$known_label)),
           file.path(args[3L], "prediction_response.tex"))
