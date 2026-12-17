read_cohort <- function(path) {
  cohort <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("id", "time", "event")
  E <- names(cohort)[startsWith(names(cohort), "E_")]
  G <- names(cohort)[startsWith(names(cohort), "G_")]
  stopifnot(all(required %in% names(cohort)), !anyDuplicated(names(cohort)),
            length(E) > 0L, length(G) > 0L, nrow(cohort) >= 20L,
            !anyNA(cohort$id), !anyDuplicated(cohort$id))
  numeric_names <- c("time", "event", E, G)
  if (!all(vapply(cohort[numeric_names], function(x) is.numeric(x) && all(is.finite(x)), logical(1L)))) {
    stop("time, event, E_ and G_ columns must contain finite numeric values.")
  }
  stopifnot(all(cohort$time > 0), all(cohort$event %in% c(0, 1)))
  list(data = cohort, genes = G, env = E)
}

donor_imputation <- function(time, event, tail = c("stop", "exponential")) {
  tail <- match.arg(tail)
  donors <- time[event == 1L]
  if (length(donors) < 2L) stop("The training data need at least two observed event times.")
  result <- time
  tail_count <- 0L
  for (i in which(event == 0L)) {
    available <- donors[donors > time[i]]
    if (length(available)) {
      result[i] <- available[sample.int(length(available), 1L)]
    } else {
      if (tail == "stop") {
        stop("A censored training time has no later donor. Specify the later-time model before running the analysis.")
      }
      threshold <- as.numeric(stats::quantile(donors, 0.75))
      mean_excess <- mean(donors[donors > threshold] - threshold)
      if (!is.finite(mean_excess) || mean_excess <= 0) stop("Cannot estimate the exponential tail from the training donors.")
      result[i] <- time[i] + stats::rexp(1L, rate = 1 / mean_excess)
      tail_count <- tail_count + 1L
    }
  }
  list(y = log(result), tail_count = tail_count)
}

cohort_matrix <- function(data, genes, env, layout) {
  make_design(as.matrix(data[, genes, drop = FALSE]), as.matrix(data[, env, drop = FALSE]), layout)
}

fit_cohort_split <- function(cohort, rows, p, method, K, control, imputed) {
  d <- cohort$data[rows, , drop = FALSE]
  gene_variance <- vapply(d[cohort$genes], stats::var, numeric(1L))
  genes <- head(names(sort(gene_variance[gene_variance > 0], decreasing = TRUE)), p)
  if (!length(genes)) stop("No gene varies in this training set.")
  layout <- make_layout(length(genes), length(cohort$env))
  data <- cache_kernel(cohort_matrix(d, genes, cohort$env, layout))
  data$y <- imputed$y
  result <- fit_method(method, data, K, control)
  list(fit = result$model, tuning = result$tuning, genes = genes, env = cohort$env,
       layout = layout, imputation_tail = imputed$tail_count)
}

# Estimate the censoring distribution by Kaplan-Meier.
censor_curve <- function(time, event) {
  points <- sort(unique(time))
  risk <- vapply(points, function(t) sum(time >= t), numeric(1L))
  censored <- vapply(points, function(t) sum(time == t & event == 0L), numeric(1L))
  survival <- c(1, cumprod(1 - censored / risk))
  evaluate <- function(t, left = FALSE) {
    index <- findInterval(t, points, left.open = left)
    survival[index + 1L]
  }
  list(at = evaluate, last_follow_up = max(time))
}

brier_ipcw <- function(validation_time, validation_event, survival, horizons, censoring) {
  summarize <- function(h) {
    t <- horizons[h]
    deaths <- validation_time <= t & validation_event == 1L
    later <- validation_time > t
    event_weights <- censoring$at(validation_time[deaths], left = TRUE)
    horizon_weight <- censoring$at(t)
    brier <- NA_real_
    if (t <= censoring$last_follow_up && horizon_weight > 0 && all(event_weights > 0)) {
      estimate <- survival[, h]
      brier <- (sum(estimate[deaths]^2 / event_weights) +
                  sum((1 - estimate[later])^2 / horizon_weight)) / length(estimate)
    }
    data.frame(horizon = t, brier_ipcw = brier, test_n = length(validation_time),
               observed_deaths = sum(deaths), followed_past_horizon = sum(later),
               censor_survival_training = horizon_weight)
  }
  do.call(rbind, lapply(seq_along(horizons), summarize))
}

all_permutations <- function(ids) {
  if (length(ids) == 1L) return(matrix(ids, nrow = 1L))
  do.call(rbind, lapply(ids, function(i) cbind(i, all_permutations(setdiff(ids, i)))))
}

match_on_anchors <- function(reference, candidate) {
  K <- ncol(reference)
  options <- all_permutations(seq_len(K))
  loss <- apply(options, 1L, function(columns) {
    sum((reference - candidate[, columns, drop = FALSE])^2)
  })
  options[which.min(loss), ]
}

term_names <- function(model) {
  terms <- vapply(model$genes, function(gene) c(gene, paste(gene, model$env, sep = ":")),
                  character(length(model$env) + 1L))
  c(as.vector(terms), model$env)
}

cohort_stability <- function(cohort, reference, p, K, control, tail, reps) {
  # Align refits by their fitted means on a common design.
  anchor <- cohort$data
  reference_A <- cohort_matrix(anchor, reference$genes, reference$env, reference$layout)$A
  reference_means <- reference_A %*% reference$fit$phi
  ref_names <- term_names(reference)
  selected <- which(abs(reference$fit$phi) > control$selection_tol, arr.ind = TRUE)
  coef <- matrix(NA_real_, nrow(selected), reps)
  log <- data.frame(resample = seq_len(reps), converged = NA, error = NA_character_)
  for (b in seq_len(reps)) {
    rows <- sample.int(nrow(anchor), floor(0.9 * nrow(anchor)))
    timed <- tryCatch({
      d <- anchor[rows, , drop = FALSE]
      imputed <- donor_imputation(d$time, d$event, tail)
      fit_cohort_split(cohort, rows, p, "Proposed", K, control, imputed)
    }, error = identity)
    if (inherits(timed, "error")) {
      log$error[b] <- conditionMessage(timed)
      next
    }
    design <- cohort_matrix(anchor, timed$genes, timed$env, timed$layout)$A
    perm <- match_on_anchors(reference_means, design %*% timed$fit$phi)
    terms <- match(ref_names[selected[, 1L]], term_names(timed))
    matched <- !is.na(terms)
    coef[, b] <- 0
    coef[matched, b] <- timed$fit$phi[cbind(terms[matched], perm[selected[matched, 2L]])]
    log$converged[b] <- timed$fit$converged
  }
  available <- is.na(log$error)
  rows <- lapply(seq_len(nrow(selected)), function(i) {
    estimate <- coef[i, available]
    chosen <- abs(estimate) > control$selection_tol
    value <- reference$fit$phi[selected[i, 1L], selected[i, 2L]]
    intervals <- if (length(estimate)) stats::quantile(estimate, c(0.025, 0.5, 0.975)) else rep(NA_real_, 3L)
    data.frame(term = ref_names[selected[i, 1L]], group = selected[i, 2L],
               estimate = value, selection_frequency = if (length(estimate)) mean(chosen) else NA_real_,
               sign_agreement_given_selection = if (any(chosen)) mean(sign(estimate[chosen]) == sign(value)) else NA_real_,
               descriptive_q025 = intervals[1L], descriptive_median = intervals[2L],
               descriptive_q975 = intervals[3L], valid_resamples = sum(available),
               row.names = NULL)
  })
  list(effects = if (length(rows)) do.call(rbind, rows) else data.frame(),
       fits = log)
}
