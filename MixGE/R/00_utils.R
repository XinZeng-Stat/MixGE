seq_log <- function(minn, maxn, length.out) {
  exp(seq(log(minn), log(maxn), length.out = length.out))
}

log_sum_exp <- function(x) {
  xmax <- max(x)
  xmax + log(sum(exp(x - xmax)))
}

log_sum_exp_mat <- function(log_mat) {
  n <- nrow(log_mat)
  res <- numeric(n)
  for (i in 1:n) {
    xmax <- max(log_mat[i, ])
    res[i] <- xmax + log(sum(exp(log_mat[i, ] - xmax)))
  }
  res
}

align_labels <- function(phi_est, sigma_est, prob_est, member_est,
                         phi_true, K) {
  if (K == 1) {
    return(list(phi = phi_est, sigma = sigma_est, prob = prob_est,
                member = member_est, perm = 1L))
  }
  if (K > 6) {
    warning("K > 6, label alignment skipped via enumeration (too many permutations)")
    return(list(phi = phi_est, sigma = sigma_est, prob = prob_est,
                member = member_est, perm = 1:K))
  }

  perms <- gtools::permutations(K, K)
  best_sse <- Inf
  best_perm <- 1:K

  for (i in 1:nrow(perms)) {
    perm <- perms[i, ]
    sse <- sum((phi_est[perm, , drop = FALSE] - phi_true)^2)
    if (!is.finite(sse)) next
    if (sse < best_sse) {
      best_sse <- sse
      best_perm <- perm
    }
  }

  phi_aligned <- phi_est[best_perm, , drop = FALSE]
  sigma_aligned <- sigma_est[best_perm]
  prob_aligned <- prob_est[best_perm]
  member_aligned <- integer(length(member_est))
  for (k in 1:K) {
    member_aligned[member_est == best_perm[k]] <- k
  }

  list(phi = phi_aligned, sigma = sigma_aligned, prob = prob_aligned,
       member = member_aligned, perm = best_perm)
}

result_table <- function(r_mean, r_std) {
  n <- dim(r_mean)[1]
  p <- dim(r_mean)[2]
  r <- matrix(" ", n, p)
  for (i in 1:n) {
    for (j in 1:p) {
      r[i, j] <- sprintf("%.3f(%.3f)", r_mean[i, j], r_std[i, j])
    }
  }
  r
}

format_metric_output <- function(df, digits = 3) {
  out <- df
  integer_cols <- c(
    "scenario", "sim_id", "n_reps", "seed", "K", "K_hat",
    "TP", "FP", "FN", "TN", "TP_main", "FP_main", "TP_inter", "FP_inter",
    "n_iter"
  )
  for (nm in names(out)) {
    if (!is.numeric(out[[nm]])) next
    x <- out[[nm]]
    if (nm %in% integer_cols) {
      out[[nm]] <- ifelse(is.na(x), NA_character_, as.character(as.integer(round(x))))
    } else {
      out[[nm]] <- ifelse(is.na(x), NA_character_, sprintf(paste0("%.", digits, "f"), x))
    }
  }
  out
}
