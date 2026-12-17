build_design <- function(X, E, p = ncol(X), q = ncol(E)) {
  n <- nrow(X)
  P_tot <- (q + 1) * p + q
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

  A
}
