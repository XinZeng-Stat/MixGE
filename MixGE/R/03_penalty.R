St <- function(x, lambda) {
  sign(x) * pmax(abs(x) - lambda, 0)
}

mcp <- function(x, lambda, gamma = 3) {
  x_up <- (abs(x) <= gamma * lambda) * St(x, lambda) / (1 - 1 / gamma) +
    (abs(x) > gamma * lambda) * x
  x_up
}

scad <- function(x, lambda, gamma = 3.7) {
  x_up <- (abs(x) <= 2 * lambda) * St(x, lambda) +
    (abs(x) > 2 * lambda) * (abs(x) <= gamma * lambda) *
    St(x, gamma * lambda / (gamma - 1)) / (1 - 1 / (gamma - 1)) +
    (abs(x) > gamma * lambda) * x
  x_up
}

mcp.d <- function(x, lambda, gamma = 3) {
  ax <- abs(x)
  sign(x) * pmax(lambda - ax / gamma, 0)
}

scad.d <- function(x, lambda, gamma = 3.7) {
  x0 <- abs(x)
  d <- (x0 <= lambda) * lambda +
    (x0 <= gamma * lambda) * (x0 > lambda) * (gamma * lambda - x0) / (gamma - 1)
  sign(x) * d
}

mcp.d.pos <- function(t, lambda, gamma = 3) {
  pmax(lambda - t / gamma, 0)
}

scad.d.pos <- function(t, lambda, gamma = 3.7) {
  ifelse(t <= lambda, lambda,
         ifelse(t <= gamma * lambda, (gamma * lambda - t) / (gamma - 1), 0))
}

update_D_group <- function(a, lambda1, penalty = "grMCP",
                           kappa = 3, tol = 1e-6, maxit = 10000, eta = 0.5) {
  q <- length(a) - 1

  if (!is.finite(lambda1) || lambda1 < 0) stop("lambda1 must be nonnegative")
  if (lambda1 == 0) return(a)

  if (sqrt(sum(a^2)) <= lambda1 * sqrt(q + 1)) {
    return(rep(0, q + 1))
  }

  h <- a
  for (it in 1:maxit) {
    h0 <- h
    hn <- sqrt(sum(h0^2))
    hn <- max(hn, 1e-12)

    if (penalty == "grLasso") {
      d <- sqrt(q + 1) * lambda1
    } else if (penalty == "grMCP") {
      d <- mcp.d.pos(hn, sqrt(q + 1) * lambda1, gamma = kappa)
    } else if (penalty == "grSCAD") {
      d <- scad.d.pos(hn, sqrt(q + 1) * lambda1, gamma = kappa)
    } else {
      stop("Unknown group penalty")
    }

    h_new <- a / (1 + d / hn)
    h <- (1 - eta) * h0 + eta * h_new

    rel <- sqrt(mean((h - h0)^2)) / (sqrt(mean(h0^2)) + 1e-12)
    if (rel < tol) break
  }
  if (it == maxit) warning("update_D_group: maxit reached")

  h
}

update_D_sgmcp <- function(g, lambda1, lambda2 = lambda1,
                           kappa = 3, tol = 1e-6, maxit = 10000, eta = 0.5) {
  q <- length(g) - 1

  if (any(is.na(g)) || any(!is.finite(g))) {
    return(rep(0, q + 1))
  }

  st_res <- St(g[2:(q + 1)], lambda2)
  tmp <- c(g[1], st_res)

  if (any(is.na(tmp))) {
    return(rep(0, q + 1))
  }

  if (sqrt(sum(tmp^2)) <= sqrt(q + 1) * lambda1) {
    return(rep(0, q + 1))
  }

  Omega <- c(1, which(abs(g[2:(q + 1)]) > lambda2) + 1)

  z <- rep(0, q + 1)
  z[Omega] <- g[Omega]

  for (it in 1:maxit) {
    z0 <- z
    zn <- sqrt(sum(z0^2))

    if (zn < 1e-12) {
      return(rep(0, q + 1))
    }

    d_group <- mcp.d.pos(zn, sqrt(q + 1) * lambda1, gamma = kappa)
    h_ind <- c(0, mcp.d(z0[-1], lambda2, gamma = kappa))

    denom <- 1 + d_group / (zn + 1e-12)
    z_new <- (g - h_ind) / denom

    z_new[-Omega] <- 0

    z <- (1 - eta) * z0 + eta * z_new

    rel <- sqrt(mean((z - z0)^2)) / (sqrt(mean(z0^2)) + 1e-12)
    if (rel < tol) break
  }
  if (it == maxit) warning("update_D_sgmcp: maxit reached")

  z
}
