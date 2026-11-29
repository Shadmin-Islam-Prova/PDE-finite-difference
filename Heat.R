# 1D heat equation: u_t = alpha * u_xx, 0 < x < L, t > 0
# Initial condition u(x,0) = sin(pi x / L). Boundaries u(0,t) = u(L,t) = 0.
# Exact solution: u = exp(-alpha * pi^2 * t / L^2) * sin(pi x / L)
# Schemes: explicit (FTCS), implicit (BTCS), Crank-Nicolson.

alpha <- 1
L <- 1
T_end <- 0.1
N <- 20                      # grid intervals
dx <- L / N
x <- seq(0, L, length.out = N + 1)
m <- N - 1                   # interior points
I <- diag(m)
K <- 2 * I                   # tridiagonal (-1, 2, -1)
for (i in 1:(m - 1)) {
  K[i, i + 1] <- -1
  K[i + 1, i] <- -1
}

exact <- function(t) exp(-alpha * pi^2 * t / L^2) * sin(pi * x / L)

solve_heat <- function(scheme, dt, u0 = NULL) {
  steps <- round(T_end / dt)
  r <- alpha * dt / dx^2
  u <- if (is.null(u0)) sin(pi * x[2:N] / L) else u0
  for (s in seq_len(steps)) {
    u <- switch(scheme,
      "explicit"       = (I - r * K) %*% u,
      "implicit"       = solve(I + r * K, u),
      "crank-nicolson" = solve(I + 0.5 * r * K, (I - 0.5 * r * K) %*% u))
  }
  full <- rep(0, N + 1)
  full[2:N] <- as.vector(u)
  list(u = full, t = steps * dt)
}

# Stability check, explicit r = alpha*dt/dx^2 must be <= 0.5
# A spike start is used, because a smooth sine hides the instability.
spike <- rep(0, m)
spike[(m %/% 2) + 1] <- 1
cat("Stability check, explicit scheme\n")
for (dt in c(0.001, 0.00125, 0.0015)) {
  res <- solve_heat("explicit", dt, u0 = spike)
  cat(sprintf("  dt=%-8g r=%.2f  max |u| = %.2e\n",
              dt, alpha * dt / dx^2, max(abs(res$u))))
}

# Accuracy at T, dt = 0.01
cat("Accuracy at T, dt = 0.01\n")
for (scheme in c("implicit", "crank-nicolson")) {
  res <- solve_heat(scheme, 0.01)
  err <- max(abs(res$u - exact(res$t)))
  cat(sprintf("  %-15s max error = %.2e\n", scheme, err))
}
