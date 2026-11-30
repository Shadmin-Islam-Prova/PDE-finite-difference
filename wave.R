# 1D wave equation: u_tt = c^2 * u_xx, 0 < x < L, 0 < t < T
# Initial conditions u(x,0) = sin(pi x / L), u_t(x,0) = 0. Boundaries u = 0.
# Exact solution: u = cos(pi c t / L) * sin(pi x / L)
# Scheme: explicit, stable if C = c*dt/dx <= 1.

c_speed <- 1
L <- 1
T_end <- 2
N <- 50
dx <- L / N
x <- seq(0, L, length.out = N + 1)
n <- N + 1

exact <- function(t) cos(pi * c_speed * t / L) * sin(pi * x / L)

solve_wave <- function(dt) {
  C2 <- (c_speed * dt / dx)^2
  steps <- round(T_end / dt)
  u_prev <- sin(pi * x / L)
  u_prev[c(1, n)] <- 0
  u <- u_prev
 
 # First step, using u_t(x,0) = 0
  u[2:(n - 1)] <- u_prev[2:(n - 1)] +
    0.5 * C2 * (u_prev[3:n] - 2 * u_prev[2:(n - 1)] + u_prev[1:(n - 2)])
  for (s in seq_len(steps - 1)) {
    u_next <- rep(0, n)
    u_next[2:(n - 1)] <- 2 * u[2:(n - 1)] - u_prev[2:(n - 1)] +
      C2 * (u[3:n] - 2 * u[2:(n - 1)] + u[1:(n - 2)])
    u_prev <- u
    u <- u_next
  }
  list(u = u, t = steps * dt)
}

cat("Stability check, C = c*dt/dx must be <= 1\n")
for (dt in c(0.5 * dx, 1.0 * dx, 1.05 * dx)) {
  res <- solve_wave(dt)
  err <- max(abs(res$u - exact(res$t)))
  cat(sprintf("  C=%.2f  max error = %.2e\n", c_speed * dt / dx, err))
}
