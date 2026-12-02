"""1D wave equation: u_tt = c^2 * u_xx, 0 < x < L, 0 < t < T.
Initial conditions u(x,0) = sin(pi x / L), u_t(x,0) = 0.
Boundaries u(0,t) = u(L,t) = 0.
Exact solution: u = cos(pi c t / L) * sin(pi x / L).
Scheme: explicit, second order in time and space. Stable if C = c*dt/dx <= 1.
"""
import numpy as np

c, L, T = 1.0, 1.0, 2.0
N = 50
dx = L / N
x = np.linspace(0, L, N + 1)


def exact(t):
    return np.cos(np.pi * c * t / L) * np.sin(np.pi * x / L)
def solve(dt):
    C2 = (c * dt / dx) ** 2
    steps = int(round(T / dt))
    u_prev = np.sin(np.pi * x / L)
    u = u_prev.copy()
    # First step from u_t(x,0) = 0
    u[1:-1] = u_prev[1:-1] + 0.5 * C2 * (u_prev[2:] - 2 * u_prev[1:-1] + u_prev[:-2])
    for _ in range(steps - 1):
        u_next = np.zeros_like(u)
        u_next[1:-1] = (2 * u[1:-1] - u_prev[1:-1]
                        + C2 * (u[2:] - 2 * u[1:-1] + u[:-2]))
        u_prev, u = u, u_next
    return u, steps * dt


if __name__ == "__main__":
    print(f"dx = {dx}, T = {T}")
    print("Stability check, C = c*dt/dx must be <= 1")
    for dt in [0.5 * dx, 1.0 * dx, 1.05 * dx]:
        u, t_end = solve(dt)
        err = np.max(np.abs(u - exact(t_end)))
        print(f"  C={c*dt/dx:.2f}  max error={err:.2e}")
