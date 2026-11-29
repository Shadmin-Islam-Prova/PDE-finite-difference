"""1D heat equation: u_t = alpha * u_xx, 0 < x < L, t > 0.
Initial condition u(x,0) = sin(pi x / L). Boundaries u(0,t) = u(L,t) = 0.
Exact solution: u = exp(-alpha * pi^2 * t / L^2) * sin(pi x / L).
Schemes: explicit (FTCS), implicit (BTCS), Crank-Nicolson."""
import numpy as np

alpha, L, T = 1.0, 1.0, 0.1
N = 20                       # number of grid intervals
dx = L / N
x = np.linspace(0, L, N + 1)
m = N - 1                    # interior points
I = np.eye(m)
K = 2 * I - np.eye(m, k=1) - np.eye(m, k=-1)   # tridiagonal (-1, 2, -1)


def exact(t):
    return np.exp(-alpha * np.pi**2 * t / L**2) * np.sin(np.pi * x / L)


def solve(scheme, dt, u0=None):
    steps = int(round(T / dt))
    r = alpha * dt / dx**2
    u = np.sin(np.pi * x[1:-1] / L) if u0 is None else u0.copy()
    for _ in range(steps):
        if scheme == "explicit":
            u = (I - r * K) @ u
        elif scheme == "implicit":
            u = np.linalg.solve(I + r * K, u)
        elif scheme == "crank-nicolson":
            u = np.linalg.solve(I + 0.5 * r * K, (I - 0.5 * r * K) @ u)
    full = np.zeros(N + 1)
    full[1:-1] = u
    return full, steps * dt


if __name__ == "__main__":
    print(f"dx = {dx}, T = {T}")
    print("Stability check, explicit r = alpha*dt/dx^2 must be <= 0.5")
    print("  (a spike start is used, because a smooth sine hides the instability)")
    spike = np.zeros(m)
    spike[m // 2] = 1.0
    for dt in [0.001, 0.00125, 0.0015]:
        u, t_end = solve("explicit", dt, u0=spike)
        print(f"  explicit dt={dt:<8} r={alpha*dt/dx**2:.2f}  max |u|={np.max(np.abs(u)):.2e}")

    print("Accuracy at T, dt = 0.01 for implicit and Crank-Nicolson")
    for scheme in ["implicit", "crank-nicolson"]:
        u, t_end = solve(scheme, 0.01)
        err = np.max(np.abs(u - exact(t_end)))
        print(f"  {scheme:<15} max error={err:.2e}")
