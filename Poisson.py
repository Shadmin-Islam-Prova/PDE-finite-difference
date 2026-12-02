"""2D Poisson equation: u_xx + u_yy = f(x, y) on 0 < x < 1, 0 < y < 1.
f(x, y) = -2 pi^2 sin(pi x) sin(pi y). u = 0 on all four sides.
Solution: u = sin(pi x) * sin(pi y)."""
import numpy as np

N = 40
h = 1.0 / N
x = np.linspace(0, 1, N + 1)
y = np.linspace(0, 1, N + 1)
X, Y = np.meshgrid(x, y)


def f(X, Y):
    return -2 * np.pi**2 * np.sin(np.pi * X) * np.sin(np.pi * Y)


def exact():
    return np.sin(np.pi * X) * np.sin(np.pi * Y)


def solve():
    n = N - 1
    idx = lambda i, j: (j - 1) * n + (i - 1)
    A = np.zeros((n * n, n * n))
    b = np.zeros(n * n)
    for j in range(1, N):
        for i in range(1, N):
            k = idx(i, j)
            A[k, k] = -4.0
            for di, dj in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                ii, jj = i + di, j + dj
                if 1 <= ii <= N - 1 and 1 <= jj <= N - 1:
                    A[k, idx(ii, jj)] = 1.0
            b[k] = h**2 * f(x[i], y[j])
    sol = np.linalg.solve(A, b)
    u = np.zeros((N + 1, N + 1))
    for j in range(1, N):
        for i in range(1, N):
            u[j, i] = sol[idx(i, j)]
    return u


if __name__ == "__main__":
    u = solve()
    err = np.max(np.abs(u - exact()))
    print(f"N = {N}, h = {h:.4f}")
    print(f"max error = {err:.2e}")
