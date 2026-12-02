"""2D Laplace equation: u_xx + u_yy = 0 on 0 < x < 1, 0 < y < 1.
Boundaries: u(0,y) = 0, u(1,y) = 0, u(x,0) = 0, u(x,1) = sin(pi x).
Exact solution: u = sin(pi x) * sinh(pi y) / sinh(pi)."""
import numpy as np

N = 40                       # grid intervals in each direction
h = 1.0 / N
x = np.linspace(0, 1, N + 1)
y = np.linspace(0, 1, N + 1)
X, Y = np.meshgrid(x, y)     # X[j, i] = x_i, Y[j, i] = y_j


def exact():
    return np.sin(np.pi * X) * np.sinh(np.pi * Y) / np.sinh(np.pi)


def solve():
    n = N - 1                              # interior points per direction
    idx = lambda i, j: (j - 1) * n + (i - 1)   # i, j in 1..N-1
    A = np.zeros((n * n, n * n))
    b = np.zeros(n * n)
    u_top = np.sin(np.pi * x)              # boundary value at y = 1
    for j in range(1, N):
        for i in range(1, N):
            k = idx(i, j)
            A[k, k] = -4.0
            for di, dj in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                ii, jj = i + di, j + dj
                if 1 <= ii <= N - 1 and 1 <= jj <= N - 1:
                    A[k, idx(ii, jj)] = 1.0
                elif jj == N:              # top boundary
                    b[k] -= u_top[ii]
    sol = np.linalg.solve(A, b)
    u = np.zeros((N + 1, N + 1))
    u[-1, :] = u_top
    for j in range(1, N):
        for i in range(1, N):
            u[j, i] = sol[idx(i, j)]
    return u


if __name__ == "__main__":
    u = solve()
    err = np.max(np.abs(u - exact()))
    print(f"N = {N}, h = {h:.4f}")
    print(f"max error = {err:.2e}")
