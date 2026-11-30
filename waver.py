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
