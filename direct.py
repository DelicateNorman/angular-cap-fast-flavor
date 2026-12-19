"""Independent finite quadrature: full signed 4x4 response. Diagnostic only."""

import numpy as np
from scipy.optimize import brentq


def sample(n, order):
    M = 4.0**n
    c = np.sqrt(0.75)
    k = 5 / 3 * np.sqrt(M)
    nodes, weights = np.polynomial.legendre.leggauss(order)
    t, r = np.meshgrid(nodes, nodes)
    t, r = t.flatten(), r.flatten()
    prob = np.outer(weights, weights).flatten() / 4
    x = c / k + 0.75 * M ** (-0.75) * t
    y = 10 / 3 * M ** (-0.25) * r
    z = np.sqrt(1 - x * x - y * y)
    X = -1 + (1 + t) / M
    Y = np.sqrt(1 - X * X) * np.cos(np.pi * r)
    Z = np.sqrt(1 - X * X) * np.sin(np.pi * r)
    core = np.array([x, y, z])
    other = np.array([x, y, -z])
    pole = np.array([X, Y, Z])
    # Recover probabilities from the constraints, not the closed forms.
    columns = np.array([[1, v[0] @ prob, v[2] @ prob] for v in (core, other, pole)]).T
    mass = np.linalg.solve(columns, [1.0, 0.0, 0.5])
    v = np.hstack([core, other, pole])
    u = np.vstack([np.ones(v.shape[1]), v])
    V = np.hstack([u, np.array([1, -1, 1, 1])[:, None] * u])
    w = np.kron(np.r_[mass, -mass], prob)

    def D(loss):
        gamma = c - loss / np.sqrt(M)
        h = w / (k * V[1] - 1j * gamma)
        d = np.eye(4) - (V * h) @ V.T @ np.diag([1, -1, -1, -1])
        return np.linalg.det(d)

    root = brentq(lambda x: D(x).real, 1.15, 1.25, xtol=1e-12)
    if abs(D(root)) > 2e-11 or min(mass) <= 0:
        raise ArithmeticError("residual")
    return root


for n in [6, 8, 10, 12, 16, 20]:
    a = sample(n, 16)
    b = sample(n, 36)
    if abs(a - b) > 1e-7:
        raise ArithmeticError("quadrature")
    print("4^%d" % n, "scaled trial losses (16,36)", f"{a:.10f}", f"{b:.10f}")
