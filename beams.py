"""Coplanar and spatial moment checks against direct finite-beam matrices."""

import numpy as np
from scipy.linalg import eig

rng = np.random.default_rng(301412)
J = np.diag([1.0, -1.0, -1.0, -1.0])


def group(a, num):
    direction = rng.normal(size=(num, 3))
    direction /= np.linalg.norm(direction, axis=1)[:, None]
    z = direction @ a
    root = np.sqrt(1 - a @ a + z * z)
    left, r = root + z, root - z
    v = np.vstack([a - left[:, None] * direction, a + r[:, None] * direction])
    w = rng.dirichlet(np.ones(num))
    p = np.r_[w * r / (left + r), w * left / (left + r)]
    if max(abs(p.sum() - 1), np.linalg.norm(p @ v - a)) > 1e-12:
        raise ArithmeticError("chord")
    return v, p


def run(a):
    s = 1 - a @ a
    H = np.eye(4)
    H[0, 1:] = H[1:, 0] = -a
    count = 0
    err = 0.0
    margin = 1.0
    for i in range(350):
        v, P = group(a, 2 + i % 3)
        w, N = group(a, 3 + i % 2)
        V = np.vstack([v, w])
        g = np.r_[P, -N]
        T = np.column_stack([np.ones(len(g)), V])
        e = rng.normal(size=3)
        e /= np.linalg.norm(e)
        K = 10 ** rng.uniform(-1.5, 1.5)
        mat = np.diag(V @ (K * e)) - (1 - V @ V.T) * g[None, :]
        om, U = eig(mat)
        for j in np.where(om.imag > 1e-5)[0]:
            count += 1
            gam = om[j].imag
            S = U[:, j]
            S /= np.sqrt(abs(S[: len(P)]) ** 2 @ P)
            p = T[: len(P)].T @ (P * S[: len(P)])
            n = T[len(P) :].T @ (N * S[len(P) :])
            q = p - n
            m = (p + n) / 2
            b = a @ e
            z = om[j] / K

            def F(p):
                return p[0] - a @ p[1:]

            def form(M, p):
                return np.vdot(p, M @ p).real

            err = max(
                err,
                abs(q[1:] @ e - z * q[0]),
                abs(m[1:] @ e - z * m[0] - F(q) / K),
                abs(np.vdot(q, J @ m).imag - gam),
                abs(form(J, q) / K - (V @ e) @ (g * abs(S) ** 2)),
            )
            C = np.conj(z) * (
                np.conj(m[0]) * F(q) + np.conj(q[0]) * F(m)
            ) - b * np.vdot(m, J @ q)
            bound = (
                form(H, m)
                + form(H, q) / 4
                + C.real
                + (abs(F(q)) ** 2 - s * form(J, q) / 2) / K
            )
            margin = min(margin, s - bound, np.sqrt(s) - gam)
            if s == 1:
                margin = min(margin, np.sqrt(K / (K + 2)) - gam)
    print(
        "mean",
        a[-1],
        "growing modes",
        count,
        "max error",
        f"{err:.3g}",
        "least slack",
        f"{margin:.4g}",
    )
    if not (count > 500 and err < 1e-8 and margin >= -1e-8):
        raise ArithmeticError("identity")


for a in (0.0, 0.5):
    run(np.array([0.0, 0.0, a]))
