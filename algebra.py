"""Verify real and complex square completions in the moment bound."""

import sympy as s


def check(q):
    if s.simplify(q) != 0:
        raise ArithmeticError(str(q))


def norm(t):
    return s.expand(t * s.conjugate(t))


def re(z):
    return s.expand_complex(z).as_real_imag()[0]


a, b, h, t, d, g, K = s.symbols("a b h t d g K", real=True)
S = 1 - a * a - b * b
x, y, z = s.symbols("x y z", real=True)
# Weighted Cauchy inequality multiplied by S.
for sign in (1, -1):
    lhs = (
        S * (x + sign * z) ** 2 / (1 + sign * b)
        + (1 + sign * b) * (y - a * (x + sign * z) / (1 + sign * b)) ** 2
    )
    rhs = (
        x * x
        + y * y
        + z * z
        - 2 * x * (a * y + b * z)
        + sign * (2 * z * (x - a * y - b * z) - b * (x * x - y * y - z * z))
    )
    check(lhs - rhs)
print("both directional Cauchy forms verified for real components")
u, v, j, ell = s.symbols("u v j l", real=True)
m = u + s.I * v
q = j + s.I * ell
# Convex scalar step for zero mean
Z = h + s.I * t
C = 1 / K + 2 * s.I * d * Z
check(
    s.factor(
        norm(C - h * Z)
        - h * h * (1 + norm(Z))
        - (1 / K - 2 * d * t) ** 2
        - h * h * (4 * d * d - 1 - 2 / K)
    )
)
check(
    norm(m)
    + norm(Z * m + C * q)
    + 2 * h * re(m * s.conjugate(q))
    - (
        (1 + norm(Z)) * norm(m + (s.conjugate(Z) * C + h) * q / (1 + norm(Z)))
        + (norm(C - h * Z) / (1 + norm(Z)) - h * h) * norm(q)
    )
)
print("complex square and remainder verified")
# first-order expansion in eps of the core determinant
c, A, B, r, e, L = s.symbols("c A B r e L", positive=True)
xx, yy = s.symbols("xx yy", real=True)
R = 1 / c + e * (L / c**2 - r * r * A * A / (6 * c**3))
a = s.sqrt(1 - c * c)
W = s.Matrix([[1 - c / r * e, a], [a, 1 - (c / r + B * B / 3) * e]])
D = s.eye(2) - R * W * s.diag(1, -1)
check(D.det().subs(e, 0))
linear = s.factor(D.det().diff(e).subs(e, 0))
cost = 1 / r + (r * r * A * A + (1 - c) * B * B) / (6 * c)
check(linear + 2 * (L - cost) / c)
f = 2 * xx / (xx**2 + yy**2)
check(f.diff(xx, 2).subs({xx: c, yy: c}) + 1 / c**3)
check(f.diff(yy).subs({xx: c, yy: c}) + 1 / c**2)
val = s.simplify(
    cost.subs(
        {
            c: s.sqrt(3) / 2,
            A: s.Rational(3, 4),
            B: s.Rational(10, 3),
            r: s.Rational(5, 3),
        }
    )
)
print("core determinant slopes verified; trial coefficient", val, val.evalf(15))
if not val < s.Rational(6, 5):
    raise ArithmeticError("cost")
