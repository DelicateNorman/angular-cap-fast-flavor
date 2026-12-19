"""Certify specific absolutely continuous witnesses by sign changes."""

from flint import arb as R, acb as C, acb_mat, ctx

ctx.prec = 136
A = R(3) / 4
B = R(10) / 3
r = R(5) / 3
a = R(1) / 2
c = (1 - a * a).sqrt()
limit = 1 / r + (r * r * A * A + (1 - c) * B * B) / (6 * c)


def require(b, msg):
    if not b:
        raise ArithmeticError(msg)


def avg(fun):
    return C.integral(fun, -1, 1, abs_tol=R("1e-28"), rel_tol=R("1e-28")).real / 2


def data(exponent):
    # M=4**exponent
    eps = R(1) / 2**exponent
    k = r / eps
    x0 = c / k
    dx = A * eps * eps.sqrt()
    dy = B * eps.sqrt()
    comp = -1 + eps * eps
    w = x0 / (x0 - comp)
    require(
        (x0 + dx) ** 2 + dy * dy < 1 and x0 - dx > 0 and comp + eps * eps < 0,
        "patch separation",
    )

    def height(x, analytic):
        u = 1 - x * x
        z = dy / u.sqrt(analytic=analytic)
        if analytic and not z.abs_upper() < 1:
            return C("nan")
        return ((u - dy * dy).sqrt(analytic=analytic) + u * z.asin() / dy) / 2

    mean_z = avg(lambda h, t: height(x0 + dx * h, t))
    plus = (1 - w + a / mean_z) / 2
    minus = 1 - w - plus
    require(0 < w < 1 and 0 < minus < plus and plus * R.pi() < A * B, "density bound")

    def det(loss):
        gam = c - eps * loss
        require(gam > 0, "growth")

        def element(i, j):
            ix = (i == 1) + (j == 1)
            iz = (i == 2) + (j == 2)

            def term(x):
                D = k * x
                power = (1, x, x * x)[ix]
                return 2 * (gam if ix == 1 else D) * power / (D * D + gam * gam)

            def core(h, t):
                x = x0 + dx * h
                m = (
                    (plus - minus) * height(x, t)
                    if iz == 1
                    else (1 - w) * (1 - x * x - dy * dy / 3 if iz == 2 else 1)
                )
                return term(x) * m

            def pole(h, t):
                x = comp + eps * eps * h
                return term(x) * ((1 - x * x) / 2 if iz == 2 else 1)

            z = avg(core)
            if iz != 1:
                z += w * avg(pole)
            return (C(0, z) if ix == 1 else C(z)) * (1 if j == 0 else -1)

        d = acb_mat(
            [[int(i == j) - element(i, j) for j in range(3)] for i in range(3)]
        ).det()
        require(d.imag.contains(0), "reality check")
        return d.real

    return det


def bracket(n, left, right):
    fun = data(n)
    require(left < right and fun(left) > 0 and fun(right) < 0, "determinant signs")


def main():
    print("asymptotic trial coefficient", limit.str(18))
    for n in (6, 8, 10, 12, 16, 20):
        # bracket the loss (c-gamma)/eps, not gamma
        lo = limit + R("1.2") / 2**n
        hi = limit + R("1.5") / 2**n
        bracket(n, lo, hi)
        print("M=4^%d; scaled loss between" % n, lo.str(15), hi.str(15))
    for name, inputs in [
        ("infeasible patches", (3, 1, 2)),
        ("wrong side", (12, 1, R("1.1"))),
        ("reversed endpoints", (10, 2, 1)),
    ]:
        try:
            bracket(*inputs)
        except ArithmeticError as err:
            print("rejected", name, str(err))
        else:
            raise ArithmeticError(name)


if __name__ == "__main__":
    main()
