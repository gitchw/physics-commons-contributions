"""Exact local checks for PC-10308. No sampling or external data."""

import sympy as sp


def zero(expression, label):
    residual = sp.simplify(sp.trigsimp(expression))
    if residual != 0:
        raise AssertionError(f"{label}: residual {residual}")


def reject(expression, label):
    """Check that the same equality test catches a stated wrong formula."""
    try:
        zero(expression, label)
    except AssertionError:
        return
    raise AssertionError(f"Negative control accepted: {label}")


def wall():
    t, s, eps = sp.symbols("t s eps", positive=True)
    z = sp.Symbol("z", real=True)
    slope = sp.diff(eps * sp.log(sp.cosh(s * t / eps)), t)
    zero(slope - s * sp.tanh(s * t / eps), "profile slope")
    defect = s**2 - slope**2  # 1 - c**2 = s**2
    zero(eps * sp.diff(slope, t) - defect, "equipartition")
    integral = sp.integrate(1 - z**2, (z, -1, 1))  # z = tanh(r)
    cost = 2 * s**3 * integral
    zero(cost - (2 * s) ** 3 / 3, "single wall")
    reject(cost - (2 * s) ** 3 / 6, "half energy")
    print("PASS  wall profile, equipartition, cubic cost and half-cost rejection")


def flux():
    x, y = sp.symbols("x y", real=True)
    v = sp.Matrix([x, y])
    inv = sp.Matrix([y, -x])
    a = -sp.Matrix([y**3, x**3]) / 3
    b = sp.Matrix([x / 2 - x**3 / 3, -y / 2 + y**3 / 3])

    def sigma(g, axis):
        other = sp.Matrix([-axis[1], axis[0]])
        p, q = g.dot(axis), g.dot(other)
        return 2 * p * (1 - q**2 - p**2 / 3) * axis - 2 * q * (
            1 - p**2 - q**2 / 3
        ) * other

    axes = [sp.Matrix([1, 0]), sp.Matrix([1, 1]) / sp.sqrt(2)]
    for axis, ref in zip(axes, [a, b]):
        for component in sigma(inv, axis) + 4 * ref:
            zero(sp.rem(sp.expand(component), x**2 + y**2 - 1, x), "flux frame")
    wrong = (sigma(-inv, axes[0]) + 4 * a)[0].subs({x: 0, y: 1})
    reject(wrong, "forward rotation")
    theta = sp.Symbol("theta", real=True)
    for ref in (a, b):
        circle = ref.subs({x: sp.cos(theta), y: sp.sin(theta)})
        zero(circle.diff(theta).dot(v.subs({x: sp.cos(theta), y: sp.sin(theta)})),
             "entropy condition")
    print("PASS  inverse rotation, both TWW flux factors and forward-rotation rejection")


def disk():
    a, p, h, d = sp.symbols("a p h d", positive=True)
    u, y = sp.symbols("u y", real=True)
    radius = (a**2 - p**2) / (2 * (a - p * u))
    zero((a - radius)**2 - (radius**2 + p**2 - 2 * radius * p * u),
         "switching ellipse")
    rho = sp.sqrt(h**2 + y**2)
    primitive = y / (h**2 * rho)
    zero(sp.diff(primitive, y) - rho**-3, "bisector primitive")
    whole = sp.limit(primitive, y, sp.oo) - sp.limit(primitive, y, -sp.oo)
    cost = (d**3 / 3) * whole.subs(h, d / 2)
    zero(cost - 8 * d / 3, "bisector cubic cost")
    reject(cost - 4 * d / 3, "one-sided line integral")
    print("PASS  ellipse radius, bisector integral and missing-side rejection")


def finite_lists():
    r, d = sp.symbols("r d", positive=True)
    h = sp.Symbol("h", real=True)
    normal = sp.Matrix([sp.cos(h), sp.sin(h)])
    tangent = sp.Matrix([-sp.sin(h), sp.cos(h)])
    opposite = sp.Matrix([sp.sin(h), sp.cos(h)])
    zero((tangent + opposite)[1] - 2 * sp.cos(h), "long chord")
    zero((tangent - opposite)[0] + 2 * sp.sin(h), "short chord")
    zero(normal.dot(tangent), "normal and tangent")
    pair = 2 * (sp.cos(h)**4 + sp.sin(h)**4)
    zero(pair - (2 - sp.sin(2 * h)**2), "four-state bound")
    # A difference of opposite extrema is 2 at separation pi/2.
    reject(2 - pair.subs(h, sp.pi / 4), "opposite signs grouped together")
    q = 1 - sp.sin(r)**2 / 2
    upper = sp.Rational(3, 4) + sp.sin(2 * d) / (8 * d)
    zero(sp.integrate(q, (r, 0, d)) / d - upper, "mean upper bound")
    zero(sp.integrate(sp.cos(r), (r, 0, d)) / d - sp.sin(d) / d,
         "mean lower bound")
    for expression, expected in [(sp.cos(d), sp.Rational(1, 2)),
                                 (q.subs(r, d), sp.Rational(1, 2)),
                                 (sp.sin(d) / d, sp.Rational(1, 6)),
                                 (upper, sp.Rational(1, 6))]:
        polynomial = sp.series(1 - expression, d, 0, 4).removeO()
        zero(polynomial - expected * d**2, "quadratic loss")
    print("PASS  complementary chords, sign control, angular means and loss constants")


if __name__ == "__main__":
    wall()
    flux()
    disk()
    finite_lists()
