"""Exact arithmetic checks for selected identities in proof.md, not a PDE solver."""

from fractions import Fraction as Q
from math import comb


def require(ok, name):
    if not ok:
        raise ValueError(name)


def add(*terms):
    out = {}
    for coeff, poly in terms:
        for key, value in poly.items():
            out[key] = out.get(key, 0) + coeff * value
    return {key: val for key, val in out.items() if val}


def laplace(poly):
    terms = []
    for (i, j), val in poly.items():
        terms.append((val, {(i - 2, j): i * (i + 2), (i, j - 2): j * (j - 1)}))
    return add(*terms)


def rotation(poly):
    return add(*[(v, {(i - 1, j + 1): i, (i + 1, j - 1): -j})
                 for (i, j), v in poly.items()])


def angular_equation(shift=3):
    require(not laplace({(-2, 0): 1}), "background")
    for i in range(-3, 7):
        for j in range(7):
            u = {(i, j): 1}
            xu = rotation(u)
            lower = {(a - 2, b): v for (a, b), v in xu.items()}
            diff = add((1, laplace(xu)), (-1, rotation(laplace(u))), (-shift, lower))
            require(not diff, "angular commutator")


def dilation(cross=-2):
    # P = integral of F, M = volume, B = k J, C = cross interaction.
    # Original identity: -5 P + (3/2)(P + M + B) - C - 2 B = 0.
    lhs = add((-5, {"P": 1}), (Q(3, 2), {"P": 1, "M": 1, "B": 1}),
              (-1, {"C": 1}), (-2, {"B": 1}))
    require(add((2, lhs)) == {"P": -7, "M": 3, "B": -1, "C": cross},
            "dilation coefficients")
    # Hill ball check (volume normalized to 1).
    mean_f = Q(3, 2) * (1 - Q(5, 7))
    require(7 * mean_f == 3, "zero-flux mean")


def radial_term(potential=2):
    # Test f(rho) = (1-rho)^m on [0,1], u = rho^2 f.
    # int_0^1 x^a (1-x)^b dx, in integer powers.
    def integral(a, b):
        return Q(1, (a + b + 1) * comb(a + b, b))

    for m in range(1, 10):
        orig = m * m * integral(4, 2 * m - 2)
        square = orig + 4 * integral(2, 2 * m) - 4 * m * integral(3, 2 * m - 1)
        require(orig == square + potential * integral(2, 2 * m), "radial term")


def interpolation(factor=Q(4, 27)):
    # g = (1 - x^2)^(3/2) on [-1,1]. Here s - B/2 = x - x^3/3.
    def moment(j):
        return Q(2, j + 1) if j % 2 == 0 else 0

    b = moment(0) - moment(2)
    l2 = sum((-1)**j * comb(3, j) * moment(2*j) for j in range(4))
    grad2 = 9 * (moment(2) - moment(4))
    var = sum(c * (moment(j) - moment(j+2))
              for j, c in [(2, 1), (4, -Q(2, 3)), (6, Q(1, 9))])
    by_parts = 4 * (moment(2) - Q(4, 3)*moment(4) + Q(1, 3)*moment(6))
    require(l2 == by_parts and var == b**3 / 12, "centered primitive")
    require(factor == Q(16, 9) * var / b**3, "interpolation coefficient")
    require(l2**2 <= factor * b**3 * grad2, "interpolation test")


def bounds(angular=Q(27, 8), newton=Q(15, 4)):
    # sin^2(pi/3) and the square of the belt measure.
    t = Q(3, 4)
    m2 = 4 * t * (1 - t/3)**2
    require(m2 == Q(27, 16), "belt weight")
    # (cos^(3/2))'' / cos^(3/2) = -p + (p^2-p) tan^2, p=3/2.
    p = Q(3, 2)
    require(2 - p == Q(1, 2) and p*p - p == Q(3, 4), "angular transform")
    require(angular > 0 and angular <= min(2*m2, Q(9, 4)*m2), "angular bound")
    # 15/(3 |S^4|) times |S^3|, dividing both areas by pi^2.
    require(newton == 15 * 2 / (3 * Q(8, 3)), "Newton factor")
    spectral_sq = 4 * angular / Q(4, 27)
    lower = Q(3, 7) * newton
    upper_sq = 15**2 / spectral_sq
    require(upper_sq < lower**2, "strict contradiction")
    return spectral_sq, lower, upper_sq, lower**2 - upper_sq


def negative(label, check, arg, reason):
    try:
        check(arg)
    except ValueError as exc:
        require(str(exc) == reason, "unexpected failure for " + label)
        print("REJECT", label, "->", reason)
        return
    raise RuntimeError("accepted mutation " + label)


def main():
    angular_equation()
    dilation()
    radial_term()
    interpolation()
    print("PASS angular commutator on 70 Laurent monomials and harmonic background")
    print("PASS dilation coefficients and Hill mean")
    print("PASS radial square on 9 profiles and centered primitive on 1 profile")
    spec, lower, upper_sq, gap = bounds()
    print("PASS angular and Newton factors, squared spectral coefficient =", spec)
    print("PASS lower =", lower, "upper squared =", upper_sq, "squared gap =", gap)
    negative("reversed curvature", angular_equation, -3, "angular commutator")
    negative("reversed interaction", dilation, 2, "dilation coefficients")
    negative("omitted inverse square", radial_term, 0, "radial term")
    negative("wrong primitive factor", interpolation, Q(1, 9), "interpolation coefficient")
    negative("overstated belt bound", bounds, Q(7, 2), "angular bound")
    negative("weaker bound loses separation", bounds, Q(3), "strict contradiction")
    negative("missing sphere factor", lambda n: bounds(newton=n), Q(15, 8), "Newton factor")
    print("PASS 7 negative tests. Analytic arguments require expert review.")


if __name__ == "__main__":
    main()
