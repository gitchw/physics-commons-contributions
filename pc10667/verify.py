"""Exact arithmetic for PC-10667 plus separate finite regression tests.

Run with python -B verify.py. Standard library only. The proof of the
operator bounds and the all-exponent inequality is in proof.md.
"""
from fractions import Fraction as F
from math import isclose, pow


def require(ok, message):
    if not ok:
        raise ValueError(message)


def atan_bounds(q):
    """Enclose arctan(1/q) by consecutive alternating sums."""
    partial = sum(F((-1)**j, (2*j + 1) * q**(2*j + 1)) for j in range(6))
    return partial, partial + F(1, 13*q**13)


def constants(eps=F(1, 3500), b=72, slice_coeff=F(3, 16)):
    """Rational enclosures, with Machin's formula for pi."""
    lo5, hi5 = atan_bounds(5)
    lo239, hi239 = atan_bounds(239)
    pl, ph = F(314, 100), F(22, 7)
    require(pl < 16*lo5 - 4*hi239 < 16*hi5 - 4*lo239 < ph, "pi bracket")
    cl, ch = F(774, 1000), F(7746, 10000)
    require(cl**2 < F(3, 5) < ch**2, "c bracket")
    require(0 < eps < 1 and b > 0, "parameters")

    # Integrals of (1-p^2)^2 and 4p^2 on [-1,1].
    mass = 2 * (1 - F(2, 3) + F(1, 5))
    grad = F(8, 3)
    require(slice_coeff*mass/2 == F(1, 10), "slice coefficient")
    require(mass/32 == F(1, 30) and grad/32 == F(1, 12), "line moments")
    require(8/(3*cl) < 4 and 2/cl < 4, "clipping cost")
    a = F(6, 5)
    variance = grad/32 - a/(4*ph) + a*a*mass/32
    require(variance < F(36, 1000), "centered moment")
    require(1/(4*pl*cl**5) < F(29, 100), "commutator cost")
    lhs = ((1-eps)/(10*ch) - F(1, 8))/ph
    rhs = b*eps/30 + F(36, 1000*b) + 4*eps/(10*pl) + F(29, 100*b*b)
    require(lhs > F(129, 100000) > F(128, 100000) > rhs, "separation")
    return lhs, rhs


def check_algebra():
    # (z-b)(b^2+bz+z^2)+b^3=z^3. Coefficients are in
    # ascending powers of z with b=1 by homogeneity.
    poly = [1, 0, 0, 0]
    for i, x in enumerate([-1, 1]):
        for j, y in enumerate([1, 1, 1]):
            poly[i+j] += x*y
    require(poly == [0, 0, 0, 1], "completion in g")
    # (r+r^3/b^2)(r-r^3/(b^2+r^2))=r^2.
    for r in [F(0), F(1, 8), F(6, 5), F(72), F(10**8)]:
        b = 72
        require((r+r**3/b**2)*(r-r**3/(b**2+r**2)) == r*r, "completion in ell")


def phi(p, u):
    return float(u < 0) if p == 0 else pow(max(0.0, 1-u/p), p)


def weight(p):
    return 1.0 if p <= 1 else 1 - pow(3, 1.5)*phi(p, 1.0)


def test_powers(p, w):
    for u in [-1, -0.25, 0, 0.5, 0.999, 1, p, 1.49, 1.5, 4]:
        bound = w*phi(1, u) + (1-w)*phi(1.5, u)
        require(phi(p, u) <= bound + 1e-13, "power comparison")


def regressions():
    # Deliberately finite checks, separate from the rational certificate.
    for p in [0, 1e-7, 0.5, 1, 1.000001, 1.1, 1.25, 1.49, 1.499999, 1.5]:
        w = weight(p)
        require(0 < w <= 1 if p < 1.5 else abs(w) < 1e-13, "endpoint")
        test_powers(p, w)
        if 1 < p < 1.5:
            require(isclose(phi(p, 1), (1-w)*phi(1.5, 1), abs_tol=1e-13),
                    "contact at u=1")
    test_count(lambda u: phi(0, u))


def test_count(indicator):
    levels = [1, 1, 2, 2, 2, 4]
    require(sum(indicator(lam/2-1) for lam in levels) == 2, "strict count")
    require(sum(indicator(lam/2.001-1) for lam in levels) == 5, "multiplicity")


def reject(operation, expected):
    try:
        operation()
    except ValueError as err:
        if str(err) == expected:
            print("PASS rejected invalid input -", expected)
            return
        raise
    raise RuntimeError("negative test unexpectedly passed")


if __name__ == "__main__":
    left, right = constants()
    print("PASS exact constants and radial moment bounds")
    print("Eq. (11) left lower bound =", left)
    print("Eq. (11) right upper bound =", right)
    print("Certified positive difference =", left-right)
    check_algebra()
    print("PASS square completion identity and rational samples")
    regressions()
    print("PASS finite checks of powers, thresholds and multiplicity")
    reject(lambda: constants(slice_coeff=F(3, 8)), "slice coefficient")
    reject(lambda: constants(eps=F(1, 3000)), "separation")
    reject(lambda: test_powers(1.25, weight(1.25)+0.001), "power comparison")
    reject(lambda: test_count(lambda u: int(u <= 0)), "strict count")
    print("PASS auxiliary checks only. Analytic arguments require review.")
