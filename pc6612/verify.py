"""Exact checks for the arcsine estimates in proof.md. Python 3.8+."""

from fractions import Fraction as F
from math import comb


def require(ok):
    if not ok:
        raise ArithmeticError("inequality failed")


def mean(poly, shift=0):
    # x is arcsine on [0,1].
    return sum(c * F(comb(2 * j, j), 4 ** j)
               for j, c in enumerate(poly, shift))


def product(a, b):
    result = [F(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            result[i+j] += u * v
    return result


N = 26
r = F(1, 3)
lo, hi = F(336, 1000), F(337, 1000)
alpha = F(397, 1000)
beta = F(3, 10)


def series(p, exponent):
    # z = 1 - d,  d = 2p + x(1+x)/4.
    z = [1 - 2*p, F(-1, 4), F(-1, 4)]
    require(max(abs(z[0]), abs(sum(z))) <= r)
    power, coeff = [F(1)], F(1)
    poly = [F(0)] * (2*N + 1)
    for j in range(N+1):
        for i, u in enumerate(power):
            poly[i] += coeff * u
        power = product(power, z)
        coeff *= (j + exponent) / (j + 1)
    # For both exponents the coefficient of z^j is <= 2j+1.
    tail = r**(N+1) * ((2*N + 3)/(1-r) + 2*r/(1-r)**2)
    return poly, tail


def check_bounds(lower, upper, centered, third):
    require(lower > F(1, 2))
    require(upper < F(1, 2))
    require(centered > 0)
    require(third > beta)


def main():
    low, err = series(lo, F(1, 2))
    high, _ = series(hi, F(1, 2))
    w, _ = series(lo, F(3, 2))
    bounds = [mean(low, 1) - err, mean(high, 1) + err,
              mean(w, 1) - alpha*mean(w) - err, mean(high, 3) - err]
    check_bounds(*bounds)
    # Give outward decimal bounds via directed integer division.
    for name, value, sign in zip(("angle(lo)", "angle(hi)", "centered(lo)",
                                  "third(hi)"), bounds, (1, -1, 1, 1)):
        num = sign * ((sign * value * 10**7) // 1)
        print(name, ">=" if sign == 1 else "<=", str(num) + "/10000000")
    margin = 2*(2*hi - F(1, 4) + beta)*(1+alpha) - 6*hi
    ratio = 2*lo + F(1, 2) - F(3, 4)*(1/alpha - 1)
    require(margin > 0 and ratio > 0)
    print("pressure margin >=", margin)
    print("ratio margin >=", ratio)

    require(mean(low, 3) + err < F(301, 1000))
    # Tighter bracket for p0 by the same monotone integrals.
    p, P = F(33629898, 10**8), F(33629899, 10**8)
    left, _ = series(p, F(1, 2))
    right, _ = series(P, F(1, 2))
    require(lo < p < P < hi)
    require(mean(left, 1) - err > F(1, 2) > mean(right, 1) + err)
    b, B = F(30048432, 10**8), F(30048433, 10**8)
    y, Y = F(36540298, 10**8), F(36540300, 10**8)
    for j, lower, upper in [(2, y, Y), (3, b, B)]:
        require(lower < mean(right, j) - err)
        require(mean(left, j) + err < upper)
    ell, Ell = 2*p-F(1, 4), 2*P-F(1, 4)
    m, M = (ell+b)/P, (Ell+B)/p
    mu_low, mu_high = (ell+b)**3/P**2, (Ell+B)**3/p**2
    ratio_low = (ell*m*m + m*y)/mu_high
    ratio_high = (Ell*M*M + M*Y)/mu_low
    require(F("3.342812") < mu_low < mu_high < F("3.342814"))
    require(F("0.819468") < ratio_low < ratio_high < F("0.819470"))
    print("3.342812 < contact pressure < 3.342814")
    print("0.819468 < contact area / pi < 0.819470")
    for i, fail in enumerate((F(1, 2), F(1, 2), F(0), beta)):
        bad = bounds.copy()
        bad[i] = fail
        try:
            check_bounds(*bad)
        except ArithmeticError:
            continue
        raise ArithmeticError("negative control accepted")
    try:
        series(F(1, 4), F(1, 2))
    except ArithmeticError:
        print("four equality controls and one invalid series range rejected")
    else:
        raise ArithmeticError("invalid radius accepted")
    print("PASS")


if __name__ == "__main__":
    main()
