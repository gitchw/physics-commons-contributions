"""Independent rational check of C for PC-91406. Python standard library only."""

from fractions import Fraction as Q
from math import factorial

UNIT = 10**60
N = 2048
ORDER = 24


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def up(a, b):
    return -((-a) // b)


def atan_bounds(q):
    # Odd final index 51 gives a lower bound for atan(1/q).
    low = sum(Q((-1)**j, (2*j + 1) * q**(2*j + 1)) for j in range(52))
    return low, low + Q(1, 105 * q**105)


def pi_bounds():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    return 16*a - 4*d, 16*b - 4*c


def alternating(x, kind):
    """Bounds in units of 1/UNIT for cos(x) or exp(-x), 0 <= x <= 1."""
    require(0 <= x <= 1 and kind in ("cos", "exp"), "series domain")
    ratio = x*x if kind == "cos" else x
    num, den = ratio.numerator, ratio.denominator
    lo = hi = left = right = UNIT
    for j in range(1, 32):
        divisor = den * ((2*j - 1) * (2*j) if kind == "cos" else j)
        lo, hi = lo*num // divisor, up(hi*num, divisor)
        if j % 2:
            if j == 31:
                upper = right  # partial sum through index 30
            left, right = left - hi, right - lo
        else:
            left, right = left + lo, right + hi
    return left, upper


def bump4(u):
    if u == 1:
        return 0, 0
    x = 4*u*u / (1 - u*u)
    if x >= 80:
        return 0, up(UNIT * 3**80, 8**80)  # e > 8/3
    lo, hi = alternating(x / 128, "exp")
    require(0 < lo <= hi, "exp bounds")
    for _ in range(7):
        lo, hi = lo*lo // UNIT, up(hi*hi, UNIT)
    return lo, hi


def enclosure():
    pl, ph = pi_bounds()
    require(3 < pl < ph < 4, "Machin bounds")
    pi_lo = Q((pl*UNIT).__floor__(), UNIT)
    pi_hi = Q((ph*UNIT).__ceil__(), UNIT)
    low = high = 0
    for j in range(N//2 + 1):
        u = Q(2*j, N)
        a, b = bump4(u)
        c = 2*alternating(pi_hi*u/6, "cos")[0] - UNIT
        d = 2*alternating(pi_lo*u/6, "cos")[1] - UNIT
        require(0 < c <= d, "cosine denominator")
        count = 1 if j in (0, N//2) else 2
        low += count * (a * UNIT**2 // (18*d*d))
        high += count * up(b * UNIT**2, 18*c*c)
    m = ORDER
    derivative = 9 * factorial(m) * Q(3*m, 4)**m
    error = 4 * derivative / (3*N)**m
    return Q(low, N*UNIT) - error, Q(high, N*UNIT) + error


def main():
    lo, hi = enclosure()
    a = Q("0.022288361236347016663240")
    b = Q("0.022288361236347016663241")

    def certified(x, y):
        return x < lo <= hi < y and y - x <= Q(1, 10**24)

    require(certified(a, b), "coefficient interval")
    require(hi - lo < Q(1, 10**30), "internal precision")
    print("Rational periodic quadrature, N = 2048, derivative order = 24")
    print("0.022288361236347016663240 < C < 0.022288361236347016663241")
    print("Internal enclosure width < 10^-30")
    wrong = [(a/2, b/2), (2*a, 2*b), (a/4, b/4),
             (b, b + (b-a)), (a - (b-a), a), (b, a)]
    require(all(not certified(x, y) for x, y in wrong), "negative interval test")
    require(bump4(Q(1)) == (0, 0), "bump edge")
    require(bump4(Q(0)) == (UNIT, UNIT), "bump center")
    print("Six incorrect intervals rejected. Bump center and edge checked.")
    print("Coefficient check only. The infinite-length estimates are analytical.")


if __name__ == "__main__":
    main()
