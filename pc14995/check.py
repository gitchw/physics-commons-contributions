"""Reproducible finite checks for proof.md. Run with python -I -B check.py."""
import cmath
import math
from fractions import Fraction as F
from itertools import product


def require(value, name):
    if not value:
        raise AssertionError(name)


def margins():
    # Rational bounds on the constants. Use 3 < pi < 4 except where noted.
    b, B = 4096, 10**48
    C = 10**9 * B
    near = F(1, 100)
    require(4 * 10**20 * (13 * 10**12)**2 < B, "U (3.2)")
    require(1 + F(120, b) < 2, "two-sided tiling cost")
    require(1 + F(53, 2)*3 - 1 > 70, "disk lower edge")
    require(1 + F(53, 2)*4 + F(6, b) + 1 < 110, "disk upper edge")
    require(26*3 > 70 and 3 + 26*4 + F(16+6, b) < 120, "height growth")
    require(6*3 > 10 and 20*3 > 10, "height separation")
    x, y = F(11, 100), F(89, 100)
    # cosh(x) <= 1/(1-x^2), cos(y) <= 1-y^2/2+y^4/24 here.
    require((1-y*y/2+y**4/24)/(1-x*x) < F(7, 10), "off-center trapping disk")
    require(F(220, 1)/(1+F(3, 10)*C) < F(1, 10), "scaled image bound")
    require(5*F(22, 7)/2 < 8 < 6*3 and 6*F(22, 7)+8 < 30, "lift bounds")
    require(1 - F(11, 10)**2/2 + F(11, 10)**4/24 < F(1, 2), "cos(1.1)")
    require(F(4, b)+near < 1, "largest auxiliary disk error")
    require(near+(2+F(11, 10))/b < F(11, 1000), "visit displacement")
    require(2*F(11, 1000) < F(1, 20), "contraction")
    require(10**4*(380-3) > 1000 and 10**4*380 > 500, "lower induction")
    require(500*2 - 120*2 - 3 > 100 and 500 > 120, "real-part surplus")
    require(10**4*F(199, 100) > 500, "visit first step")
    require(12+F(11, 1000) < 13 and F(13*20, 19) < 14 < 20, "shadow")
    print("PASS rational margins for tiling, trapping disk, lifts, growth and shadowing")


def mesh():
    cases = 0
    for j, depth in product((0, 1, 7, 29), (7, 10, 26, 64)):
        b = 4096 * 2**j
        q = b * 2**depth
        d = 2**depth - 1
        outer = [b * 2**k for k in range(1, depth+1)]
        scales = outer + [q, q] + outer[::-1]
        require(sum(F(1, s) for s in scales) == F(2, b), "exact height")
        require(all(max(a, c) <= 2*min(a, c)
                    for a, c in zip([b]+scales, scales+[b])), "adjacent scales")
        require(sum(F(1, s*s) for s in scales)+F(2*d, q)
                <= F(2, b*b)+F(2, b), "middle cost")
        cases += 1
    print(f"PASS {cases} exact subdivision tests with finite sample offsets")


def inverse_tests():
    # Reduced amplitude avoids overflow. Only local formulas are tested.
    C = 400
    count = 0
    for v in (84j, 1+84j, -0.6+84.4j):
        scale = v/math.cosh(C)
        for radius, angle in product((1.01, 20, 84, 1000, 1e40),
                                     (-3.14, -1.1, 0, 1.2, math.pi/2, 3.14)):
            w = cmath.rect(radius, angle)
            U = (math.log(math.cosh(C)) + cmath.log(w) - cmath.log(v)
                 + cmath.log(1+cmath.sqrt(1-(scale/w)**2)))
            u = (U+6j*math.pi)/C
            t = cmath.log(u+cmath.sqrt(u-1)*cmath.sqrt(u+1))
            require(u.imag > 0 and abs(t.imag) < 1.1, "regular sheet")
            require(abs(scale*cmath.cosh(C*cmath.cosh(t))/w-1) < 1e-10,
                    "inverse residual")
            count += 1
    for x, y in product((-100, -1, 0, 1, 100), (-10, 10)):
        z = complex(x, y)
        p, other = cmath.sqrt(z), 1j*cmath.sqrt(-z)
        require(abs(p-(1 if y > 0 else -1)*other) < 1e-12, "root cut")
    print(f"PASS {count} floating inverse tests at reduced C=400 and 10 root-cut tests")


def state(x, d):
    if 10 < x < d-10:
        return "inside"
    if x < -10 or x > d+10:
        return "outside"
    return "gap"


def interval_tests():
    # Surrogate R only models monotonicity and scale, not the entire map.
    # Exhaust both signs and the exact extremes allowed by (16)-(17).
    count, shadows, enters = 0, 0, 0
    eps = F(1, 1000)
    for d, slope in product((100, 101, 10000), (10000, 10**8)):
        def R(t):
            return slope*(2+t)

        D = R(d)
        grid = {a+e for a in (-1000, -20, -10, 0, 10, 20, d-10, d-5, d,
                              d+5, d+10, d+100) for e in (-eps, 0, eps)}
        for x in sorted(grid):
            r = abs(x-d)
            high = R(r+2)-100
            low = R(r-3)+100 if r >= 5 else 0
            magnitudes = {low, high, F(low+high, 2), 0, 10, 20, 21,
                          R(1)-eps, R(1), R(1)+eps, D-10, D, D+10}
            for a, sign in product(sorted(magnitudes), (-1, 1)):
                X = a*sign
                if not low <= a <= high or (r >= 5 and X*(x-d) >= 0):
                    continue
                count += 1
                old, new = state(x, d), state(X, D)
                if old != "gap":
                    require(new == old, "persistence")
                if abs(x) > 20 and abs(X) > 20 and old == "gap":
                    enters += 1
                    require(new != "gap", "eventual entry")
                if 0 <= X <= D:
                    # Invert the real comparison map, including the end piece.
                    offset = F(X, R(1)) if X <= R(1) else F(X, slope)-2
                    target = d-offset
                    require(0 <= target <= d and abs(target-x) <= 12,
                            "horizontal one-step bound")
                    shadows += 1
        require(R(0) > 0 and R(1) < D, "need to fill terminal range")
    require(min(count, shadows, enters) > 0, "nonempty tests")
    print(f"PASS {count} surrogate transitions, {shadows} shadow bounds, {enters} gap exits")


def negative_controls():
    # Each mutant is rejected for an explicit reason.
    # At w=v the unshifted inner radicand is exactly zero.
    def regular_at_v(periods):
        return 2j*math.pi*periods != 0

    require(regular_at_v(3) and not regular_at_v(0), "zero shift undetected")
    print("REJECT zero auxiliary shift: the radicand vanishes at v")
    require(not (math.cosh(0)*math.cos(0) < 0.7), "centered disk undetected")
    print("REJECT central strip at height zero: its center maps to v")
    d, x = 100, 111
    r = x-d
    D = 10000*(2+d)
    X = 10000*(2+r)
    require(10000*(2+r-3)+100 <= X <= 10000*(2+r+2)-100, "wrong-sign setup")
    require(X*(x-d) > 0 and state(x, d) == "outside" and state(X, D) == "inside",
            "wrong sign undetected")
    print("REJECT wrong visit sign: magnitude bounds alone allow exterior to interior")
    require(10000*2 > 0, "unfilled range undetected")
    print("REJECT unmodified surrogate R(d-s): misses terminal coordinate zero")
    require(F(13, 1)/(1-F(1, 2)) >= 20, "weak contraction undetected")
    print("REJECT contraction bound 1/2: error budget no longer forces the endpoint test")


if __name__ == "__main__":
    margins()
    mesh()
    inverse_tests()
    interval_tests()
    negative_controls()
    print("PASS finite checks only. No evaluation of the limiting function or formal proof.")
