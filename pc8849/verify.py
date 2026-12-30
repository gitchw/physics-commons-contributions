"""Finite arithmetic checks for PC-8849. Run with python -B -I -S verify.py."""
from fractions import Fraction as F
from math import comb, gcd


def require(ok, name):
    if not ok:
        raise ValueError(name)


def binomial(x, n):
    val = F(1)
    for i in range(n):
        val *= (x - i) / (i + 1)
    return val


def row_weights(k, j, ell):
    # Multiplicities from the signed Fourier projection and from the mean.
    return sum((s * ell * j - offset) % k == 0
               for s in (-1, 1) for offset in (0, j))


def gap_bounds():
    # Shift h by 3. The polynomial on the right of the first bound in
    # Section 3 minus its numerator times ten has nonnegative coefficients.
    def coeff(n, shift, i):
        return comb(n, i) * shift ** (n - i) if 0 <= i <= n else 0

    poly = [5 * coeff(4, 2, i) + 2 * coeff(4, 2, i - 1)
            - 10 * (coeff(2, 3, i) - int(i == 0)) for i in range(6)]
    require(poly[0] == 0 and min(poly[1:]) > 0, "low coupling")
    main = 4 * (F(1, 81) + F(1, 162))
    principal = F(4, 3) * (F(1, 64) + F(1, 160))
    div = F(2, 3) * (F(1, 9) + F(1, 6))
    three = F(16, 7) * (F(9, 4) - 1) * (F(1, 64) + F(4, 160))
    rest = F(16, 7) * F(3, 4) * F(25, 16) * (F(1, 4) + F(4, 5)) * F(1, 32)
    require([main, principal, div, three, rest] ==
            [F(2, 27), F(7, 240), F(5, 27), F(13, 112), F(45, 512)],
            "summation bounds")
    return F(1, 10), main * principal, div + three + rest


def check_gap(squares, limits):
    require(all(F(n, 1000) ** 2 > s for n, s in zip(limits, squares)),
            "rounded upper bounds")
    require(sum(limits) < 1000, "strict gap")


def cyclic_rows():
    rows = tests = 0
    for k in (3, 5, 7, 9, 15, 21, 25, 27, 35, 45):
        pairs = set()
        for j in range(2, k):
            g = gcd(k, j)
            h, a = k // g, j // g
            require(h >= 3 and (h, a) not in pairs, "row indexing")
            pairs.add((h, a))
            require(row_weights(k, j, 1) == 1, "isolated fundamental")
            rows += 1
            srow = F()
            for ell in range(2, 3 * h + 2):
                mult = row_weights(k, j, ell)
                target = 2 if ell % h == 0 else int(ell % h in (1, h - 1))
                require(mult == target, "discrete projection")
                tests += 1
                if mult == 0:
                    continue
                n = ell * j
                require(F(j*j-1, n*n-1) <= F(1, ell**2), "inverse support")
                if n <= k:
                    require(a == 1 and n in (k-j, k), "lower aliases")
                else:
                    srow += F(mult**2 * (k*k-j*j), ell**4 * (n*n-k*k))
            if a == 1:
                upper = F(2, 3*h*h)
            else:
                upper = (F(16, 7) * (F(h*h, a*a)-1) *
                         (F(1, (h-1)**6) + F(4, 5*(h-1)**5)))
            require(srow <= upper, "partial row bound")
    return rows, tests


def midpoint(v, vp, vpp):
    # Taylor coefficients in the centered step parameter t. V=v^(-2).
    V0 = 1/v**2
    V1 = -2*vp/v**3
    V2 = 3*vp**2/v**4 - vpp/v**3
    sine2 = V0*vp/2 + V1*v
    deficit2 = V0*v**2/2
    deficit4 = (V0*(vp**2/8 + v*vpp/6 - v**4/24)
                + V1*v*vp/2 + V2*v**2/2)
    # Integrals over [-a/2,a/2] give a^3/12 and a^5/80.
    return deficit2/12, sine2/12, deficit4/80 - (sine2/12)**2/(2*V0)


def check_endpoints():
    count = 0
    for v in map(F, (1, 2, 3)):
        for p in (F(-2, 3), F(0), F(4, 5)):
            for t in (F(-1), F(0), F(7, 4)):
                data = midpoint(v, p, t)
                require(data == (F(1, 24), -p/(8*v**2),
                                 -t/(240*v) - v**2/1920), "midpoint")
                count += 1
    normal = F(1920, 2*64)
    quadratic = (F(1, 3)+F(1, 4))*F(1920, 2*80)
    require(quadratic == 7 and quadratic-normal == -8, "averaged sign")
    for r in (F(-9, 10), F(-1, 3), F(0), F(1, 2), F(99, 100)):
        a = 1-r
        require((2*a-a*a)/4 == (1-r*r)/4 > 0, "antipodal deficit")
    require(-9*binomial(F(1, 3), 2) == 1, "G quadratic")
    require(binomial(F(-1, 3), 2) == F(2, 9), "U quadratic")
    g4 = -9*binomial(F(1, 3), 4)
    k4 = -binomial(F(1, 2), 2) - g4/2
    require((g4, k4) == (F(10, 27), F(-13, 216)), "width quartic")
    # cos^3 x = (3 cos x + cos 3x)/4, f=-cos x.
    require((-1)*(-4*k4/8) == F(-13, 432), "width determinant")
    for d in (1, 2, 3, 6, 12):
        leading = -F(16, 9)*d*(d-1) + F(56, 27)*d*d
        require(leading == F(8, 27)*d*(d+6) > 0, "complex zero")
    return count


def alpha(n):
    return F(2+8*n*n, 9)


def check_weights():
    tests = 0
    for k in (3, 5, 9, 15):
        require(alpha(2) < alpha(k) < alpha(k+1), "saddle signs")
        lam = alpha(k) + F(1, 20)

        def weight(n):
            return 1 / ((n*n-1)**2 * (alpha(n)-lam))

        for a in range(2, 7):
            q = a*k
            for l in range(2, 9):
                require(0 < weight(l*q)/weight(q) <= F(1, l**6), "tail")
                tests += 1
    require(F(1, 16)+F(1, 24) < 1, "unique maximum bound")
    return tests


def negative_controls(squares):
    rejected = 0
    for wrong in ((316, 47, 624), (317, 46, 624), (317, 47, 623),
                  (329, 47, 624)):
        try:
            check_gap(squares, wrong)
        except ValueError:
            rejected += 1
        else:
            raise AssertionError("accepted invalid rounding")
    for k in (4, 6, 10, 12, 30):
        n = k // 2
        require(row_weights(k, n, 1) == 2, "conjugate collision")
        # A sine at n averages to zero unless j|n. In that case the
        # surviving sine is zero at all rotations s*2pi/k.
        for j in range(2, k):
            if n % j == 0:
                require(all((2*n*s) % k == 0 for s in range(k)),
                        "invisible sine")
        require(k*k-n*n > 0, "negative direction survives")
        rejected += 1
    return rejected


if __name__ == "__main__":
    squares = gap_bounds()
    check_gap(squares, (317, 47, 624))
    print("PASS (12) squared bounds:", *squares)
    print("PASS rational upper sum: 988/1000 < 1")
    print("PASS odd-order rows and residue checks:", *cyclic_rows())
    print("PASS midpoint triples:", check_endpoints())
    print("PASS averaged correction, antipodal deficit, width jets and zero orders")
    print("PASS saddle signs and weight ratios:", check_weights())
    print("PASS negative controls (4 bad bounds and 5 even orders):",
          negative_controls(squares))
    print("Finite arithmetic only. The analytic arguments require review.")
