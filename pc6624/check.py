"""Finite checks for PC-6624. Standard library only. No files or network."""

from fractions import Fraction as Q
from math import cos, isclose, pi, prod, sin, sqrt


def require(ok, what):
    if not ok:
        raise ValueError(what)


def radial():
    # Independent angular quadrature for the harmonic-sector profiles
    # u_k = sqrt(2) r^(k/2) |sin(k theta/2)|, with H_k(1) = 1.
    # Use midpoints and odd k or powers of two below the sampling frequency.
    for k in (1, 2, 3, 4, 5, 8):
        for r in (Q(1, 4), Q(1, 2), Q(3, 4)):
            h = ht = htt = rhs = 0.0
            for j in range(256):
                a = k * pi * (j + 0.5) / 256
                amp = sqrt(2 * float(r) ** k)
                v = amp * abs(sin(a))
                vt = k * v / 2
                va2 = (amp * k * cos(a) / 2) ** 2
                h += v * v
                ht += 2 * v * vt
                htt += 2 * (vt**2 + va2)
                rhs += 2 * ((vt - v / 2) ** 2 + va2 - v**2 / 4)
            expected = float(r**k)
            for value, target in ((h, expected), (ht, k * expected),
                                  (htt, k**2 * expected),
                                  (rhs, k * (k - 1) * expected)):
                require(isclose(value / 256, target, abs_tol=1e-12,
                                rel_tol=1e-12), "angular identity")
            require((r**k == r) == (k == 1), "slit equality")
            require((r**k < r) == (k > 1), "multiple sectors")
    print("PASS radial means and energy identity, 6 profiles x 3 radii")
    print("NEGATIVE strict scalar bound fails for the single slit, H(1/4)=1/4")

    # log^+(64 r) / log(64) is subharmonic and harmonic where positive.
    # It vanishes near 0 but misses the zero condition on outer circles.
    h = Q(4, 6)**2
    require(h > Q(1, 4), "missing circle zeros should break the estimate")
    print("NEGATIVE center zero alone fails, normalized log profile H(1/4)=4/9")


def triangular():
    # Multiply varying rational matrices, with no common diagonalizing basis.
    # These are algebraic tests, not derivative samples from a dynamical system.
    delta = Q(1, 4)
    c, a1 = Q(3, 10), Q(2, 5)
    q = max(a1, delta / c)
    C = Q(2)
    a = h = Q(1)
    b = Q(0)
    factors = []
    minimum = Q(1)
    for i in range(48):
        # Changing tangent norms create a coboundary in the contracting entry.
        before = (1, 2, 1)[i % 3]
        after = (1, 2, 1)[(i + 1) % 3]
        B = (Q(1, 3), Q(3, 8), Q(7, 20))[i % 3]
        x = B * after / before
        y = Q((i * 11) % 13 - 6, 6)
        z = delta / x
        a, b, h = x * a, x * b + y * h, z * h
        factors.append(B)
        minimum = min(minimum, x)
        n = i + 1
        require(a == prod(factors) * after, "telescope")
        require(a * h == delta**n, "determinant")
        require(c**n / C <= a <= C * a1**n, "line")
        require(h <= C * (delta / c)**n, "quotient")
        require(abs(b) <= n * C**2 * q**(n - 1), "off-diagonal")
    require(minimum < c, "derivative and parameter scale differ")
    print("PASS 48 rational triangular products, determinant and both rates")
    require(minimum == Q(3, 16), "minimum")
    print("NEGATIVE dropping the tangent ratio fails, min entry=3/16 < 3/10")


def multipliers():
    # H(x,y) = (x^2 + 7x - y, x). A fixed point (x,x) has determinant
    # 1 and trace t=2x+7. For |t|>2 the smaller modulus rho lies in (0,1)
    # and |t| = rho + 1/rho, strictly decreasing in rho on that interval.
    cut = Q(1, 4)
    traces = []
    for x in (0, -5):
        require(x*x + 7*x - x == x, "fixed point")
        t = abs(2*x + 7)
        require(t > 2, "saddle")
        traces.append(t)
    require(traces[0] > cut + 1/cut > traces[1], "one saddle misses cut")
    print("NEGATIVE one fixed saddle passes and another fails, |tr|=7 and 3")
    # Synthetic periodic data. Test strict inequalities, powers and reversal.
    beta = Q(3, 10)
    count = 0
    for delta in (Q(1, 2), Q(1), Q(2)):
        for n in (1, 2, 5):
            for rate in (Q(1, 5), beta, Q(2, 5)):
                stable = rate**n
                unstable = delta**n / stable
                require(stable < 1 < unstable, "saddle spectrum")
                require((stable <= beta**n) == (unstable >= (delta/beta)**n),
                        "threshold orientation")
                for repeats in (1, 3, 7):
                    require((unstable**repeats < (delta/beta)**(n*repeats))
                            == (stable > beta**n), "closing direction")
                    require((1/unstable) * (1/stable) == (1/delta)**n,
                            "inverse spectrum")
                    count += 1
    print(f"PASS {count} exact multiplier cases including equality and inversion")


def closing():
    # Bounds for the sequence map and both cones in the chosen max norm.
    small, large = Q(1, 4), Q(4)
    e, shift = Q(1, 8), Q(1, 4)
    lip = max(small + e, (1+e)/large)
    radius = max(small + e + shift, (1+e+shift)/large)
    require(lip == Q(3, 8) and radius == Q(5, 8), "sequence contraction")
    require(large-e > 2 and 1/(small+e) > 2, "cone growth")
    require(max(small+1, (1+1)/large) > 1, "large error not certified")
    print("PASS closing bounds, Lipschitz <= 3/8, image radius <= 5/8")
    print("NEGATIVE replacing 1/8 by 1 loses the contraction certificate")


if __name__ == "__main__":
    print("PC-6624 | auxiliary tests only | no official checking program")
    radial()
    triangular()
    multipliers()
    closing()
    print("PASS finite tests only. No parameter classification or proof verdict.")
