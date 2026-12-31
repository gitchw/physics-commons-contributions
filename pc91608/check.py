"""Exact finite checks for PC-91608. The existence argument is in proof.md."""
from fractions import Fraction as F
from math import comb

R, e, y = F(3, 2), F(1, 32), F(1, 32)
L, C, D, E, U = F(-7, 2), F(-7, 4), F(-8, 5), F(-31, 20), F(3, 2)
s, lam = 32, F(25, 23)


def require(test, why):
    if not test:
        raise ValueError(why)


def log_bounds(v):
    z = (v - 1) / (v + 1)
    require(0 <= z < 1, "log series domain")
    low = 2 * sum(z**j / j for j in range(1, 129, 2))
    return low, low + 2 * z**129 / (129 * (1 - z*z))


def geometry(mass=F(99, 64), offset=y, left=L, cut=D, rate=lam, order=s):
    require(32 * offset == 1, "time scaling")
    # Integrate kappa in u = r^2. The added cubic stops at u = e^2.
    core = sum(F(4 * (-1)**j * comb(3, j), j+1) for j in range(4))
    require(core == 1 and F(5, 4)*R**2 - R**4/4 + (core-1)/32 == mass,
            "mass")
    require(F(5, 4) - R**2/2 - 1/(32*R**2) == F(1, 9), "edge")
    require(F(5, 4) + (4/e**2 - 1/R**2)/32 > 1, "center")
    # Small core, rest of core, and strict convexity outside the core.
    require(8*(1-e**2)**3 > 4 and 24*e**4 < F(68, 9), "small core")
    require(8*e**2 < F(68, 9) and 4*24 > F(68, 9)**2, "slope signs")

    def slope(r):
        return 8*r**3 - F(68, 9)*r - 1/r

    def time(r, sign):
        base = 2*(r*r-1)**2 - F(25, 8) - (1-r*r/R**2)/2
        return tuple(base + b + sign*r for b in log_bounds(R/r))

    i, j, q = F(1, 16), F(4, 5), F(6, 5)
    require(e < i < j < q < R, "radius order")
    require(slope(e) < -1 and -24 < slope(i) < slope(j) < -1,
            "inner slopes")
    require(1 < slope(q) < slope(R) == 15, "outer slopes")
    require(time(R, 0) == (0, 0), "normalization")
    require(left < C < cut < E < U, "cover and spare interval")
    require(time(i, 1)[0] > U and time(j, 1)[1] < C, "inner cover")
    require(time(q, -1)[1] < left and time(R, -1)[0] > E, "outer cover")
    require(E + 2*R < U and C - 2*j > left, "opposite endpoints")
    require(1 < rate <= min(1+F(2, 23), 1+F(2, 14)), "expansion")
    require(4 < rate**(2*order+1), "squared noncollapse inequality")


# Ascending rational polynomial coefficients. Integrals run from 0 to 1.
def mul(p, q):
    out = [F(0)] * (len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def power(p, k):
    out = [F(1)]
    for _ in range(k):
        out = mul(out, p)
    return out


def integral(p, shift):
    return sum(a / (j+shift+1) for j, a in enumerate(p))


def angular(n, k, sign):
    # Coefficient of x^(n-k) r^k in the angular mean of
    # (x + sign*r - r*cos(theta))^n.
    return comb(n, k) * sum(
        comb(k, j) * sign**(k-j) * F(comb(j, j//2), 2**j)
        for j in range(0, k+1, 2)
    )


def strip(sign, orientation=1, radial_weight=1):
    # Smooth toy inverse branches on [0,1] with a crossing at 1/2.
    # P-p = (x - 3*x^2 + 2*x^3)/64. Both keep the slope sign.
    p = [F(2), F(sign, 4)]
    P = [p[0], p[1]+F(1, 64), F(-3, 64), F(2, 64)]
    require(sum(P) == sum(p) and F(1+6+6, 64) < abs(p[1]), "toy geometry")

    def moment(v, n):
        dv = [j*a for j, a in enumerate(v) if j]
        return sign * sum(
            angular(n, k, sign) * integral(mul(dv, power(v, k+1)), n-k)
            for k in range(n+1)
        )

    def slab(v, n):
        # Integrate the cumulative strip against -n*t^(n-1) / (2*pi).
        return -n * orientation * sign * sum(
            angular(n-1, k, sign) * integral(power(v, k+radial_weight+1),
                                             n-1-k) / (k+radial_weight+1)
            for k in range(n)
        )

    residuals = []
    for n in range(1, 8):
        diff = moment(P, n) - moment(p, n)
        require(diff == slab(P, n) - slab(p, n), "signed strip moment")
        residuals.append(diff)
    require(any(residuals), "nontrivial toy test")


def jet(sign, exponent=s+1):
    # Local P(x) = const + a*x + b*x^2 + u*x^s.
    # Revert Z = G(x)-G(0) as a polynomial modulo Z^(s+1).
    a, b = F(sign, 5), F(1, 7)
    slope = 1 + 2*sign*a

    def qtop(u):
        x = [F(0), 1/slope]
        for k in range(2, s+1):
            square = sum(x[j]*x[k-j] for j in range(1, k))
            high = u*x[1]**s if k == s else 0
            x.append(-2*sign*(b*square + high) / slope)
        # Q-Q(0) = (Z-x(Z))/(2*sign).
        return -x[s]/(2*sign)

    require(qtop(1)-qtop(0) == 1/slope**exponent, "inverse jet factor")


def run():
    geometry()
    print("PASS exact mass, normalization, core, three crossings and strict overlap")
    print("PASS rational delay cover, expansion >= 25/23 and 4 < (25/23)^65")
    for sign in (1, -1):
        strip(sign)
        jet(sign)
    print("PASS both signs, crossing toy strips, moments 1 through 7")
    print("PASS both signs, inverse jet multiplier through order 32")
    bad = [
        ("mass", lambda: geometry(mass=F(100, 64))),
        ("offset", lambda: geometry(offset=F(1, 16))),
        ("cover gap", lambda: geometry(cut=F(-9, 5))),
        ("opposite endpoint", lambda: geometry(left=F(-3))),
        ("expansion", lambda: geometry(rate=F(6, 5))),
        ("insufficient order", lambda: geometry(order=2)),
        ("orientation", lambda: strip(-1, orientation=-1)),
        ("missing radial weight", lambda: strip(1, radial_weight=0)),
        ("wrong jet power", lambda: jet(-1, exponent=s)),
    ]
    for label, test in bad:
        try:
            test()
        except ValueError:
            print("REJECT", label)
        else:
            raise RuntimeError("accepted negative control " + label)
    print("PASS", len(bad), "negative controls")
    print("Finite checks only. See proof.md for the all-frequency existence proof.")


if __name__ == "__main__":
    run()
