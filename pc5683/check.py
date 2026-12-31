"""Finite algebra checks accompanying the proof. Run with python -B check.py."""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def negative(label, test):
    try:
        test()
    except AssertionError:
        print("REJECTED as intended |", label)
        return
    raise AssertionError("undetected mutation: " + label)


def box():
    # Use exp(-1) < 1/2. All pressure values in the box exceed 1/2.
    min_jump = Q(15, 16) - Q(1, 16)
    max_jump = Q(17, 16) + Q(1, 16)
    require((2 - 1) * Q(1, 2) < min_jump**2, "lower endpoint")
    require(max_jump**2 < (1 + Q(7, 4)) * Q(1, 2), "upper endpoint")


def edge(speed, d, w, p, f, e, area, orientation=1):
    # Independent inputs for the pressure and primitive at the middle volume.
    # Impose just the two jump equations and the specified trapezoid defect.
    z = p - e / 2
    pi = z + speed**2 * d
    ui = w + speed * d
    fi = f + d * (pi + p) / 2 + area
    qgap = ui * pi - w * z
    egap = fi + ui**2 / 2 - (f + w**2 / 2 + e)
    B = qgap - speed * egap
    require(B == speed * (-area + (1 - d / 4) * e), "entropy expansion")
    # On the left the exterior is the minus trace, on the right the plus.
    defect = orientation * (B if speed > 0 else -B)
    return defect


def edge_tests(orientation=1):
    for speed, d, w in product(map(Q, (-2, -1, 1, 2)),
                               (Q(1, 3), Q(2), Q(5)), (Q(-2, 5), Q(7, 3))):
        p, f, area = Q(1, 3), Q(5, 11), Q(1, 17)
        args = speed, d, w, p, f
        require(edge(*args, area / 2, area, orientation) < 0, "dissipation")
        if d < 4:
            require(edge(*args, area / (1 - d / 4), area) == 0, "equality")


def match(sign=1):
    # Row-by-row interpolation on both tangents, allowing independent
    # pressure and primitive values. This tests the algebra of (4).
    a = Q(-3, 4)
    for v, u, p in product((Q(1), Q(6, 5)), (Q(1, 2), Q(1)),
                           (Q(1, 3), Q(2, 5))):
        vl, ul, pl = Q(1), Q(-1, 2), Q(1, 3)
        j = u - ul
        b = (p - pl - a * j) / (j - sign * a * (v - vl))
        require(b > 0, "outward speed")
        left = ((pl, -ul), (-ul, vl), (-ul * pl, ul**2 / 2 + Q(1, 5)))
        right = ((p, -u), (-u, v), (-u * p, u**2 / 2 + Q(3, 8)))
        rows = []
        for (x, y), (z, w) in zip(left, right):
            lval, rval = x + a * y, z + b * w
            B = (rval - lval) / (b - a)
            A = lval - a * B
            require(A + a * B == lval and A + b * B == rval, "tangents")
            rows.append((A, B))
        require(rows[0][1] == rows[1][0], "upper block symmetry")


def packets(last=-1):
    weights = (1, -3, 3, last)
    for n in range(12):
        start = Q(1, 5) + Q(n, 10 * (n + 1))
        h = Q(1, 30 * 2**n * (n + 1) * (n + 2))
        require(start + 3 * h * 2**n == Q(1, 5) + Q(n + 1, 10 * (n + 2)),
                "block width")
        for idx in {0, 2**n - 1}:
            r = start + 3 * h * idx
            knots = [r + j * h for j in range(4)]
            for k in range(3):
                require(sum(c * x**k for c, x in zip(weights, knots)) == 0,
                        "affine reset")
            for t in (Q(1, 64), Q(1), Q(13, 7)):
                # Endpoint values of (5), with delta scaled out.
                vals = []
                for x in knots:
                    v = sum(c * max(0, t * (x - a)) for c, a in zip(weights, knots))
                    u = sum(c * a * max(0, t * (x - a)) for c, a in zip(weights, knots))
                    vals.append((v, u))
                gap = [(2 * vals[1][k] - vals[0][k] - vals[2][k]) / (t * h)
                       for k in (0, 1)]
                require(gap == [3, 3 * (r + h)], "two mean gaps")


def split(shift=1):
    v, b, z, k = Q(1), Q(1, 4), Q(5, 6), Q(3, 8)
    for r, s, root in product((Q(1, 7), Q(1, 4)), (Q(1, 8), Q(1, 4)),
                              (Q(-2, 3), Q(2, 3))):
        m = root**2
        rows = []
        for T in (-r, s):
            B, Z = b + root * T, z + m * T
            K = k + z * T + m * T**2 / 2 - shift * m * r * s
            rows.append(((Z, B), (B, v + T), (B * Z, K + B**2 / 2)))
        parent = ((z, b), (b, v), (b * z + root**3 * r * s, k + b**2 / 2))
        for (A, B), (C, D), (E, F) in zip(*rows, parent):
            require(C - A == root * (D - B), "rank one")
            require((s * A + r * C, s * B + r * D) == ((r+s)*E, (r+s)*F),
                    "barycenter")


def taylor(factor=24):
    # Exact coefficients through cubic order in lambda. T = x * lambda,
    # m = m0 + m1*lambda + m2*lambda^2 and e = lambda^2.
    for P, r in product((Q(1, 2), Q(7, 8)), (Q(4, 5), Q(1), Q(5, 4))):
        s = Q(7, 8) / P / r
        f3 = -P * r * s * (s - r) / factor
        p = 1 - P
        z = [p, 0, Q(-1, 2), f3]
        m = [Q(0)] * 3

        def coeff(x, j):
            # Use the exponential series directly in (C).
            dp = -P * (-x)**j / factorial(j)
            dF = p * x if j == 1 else P * (-x)**j / factorial(j)
            energy = int(j == 2) + z[j-1] * x - dF
            if j >= 2:
                energy += m[j-2] * (x**2 / 2 - r * s)
            error = z[j] + m[j-1] * x - dp + energy / 2
            return energy, error

        for j in (1, 2, 3):
            # Enforce equality of endpoint errors at this order.
            m[j-1] = (coeff(-r, j)[1] - coeff(s, j)[1]) / (r + s)
            for x in (-r, s):
                energy, error = coeff(x, j)
                require(error == 0, "cubic cancellation")
                if j < 3:
                    require(energy == (0 if j == 1 else Q(1, 8)), "energy ratio")
        require(m[0] == P and m[1] == -P * (s - r) / 2, "slope expansion")


def main():
    for title, test in [
        ("explicit open box bounds", box),
        ("entropy jump and orientation", edge_tests),
        ("asymmetric three-row matching", match),
        ("four-ray reset and slice means", packets),
        ("rank-one chords and barycenters", split),
        ("Taylor coefficients through degree three", taylor),
    ]:
        test()
        print("PASS |", title)
    negative("reverse the entropy sign", lambda: edge_tests(-1))
    negative("flip the speed denominator sign", lambda: match(-1))
    negative("drop the final ray", lambda: packets(0))
    negative("omit the energy shift in (C)", lambda: split(0))
    negative("replace 24 by 12 in (B)", lambda: taylor(12))
    print("PASS | 6 algebra checks and 5 negative controls")
    print("Scope: finite exact rational checks only. The existence proof is analytic.")


if __name__ == "__main__":
    main()
