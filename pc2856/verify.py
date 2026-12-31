"""Small exact checks for PC-2856. No external dependencies or file access."""

from fractions import Fraction as Q
from itertools import product
from math import inf


def check(condition, label):
    if not condition:
        raise RuntimeError(label)


def transpose(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    cols = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def scale(c, a):
    return [[c * x for x in row] for row in a]


def subtract(a, b):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def block(a, b, c, d):
    return [x + y for x, y in zip(a + c, b + d)]


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j * x * det([r[:j] + r[j + 1:] for r in a[1:]])
               for j, x in enumerate(a[0]) if x)


I = [[1, 0], [0, 1]]
Z = scale(0, I)
I4 = block(I, Z, Z, I)
# d(lambda)((a,b),(c,d)) = b.c - a.d in horizontal, vertical coordinates.
OMEGA = block(Z, scale(-1, I), I, Z)


def symplectic(a):
    return mul(mul(transpose(a), OMEGA), a) == OMEGA


def jacobi_checks():
    # Use position and velocity, without changing to the two graph coordinates.
    # Solve Z'' = Z, then apply normal holonomy to both entries.
    rotations = [I, scale(-1, I), [[0, -1], [1, 0]],
                 [[Q(3, 5), Q(-4, 5)], [Q(4, 5), Q(3, 5)]],
                 [[1, 0], [0, -1]]]
    count = 0
    for hol, e in product(rotations, (Q(101, 100), Q(2), Q(7, 3))):
        check(mul(transpose(hol), hol) == I, "bad orthogonal sample")
        ch, sh = (e + 1/e)/2, (e - 1/e)/2
        flow = block(scale(ch, I), scale(sh, I), scale(sh, I), scale(ch, I))
        ret = mul(block(hol, Z, Z, hol), flow)
        check(symplectic(ret), "transverse pairing lost")
        power, parallel = I4, I
        for k in range(1, 9):
            power, parallel = mul(ret, power), mul(hol, parallel)
            gap = det(subtract(power, I4))
            check(gap != 0, "degenerate return")
            predicted = (det(subtract(scale(e**k, parallel), I))
                         * det(subtract(scale(e**(-k), parallel), I)))
            check(gap == predicted, "holonomy or splitting error")
            count += 1
    print(f"Jacobi returns: {count} exact 4x4 determinants, all nonzero")
    # The flat Jacobi equation has Z(t)=a+t b in a parallel frame.
    flat = block(I, I, Z, I)
    check(symplectic(flat) and det(subtract(flat, I4)) == 0, "flat control")
    neg = scale(-1, I4)
    check(det(subtract(neg, I4)) != 0 and mul(neg, neg) == I4, "iterate control")
    check(not symplectic(block(I, Z, Z, scale(2, I))), "bad pairing control")
    print("Controls: flat unit eigenvalue, -I degenerates on iteration, bad pairing detected")


# Ascending polynomial coefficients, used to verify all t in [0,1].
def times(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def plus(a, b, factor=1):
    length = max(len(a), len(b))
    v = [x + factor*y for x, y in zip(a + [0]*(length-len(a)),
                                      b + [0]*(length-len(b)))]
    while len(v) > 1 and v[-1] == 0:
        v.pop()
    return v


def crossing_checks():
    # Psi = rotation times diag(d,1/d), d=1+t. The complex number
    # (1-t + i*sign*t)^2 / |1-t + i*sign*t|^2 makes a signed half turn
    # for sign = +/-1. For sign=0 use identity rotation.
    # Compute CZ from regular crossings (G, Prop. 21), not a bundle frame.
    indices = {}
    for sign in (-1, 0, 1):
        x, y, d = ([1, -1] if sign else [1]), [0, sign], [1, 1]
        den = plus(times(x, x), times(y, y))
        c = plus(times(x, x), times(y, y), -1)
        s = times([2], times(x, y))
        check(plus(times(c, c), times(s, s)) == times(den, den), "rotation")
        # det(I-Psi) = 2 - trace(Psi). Clear the positive denominator den*d.
        num = plus(times([2], times(den, d)), times(c, plus(times(d, d), [1])), -1)
        check(num == ([0, 0, 3, 6] if sign else [0, 0, -1]), "extra crossing")
        # No root except t=0. Compute the derivative at 0 by the quotient rule.
        cdot, sdot = (c+[0])[1]-(den+[0])[1], (s+[0])[1]
        tangent = [[cdot+d[1], -sdot], [sdot, cdot-d[1]]]
        form = mul([[0, 1], [-1, 0]], tangent)  # -J0 Psi'(0)
        check(form == transpose(form) and det(form) != 0, "irregular crossing")
        half_signature = 0 if det(form) < 0 else (1 if form[0][0] > 0 else -1)
        check(half_signature == sign, "crossing vs line winding")
        indices[sign] = half_signature
    # Two reversing line loops and one constant line. Only signed end data
    # with extending determinant are tested as compatible boundary data.
    check(indices[1] + indices[-1] - indices[0] == 0, "two positive ends")
    check(indices[1] + indices[0] - indices[1] == 0, "opposite ends")
    check(indices[1] + indices[0] + indices[1] != 0, "wrong end sign undetected")
    check(indices[1] + indices[1] - indices[0] != 0, "parity alone is insufficient")
    print("Crossing forms: CZ = -1, 0, 1. Wrong end sign and parity-only test rejected")
    # Endpoint shear in a fixed real Lagrangian stabilizer, with repeated
    # eigenvalues and nondiagonal blocks. Shear need not vanish.
    a = [[2, 1], [0, 2]]
    inv_t = [[Q(1, 2), 0], [Q(-1, 4), Q(1, 2)]]
    base = block(a, Z, Z, inv_t)
    for t in [Q(i, 8) for i in range(9)]:
        psi = block(a, mul(a, scale(t, [[1, 2], [2, -1]])), Z, inv_t)
        check(symplectic(psi) and det(subtract(psi, I4)) ==
              det(subtract(base, I4)) != 0, "shear homotopy")
    bad = block(a, mul(a, [[0, 1], [0, 0]]), Z, inv_t)
    check(not symplectic(bad), "nonsymmetric shear")
    print("Shear: 9 symplectic samples, nonsymmetric mutation rejected")


def index_checks():
    # W, Corollary 7.11 and (7.4): fixed-domain index, then subtract
    # automorphisms and add moduli of punctured domains. Assume end terms cancel.
    count = 0
    for n, h, p, q in product(range(2, 10), range(6), range(1, 7), range(7)):
        closed = 2 - 2*h
        ends = p + q
        fixed = n*closed - (n-1)*ends
        auto_minus_moduli = 3*closed - 2*ends
        index = fixed - auto_minus_moduli
        check(index == (n-3)*(closed-ends), "index mismatch")
        if n >= 3:
            if index >= 1:
                check((h, p, q) == (0, 1, 0) and n > 3, "unexpected topology")
            if (h, p, q) == (0, 1, 0):
                check(fixed == n+1 < 2*n-1, "plane evaluation dimension")
        if n == 2 and (h, p, q) == (0, 2, 1):
            check(index == 1, "dimension-three exception")
        count += 1
    print(f"Index: {count} tuples, including planes, n=3 and contact dimension three")


def incidence_checks():
    # Enumerate every subcollection of cylinders, with two different
    # trajectories of equal period. 'x' is on no cylinder.
    periods = (Q(2, 3), Q(2, 3), Q(7, 4))
    subsets = [tuple(i for i, bit in enumerate(bits) if bit)
               for bits in product((0, 1), repeat=len(periods))]
    count = 0
    for k in range(1, 5):
        for points in product((0, 1, 2, 'x'), repeat=k):
            value = min((sum(periods[i] for i in group)
                         for group in subsets if all(p in group for p in points)),
                        default=inf)
            expected = inf if 'x' in points else sum(periods[i] for i in set(points))
            check(value == expected, "collection infimum")
            count += 1
    # Pullback of lambda to the cylinder is T dt. Integrate the derivative
    # of a piecewise affine monotone cutoff over the successive strips.
    rho = [Q(0), Q(1, 5), Q(1, 2), Q(3, 4), Q(1)]
    for period in periods:
        energy = sum((b-a)*period for a, b in zip(rho, rho[1:]))
        check(energy == period > period-period, "positive action vs area")
    print(f"Incidence: {count} tuples, repeated or equal-period orbits and missed points")
    print("Cylinder: cutoff integral positive even with zero action difference")


if __name__ == "__main__":
    jacobi_checks()
    crossing_checks()
    index_checks()
    incidence_checks()
    print("PASS: finite model checks only. Analytic proof requires expert review.")
