"""Exact consistency checks for PC-9144. No pole computation or proof assistant."""
from collections import Counter
from fractions import Fraction as F
from itertools import product


def check(ok, message):
    if not ok:
        raise ValueError(message)


def reject(name, test):
    try:
        test()
    except ValueError:
        print("PASS negative control:", name)
    else:
        raise RuntimeError("invalid variant passed: " + name)


# Formal monomials, with independent bases r, r^d, D^d, x, y, m and k.
# The arbitrary small losses are tracked separately in the proof.
def vec(*args):
    return tuple(map(F, args))


def add(*terms):
    return tuple(map(sum, zip(*terms, strict=True)))


def scale(a, term):
    return tuple(a * t for t in term)


def exponents(c_power=F(2, 3), include_reverse=True, r_to_h=F(1, 2)):
    r, w, D, x, y, m, k = [
        vec(*(int(i == j) for i in range(7))) for j in range(7)
    ]
    # Lines, effective rectangular constant, and marked squares.
    curves = add(y, D, scale(-2, w), scale(-1, m))
    constant = scale(-1, add(D, m))
    total = add(curves, x, scale(-1, w), scale(-1, k))
    large = scale(3, add(scale(c_power, constant), scale(F(-2, 3), w),
                         scale(F(1, 3), curves), scale(-1, k)))
    energy = add(scale(5, w), scale(2, add(m, k)),
                 scale(F(1, 2), add(total, large)))
    check(energy == vec(0, F(3, 2), 0, F(1, 2), 1, 0, 0), "pin energy")
    space = add(energy, scale(-1, y)) if include_reverse else x
    row = add(scale(F(1, 2), x), scale(F(1, 4), add(space, energy)),
              scale(F(-1, 4), r))
    transposed = list(row)
    transposed[3], transposed[4] = row[4], row[3]
    levels = scale(F(1, 2), add(row, transposed, scale(-1, x), scale(-1, y)))
    check(levels == vec(F(-1, 4), F(3, 4), 0, 0, 0, 0, 0), "level bound")
    gap = add(scale(r_to_h, levels), scale(F(1, 2), r), scale(-1, w))
    check(gap == vec(F(3, 8), F(-5, 8), 0, 0, 0, 0, 0), "gap")


def cutoffs():
    # All expressions compared by differences below are affine in d.
    for d in (F(1, 3), F(1, 2), F(3, 5)):
        gap = (3 - 5*d)/8
        cutoff = F(1, 2) - gap
        check(cutoff - d/2 == (1+d)/8, "distance to target")
        check(d - cutoff == (3*d-1)/8, "pressure improvement")
        check(gap - (F(2, 5)-3*d/4) == (5*d-1)/40, "CD comparison")
        check((7*d+2)/12 - cutoff == (1-d)/24, "WP comparison")
        check(min(2*d, 2-2*d) >= d, "mark condition")
        if d == F(1, 2):
            check((gap, cutoff) == (F(1, 16), F(7, 16)), "half dimension")
    print("PASS formal exponents, pressure, CD, WP, target and d=1/2")


def jets():
    # Both orderings, including coincident and nearby labels.
    count = 0
    points = [F(2), F(129, 64), F(5, 2), F(3)]
    for z, zz, p, delta in product(points, points, (F(-1), F(0)), (F(-1, 8), F(1, 4))):
        u, v = 1/(p-z), 1/(p-zz)
        U, J = u+v, -(u*u+v*v)
        V = (U*U+J)/2
        check(V == u*v and -2*J-U*U == (u-v)**2, "jet coordinates")
        check((U+2*delta*V)/(1+delta*U+delta**2*V)
              == 1/(p+delta-z)+1/(p+delta-zz), "jet transport")
        count += 1
    print("PASS reciprocal jet identities:", count)


# Rational Schottky example. Each generator maps the exterior of the
# radius-one interval about its inverse center to its own interval.
CENTERS = (-6, -2, 2, 6)
ID = (1, 0, 0, 1)


def mat(i):
    a, b = CENTERS[i], CENTERS[i ^ 1]
    return (a, -a*b-1, 1, -b)


def mul(M, N):
    a, b, c, d = M
    e, f, g, h = N
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)


def matrix(word):
    M = ID
    for i in word:
        M = mul(M, mat(i))
    return M


def act(M, t):
    a, b, c, d = M
    return F(a*t+b, c*t+d)


def interval(word):
    M = matrix(word[:-1])
    t = CENTERS[word[-1]]
    return act(M, t-1), act(M, t+1)


def cylinders(wrong_pole=False):
    r0 = F(1, 128)
    pending = [(i,) for i in range(4)]
    pins = Counter()
    depth = set()
    while pending:
        word = pending.pop()
        lo, hi = interval(word)
        check(lo < hi and len(word) <= 12, "orientation or termination")
        if hi-lo > r0:
            pending.extend(word+(j,) for j in range(4) if j != (word[-1] ^ 1))
            continue
        depth.add(len(word))
        prefix = word[:-1]
        a, b, c, d = matrix(prefix)
        check(a*d-b*c == 1 and c != 0, "matrix")
        pole = F(d if wrong_pole else -d, c)
        pins[pole] += 1
        rev = tuple(i ^ 1 for i in reversed(prefix))
        left, right = interval(rev)
        check(left <= pole <= right, "inverse cylinder")
        center = CENTERS[word[-1]]
        check(abs(center-pole) > 1, "separation")
        for t in (center-1, center, center+1):
            check(act((a, b, c, d), t) == F(a, c)+1/(c*c*(pole-t)),
                  "Mobius identity")
    check(len(depth) >= 2 and max(pins.values()) > 1, "variable depth and repeated pins")
    print("PASS rational stopping partition: labels", sum(pins.values()),
          "distinct pins", len(pins), "depths", sorted(depth))


def differences(masses):
    return [sum(masses[i]*masses[(i-j) % 4] for i in range(4)) for j in range(4)]


def fourth_trace(nu, tau, factor=4):
    # Exact finite counterpart on Z/4. cos(pi*n/2) is integral.
    a, b = differences(nu), differences(tau)
    cosine = (1, 0, -1, 0)
    trace = sum(a[i]*b[j]*cosine[(i*j) % 4] for i, j in product(range(4), repeat=2))
    energy1, energy2 = sum(x*x for x in a), sum(x*x for x in b)
    check(trace >= 0 and trace**2 <= factor*energy1*energy2, "fourth trace")


def discrete_tests():
    measures = list(product(range(3), repeat=4))[1:]
    for nu, tau in product(measures, repeat=2):
        fourth_trace(nu, tau)
    print("PASS cyclic fourth trace, ordered nonzero measure pairs:", len(measures)**2)


def endpoint(cutoff, base):
    # A theorem for every loss only transfers to a strictly larger cutoff.
    check(cutoff > base, "strict slack for the loss")


if __name__ == "__main__":
    exponents()
    cutoffs()
    jets()
    cylinders()
    discrete_tests()
    endpoint(F(11, 24), F(7, 16))
    reject("wrong incidence power", lambda: exponents(c_power=F(1, 3)))
    reject("omitted cylinder estimate", lambda: exponents(include_reverse=False))
    reject("r taken as h", lambda: exponents(r_to_h=1))
    reject("incorrect inverse pole sign", lambda: cylinders(wrong_pole=True))
    reject("omitted Plancherel factor", lambda: fourth_trace((1, 0, 0, 0), (1, 1, 1, 1), 1))
    reject("loss removed at equality", lambda: endpoint(F(7, 16), F(7, 16)))
    reject("claimed PC-9144 endpoint", lambda: endpoint(F(1, 4), F(7, 16)))
    print("Local consistency checks only. The analytic proof requires expert review.")
