"""Reproduce finite consequences of proof.md, using only Python integers and fractions."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


def require(test, label):
    if not test:
        raise AssertionError(label)


SCALE = 10**40


class I:
    """Intervals, rounded out to 40 decimal places at each operation."""

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        require(lo <= hi, "interval order")
        self.lo = Q((lo * SCALE) // 1, SCALE)
        self.hi = -Q((-hi * SCALE) // 1, SCALE)

    def __add__(self, other):
        v = box(other)
        return I(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) - self

    def __mul__(self, other):
        v = box(other)
        vals = [a*b for a in (self.lo, self.hi) for b in (v.lo, v.hi)]
        return I(min(vals), max(vals))

    __rmul__ = __mul__

    def inverse(self):
        require(self.lo > 0, "nonpositive denominator")
        return I(1/self.hi, 1/self.lo)

    def __truediv__(self, other):
        return self * box(other).inverse()

    def __rtruediv__(self, other):
        return box(other) * self.inverse()

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "nonnegative power")
        out = I(1)
        for _ in range(n):
            out = out * self
        return out


def box(x):
    return x if isinstance(x, I) else I(x)


def upper_envelope(*args):
    return I(max(box(x).lo for x in args), max(box(x).hi for x in args))


def exponential(x):
    x = box(x)
    if x.hi <= 0 and x.lo < 0:
        return exponential(-x).inverse()
    require(0 <= x.lo <= x.hi <= 8, "exponential domain")
    term = total = I(1)
    for n in range(1, 97):
        term = term * x / n
        total = total + term
    # All ratios beginning with term 97 / term 96 are at most 8/97.
    return total + I(0, term.hi * Q(8, 89))


def log_two():
    # Twice atanh(1/3), with each remaining term at most 1/9 of its predecessor.
    s = sum(Q(2, (2*j+1)*3**(2*j+1)) for j in range(50))
    return I(s, s + Q(2, 101*3**101)*Q(9, 8))


def bounds(t):
    L = log_two()
    F = 1 - exponential(-t)
    y = L / (1+t)
    rho = 1 - t/(exponential(t)-1)
    p = 1 - exponential(-y*(1-rho))
    M = (exponential(t*(1/p-1))-1) / ((1-p)*F) - 1/p
    require(M.lo > 0 and 0 < rho.lo <= rho.hi < t, "positive moments")
    K = upper_envelope(1, 2*(1-4*L*M))
    B = L*p*M
    W = L+B
    R = 4*L*(t+rho)
    entries = []
    for m in (1, 2, 3):
        h = 1-(1-p)**m
        entries.append(3+m*(1/h-1)-(3-m)*exponential(-R-(3-m)*W))
    H = upper_envelope(3, *entries)
    D = L*H*p**2*M/4
    U = L/(1+K*rho/4)
    require(D.hi < B.lo and (L-D).lo > y.hi, "density lower bound domain")
    require((L-D).hi < U.lo and U.hi < L.lo, "density bracket order")
    return 4*(L-D)/F, 4*U/F, 1-exponential(-U-D)


def certify(t, low, high, cap):
    lower, upper, p_b = bounds(t)
    require(Q(low) < lower.lo and upper.hi < Q(high), "density enclosure")
    require(p_b.hi < Q(cap), "bond parameter enclosure")


def expect_failure(fn, label):
    try:
        fn()
    except AssertionError as error:
        require(str(error) == label, "unexpected negative test failure")
        return
    raise AssertionError("undetected change: " + label)


def derivative_test():
    # Three collinear sites, 0 as seed, one absorbing outside bit.
    # Two-step toy distribution r2=4/5, r3=0. At beta=1/2, u=w=10 log 2,
    # each singleton has intensity 6 log 2 and each two-step path log 2.
    # Component derivatives are in w and in beta divided by log 2, respectively.
    outside = 3
    nbr = [[1, 3, 3, 3], [0, 2, 3, 3], [1, 3, 3, 3]]
    groups = defaultdict(lambda: [0, 0, 0])

    def add(root, mask, rate, dw, db):
        g = groups[root, mask & ~(1 << root)]
        g[0] += rate
        g[1] += dw
        g[2] += db

    for x in range(3):
        for v in nbr[x]:
            add(x, 1 << v, 6, 1, -8)
            if v == outside:  # Collapse all possible continuations after exit.
                add(x, 1 << outside, 4, 0, 8)
            else:
                for z in nbr[v]:
                    add(x, (1 << v) | (1 << z), 1, 0, 2)

    rows = [(x, mask, 2**r-1, dw, db) for (x, mask), (r, dw, db) in groups.items()]
    denominator = 2**sum(r for r, _, _ in groups.values())
    mass = direct_w = direct_b = rhs_w = rhs_b = 0
    for bits in product((False, True), repeat=len(rows)):
        arcs = [1 << j for j in range(3)]
        weight, dw, db = 1, 0, 0
        for live, (x, mask, odds, sw, sb) in zip(bits, rows):
            if live:
                arcs[x] |= mask
            factor, sign = (odds, 1) if live else (1, -1)
            dw = dw*factor + sign*weight*sw
            db = db*factor + sign*weight*sb
            weight *= factor
        mass += weight
        for via in range(3):
            for src in range(3):
                if arcs[src] & (1 << via):
                    arcs[src] |= arcs[via]
        if arcs[0] & (1 << outside):
            direct_w += dw
            direct_b += db
        else:
            safe = {v for v in range(3) if not arcs[v] & (1 << outside)}
            reached = {v for v in safe if arcs[0] & (1 << v)}
            for v in safe:
                d = sum(x not in safe for x in nbr[v])
                rhs_w += weight*d*(v in reached)
                rhs_b += weight*d*2*sum(x in reached for x in nbr[v])
    require(mass == denominator, "probability normalization")
    require(direct_w == rhs_w > 0, "singleton derivative")
    require(direct_b == rhs_b > 0, "continuation derivative")
    expect_failure(lambda: require(direct_b == rhs_b//4, "missing direction factor"),
                   "missing direction factor")
    print(f"Exact three-site derivative identities and total mass passed ({2**len(rows)} states).")


if __name__ == "__main__":
    derivative_test()
    for row in [(Q(1, 10), "27.6157", "28.7816", "0.513678"),
                (Q(1, 100), "277.4054", "277.9932", "0.500731"),
                (Q(1, 1000), "2772.7593", "2773.2859", "0.500066")]:
        certify(*row)
        print(f"t={row[0]}  {row[1]} < lambda_c < {row[2]}  comparison p_b < {row[3]}")
    expect_failure(lambda: certify(Q(1, 100), "277.4055", "277.9932", "0.500731"),
                   "density enclosure")
    expect_failure(lambda: certify(Q(1, 100), "277.4054", "277.9932", "0.500730"),
                   "bond parameter enclosure")
    print("Negative tests passed for missing direction factor, tighter density and smaller bond parameter.")
    print("Checks cover the toy identities and displayed enclosures only.")
