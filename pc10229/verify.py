"""Small exact spot checks for PC-10229. Standard library only.

Canonical variables are xi, eta and their conjugate momenta in each plane.
Divide each J and the Hamiltonian by i, so J/i = xi*p_xi - eta*p_eta.
The tests are algebraic evaluations in the complexification at rational
coordinates. They do not certify analytic convergence or nonintegrability.
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb


class Jet:
    """Value and eight first partial derivatives, all exact."""

    def __init__(self, value, gradient=(0,) * 8):
        self.v = F(value)
        self.g = tuple(map(F, gradient))

    def __add__(self, other):
        y = lift(other)
        return Jet(self.v + y.v, [a + b for a, b in zip(self.g, y.g)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, [-a for a in self.g])

    def __sub__(self, other):
        return self + (-lift(other))

    def __rsub__(self, other):
        return lift(other) + (-self)

    def __mul__(self, other):
        y = lift(other)
        return Jet(self.v * y.v,
                   [self.v * b + y.v * a for a, b in zip(self.g, y.g)])

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = lift(other)
        return self * Jet(1 / y.v, [-a / y.v**2 for a in y.g])


def lift(x):
    return x if isinstance(x, Jet) else Jet(x)


def bracket(x, y):
    return sum(x.g[j] * y.g[j + 4] - y.g[j] * x.g[j + 4] for j in range(4))


def rank(rows):
    basis = {}
    for row in rows:
        v = list(row)
        for j in range(len(v)):
            if v[j] == 0:
                continue
            if j not in basis:
                basis[j] = [a / v[j] for a in v]
                break
            v = [a - v[j] * b for a, b in zip(v, basis[j])]
    return len(basis)


def require(truth, message):
    if not truth:
        raise ArithmeticError(message)


def check_family(fs):
    require(all(bracket(x, y) == 0 for x, y in combinations(fs, 2)), "bracket")
    require(rank([f.g for f in fs]) == 4, "rank")


def angular_sum(q, n):
    # The linear factor b has coefficient c/2 = 1/8 in each variable.
    step = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    current = {(0, 0): Jet(1)}
    total = dict(current)
    for _ in range(n):
        nxt = {}
        for (i, j), coeff in current.items():
            for (di, dj), x in zip(step, q):
                k = i + di, j + dj
                nxt[k] = nxt.get(k, 0) + coeff * x / 8
        current = nxt
        for k, a in current.items():
            total[k] = total.get(k, 0) + a
    return total


def check_at(values):
    z = [Jet(v, [int(i == j) for j in range(8)]) for i, v in enumerate(values)]
    x, y, u, v, px, py, pu, pv = z
    r, s = x*y, u*v
    j1, j2 = x*px - y*py, u*pu - v*pv
    b = (x+y+u+v) / 8
    a = j1 + (1+r)*j2
    # A persistent resonance, with U/i = (xi1*eta2)^2 - (eta1*xi2)^2.
    ms = x*v*x*v + y*u*y*u
    h = j1+j2 + x*v*x*v - y*u*y*u
    check_family([r, s, ms, h])
    require(bracket(x*v + y*u + x, h) != 0, "noninvariant monomial accepted")
    for n in (3, 4, 5, 6):
        weights = angular_sum(z[:4], n)
        k = a / sum(weights.values())
        power = Jet(1)
        for _ in range(n+1):
            power = power*b
        err = k*(1-power) - (1-b)*a
        require(err.v == 0 and not any(err.g), "geometric identity")
        q = Jet(0)
        f = Jet(0)
        product = Jet(1)
        for (i, j), w in weights.items():
            div = i + j*(1+r)
            if i+j:
                q += (i+j)*w/div
            if i or j:
                f += i*w/div
                product *= div
        t = j1+j2-k*q
        cleared = product*(j1-k*f)
        check_family([r, s, t, k])
        check_family([r, s, cleared, k])
        require(bracket(t, cleared) == 0, "cross bracket")
        require(bracket(j1+j2+k*q, k) != 0, "wrong transport sign accepted")
        require(bracket(product*(j1+k*f), k) != 0, "wrong clearing sign accepted")
        require(rank([r.g, s.g, k.g, k.g]) < 4, "duplicate accepted")


def check_boundary(n):
    m = (n+1)//2
    support = [(i, j) for i in range(-n, n+1) for j in range(-n, n+1)
               if abs(i)+abs(j) <= n and i+j != 0]
    ratios = {k: F(k[1], sum(k)) for k in support}
    require(max(map(abs, ratios.values())) == m, "nearest divisor")
    require({k for k, a in ratios.items() if a == m} ==
            {(m-1, -m), (1-m, m)}, "boundary weights")
    # Gaussian integer factors after removing common nonzero scales.
    # Use exact integer pairs for (1 +/- i) raised to small powers.
    def power(sign, exponent):
        a, b = 1, 0
        for _ in range(exponent):
            a, b = a-sign*b, b+sign*a
        return a, b
    a, b = power(1, m-1)
    c, d = power(-1, m)
    require(2*(a*c-b*d)*comb(2*m-1, m) != 0, "boundary cancellation")
    require(any(abs(v) > m-1 for v in ratios.values()), "larger radius accepted")


if __name__ == "__main__":
    for point in ([1, 2, 3, 5, 7, 11, 13, 17], [2, 3, 1, 4, 5, 9, 2, 1]):
        check_at([F(x, 13) for x in point])
    print("PASS  exact rational checks at two complexified phase points")
    print("PASS  persistent resonance, commuting families and rank, N = 3,4,5,6")
    print("PASS  geometric identity through first derivatives")
    for n in range(3, 17):
        check_boundary(n)
    print("PASS  boundary weights and noncancellation, N = 3 through 16")
    print("PASS  negative controls: noninvariant term, both sign errors, rank loss, radius")
    print("Scope: finite spot checks only. The proof is analytic. No official checker.")
