"""Independent finite checks for PC-91562. Run with python -B check.py."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod

if not __debug__:
    raise SystemExit("Please enable assertions.")


# Exact arithmetic in Z[omega], omega^2 + omega + 1 = 0.
class E:
    def __init__(self, a, b=0):
        self.a, self.b = a, b

    def __add__(self, other):
        if isinstance(other, int):
            other = E(other)
        return E(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return E(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, int):
            other = E(other)
        u, v = self.a, self.b
        s, t = other.a, other.b
        return E(u*s - v*t, u*t + v*s - v*t)

    __rmul__ = __mul__

    def conj(self):
        return E(self.a - self.b, -self.b)

    def __eq__(self, other):
        if isinstance(other, int):
            other = E(other)
        return (self.a, self.b) == (other.a, other.b)


def det(m):
    n = len(m)
    return sum((-1)**sum(i > j for i, j in combinations(p, 2))
               * prod(m[k][p[k]] for k in range(n))
               for p in permutations(range(n)))


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def gram(rows):
    return mm(rows, [[z.conj() for z in col] for col in zip(*rows)])


def spin_flip(m):
    signs = (-1, 1, 1, -1)
    return [[signs[i]*signs[j]*m[3-i][3-j].conj() for j in range(4)]
            for i in range(4)]


def quartic(v):
    # Cayley polynomial via the discriminant of det(B0 + z B1).
    a, b, c, d, e, f, g, h = v
    mid = a*h + d*e - b*g - c*f
    return mid*mid - 4*(a*d - b*c)*(e*h - f*g)


def exact_state():
    om = E(0, 1)
    phases = (E(1), om, om*om)
    state = [E(0) for _ in range(16)]
    state[0] = E(4)
    for mask, phase in zip((4, 2, 1), phases):
        state[8 + mask] = E(1)
        state[7 - mask] = phase
    a = gram([state[:8], state[8:]])
    assert a == [[19, 0], [0, 3]]
    norm = 22
    one = Q(4*19*3, norm**2)
    for mask, phase in zip((4, 2, 1), phases):
        # Build the actual balanced flattening and the pole slices.
        indices = [i for i in range(16) if i & mask == 0]
        rows = [[state[i + s] for i in indices[4*j:4*j+4]]
                for j in range(2) for s in (0, mask)]
        d = det(rows)
        assert d*d.conj() == 3
        rho = gram(rows)
        rr = mm(rho, spin_flip(rho))
        # Monic characteristic polynomial evaluated at five points.
        # (sqrt(17) +/- 4)^2 have sum 66 and product 1.
        for x in range(5):
            char = det([[E(x*(i == j)) - rr[i][j] for j in range(4)]
                        for i in range(4)])
            assert char == (x*x-66*x+1)*(x-9)*(x-1)
        for t in range(5):
            v = [state[i] + t*state[i + mask] for i in indices]
            assert quartic(v) == 16*phase
        assert quartic([state[i + mask] for i in indices]) == 0
    # The largest root is sqrt(17)+4, and the other three sum to sqrt(17).
    pair, roof = Q(4, norm), Q(8, norm)
    s2 = one - 3*pair**2 - 3*roof**2
    s3 = one - 3*pair**2 - 3*roof**3
    assert (s2, s3) == (Q(-3, 121), Q(303, 1331))
    assert 3*roof**3 > roof**2
    print("All cuts: |det|^2 = 3 before normalization, rank 4")
    print("All spin-flip characteristic polynomials and conditional quartics verified")
    print("T =", one, "each C =", pair, "each R =", roof)
    print("Negative control: S_2 =", s2, "while S_3 =", s3)
    eps, dr = Q(1, 10**6), Q(3, 1000)
    assert dr**2 > 8*eps and (4*eps*norm**2)**2 < 3
    assert pair > 2*eps and roof > dr
    lower = one - 4*eps - 3*(pair+2*eps)**2 - 3*(roof+dr)**3
    upper = one + 4*eps - 3*(pair-2*eps)**2 - 3*(roof-dr)**2
    assert lower > Q(224, 1000) and upper < Q(-18, 1000)
    print("Ball of radius", eps, "S_3 >=", lower, "S_2 <=", upper)


def partitions():
    for b in (1, 2, 3):
        c, d = sorted({1, 2, 3} - {b})
        yield (0, b), (c, d)


def accounting():
    # A variable x_i has label i and y_i has label i+4.
    lhs, rhs = Counter(), Counter()
    for a, b in combinations(range(4), 2):
        c, d = sorted(set(range(4)) - {a, b})
        for i in (a, b):
            for j in (c, d):
                lhs[tuple(sorted((a, b, c+4, d+4, i, j+4)))] += 2
    for edge, opposite in partitions():
        for s, t in ((edge, opposite), (opposite, edge)):
            for a, b in permutations(s):
                for c, d in permutations(t):
                    rhs[tuple(sorted((a, a, b+4, b+4, c, d+4)))] += 2
    assert lhs == rhs
    print("Regrouping (6):", len(lhs), "distinct degree-six monomials")

    # The two sides have degree at most 3 in each independent input.
    # Interpolation on a Cartesian grid therefore proves this identity.
    for f, g, h, p, y in product(range(4), repeat=5):
        x = f*f - 2*p
        left = (f-h)**2 + (2*g-1)*x + (2*f-1)*y
        right = ((1-2*g)*(2*p-h*h+y) - 2*(f-h)*(h-g*(f+h))
                 - 2*(1-f-g)*y)
        assert left == right
    print("Scalar identity (8): 4^5 interpolation grid")

    # Quadratic identities determined by evaluation on unit vectors and sums.
    for choices in product((0, 1, 2), repeat=3):
        edges = [ab[k-1] for k, ab in zip(choices, partitions()) if k]
        m = len(edges)

        center = set.intersection(*(set(e) for e in edges)) if edges else set()
        for bits in product((0, 1), repeat=4):
            t = bits
            gap = sum(u*u for u in t)
            for i, j in edges:
                gap -= 2*t[i]*t[j] - sum(t[k]**2 for k in set(range(4))-{i, j})
            if not m:
                sos = sum(u*u for u in t)
            elif center:
                i = min(center)
                leaves = set().union(*edges) - {i}
                unused = set(range(4)) - {i} - leaves
                sos = (sum(Q((t[i]-m*t[k])**2, m) for k in leaves)
                       + (m+1)*sum(t[k]**2 for k in unused))
            else:
                assert m == 3
                k, = set(range(4)) - set().union(*edges)
                sos = sum((t[i]-t[j])**2 for i, j in edges) + 4*t[k]**2
            assert gap == sos
    print("Diagonal accounting (9): all 27 edge choices including the empty choice")


def controls():
    # Equal rows (1,1,1,0)/sqrt(3). All H,J values are rational here.
    row = [1, 1, 1, 0]
    loose = correct = Q(0)
    for (i, j), (k, l) in partitions():
        f = Q(2*row[i]*row[j], 3)
        g = Q(2*row[k]*row[l], 3)
        h = Q(row[k]**2 + row[l]**2, 3)
        jnorm = 1-h
        loose += (f-g)**2
        correct += max(0, f-h, g-jnorm)**2
    assert loose == Q(4, 3) > 1 >= correct == Q(1, 3)
    print("Negative control: weaker subtraction gives", loose, "instead of", correct)

    # Two physical parity slices. The five values verify the whole quartic.
    even = (1, 0, 0, 1, 0, 1, 1, 0)
    odd = (0, 1, 1, 0, -1, 0, 0, 3)
    h, k = Q(3, 4), Q(1, 4)
    for s in range(5):
        v = [2*s*i+j for i, j in zip(even, odd)]
        assert quartic(v) == 64*(s*s+h)*(s*s-k)
    n = sum(4*i*i+j*j for i, j in zip(even, odd))
    # Paired zero at s^2/t^2 = -3/4. The extra pole has squared length 1/4.
    assert n == 28 and 16*(1-h)/n == Q(1, 7)
    assert (8*h)**2 > 12  # h > sqrt(|D_0/A_0|)
    print("Four distinct roots: exact R = 1/7, strict pole-difference bound")
    # The same unscaled poles with the last coefficient reduced give h >= 1.
    odd = odd[:-1] + (1,)
    for s in range(5):
        v = [s*i+j for i, j in zip(even, odd)]
        assert quartic(v) == 4*(s**4+s*s-1)
    print("Equal positive pole costs, zero roof by (4)")

    # A failed generalization to arbitrary inputs. AB rows, CD columns.
    # Only the CD columns 00 and 11 are occupied.
    m = [[E(i) for i in row] for row in
         [[1, 0, 0, 2], [0, 0, 0, 1], [0, 0, 0, -1], [1, 0, 0, 0]]]
    yy = [[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]]
    pre = mm(list(zip(*m)), mm(yy, m))
    assert pre == [[-2, 0, 0, -2], [0]*4, [0]*4, [-2, 0, 0, -2]]
    assert sum(m[i][j]*m[i][j] for i, j in product(range(4), repeat=2)) == 8
    # Rank-one preconcurrence, singular value 4. Its diagonal gives only 8.
    assert Q(4, 8)**2 > Q(8, 8**2)
    print("Negative control: diagonal budget alone fails off parity")


if __name__ == "__main__":
    exact_state()
    accounting()
    controls()
    print("PASS (local exact checks only)")
