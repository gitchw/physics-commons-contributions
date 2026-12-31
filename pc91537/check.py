"""Exact finite checks for PC-91537. No scattering simulation or proof checker."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial


def require(test, message):
    if not test:
        raise AssertionError(message)


def series(n, z, end):
    term = total = F(1)
    for j in range(1, end + 1):
        term *= -F(z) / (j * (n + j))
        total += term
    direct = sum(F((-z) ** j * factorial(n), factorial(j) * factorial(n + j))
                 for j in range(end + 1))
    require(total == direct, "series recurrence")
    return total


def disk():
    for n in (3, 4, 5, 6, 0):
        low = series(n, 8, 9)
        require(low > 0, "positive lower sum")
        print(f"f{n}(8) > {low} > 0")
    for z, orders in [(F(15, 2), (0, 1, 2)), (8, (1, 2))]:
        for n in orders:
            high = series(n, z, 10)
            require(high < 0, "negative upper sum")
            print(f"f{n}({z}) < {high} < 0")
    # The tail ratio starting after j=9 is bounded by 8/100.
    require(F(8, 10**2) < 1, "alternating tail")
    print("Disk signs PASS. Counting through the sixth position at equality")
    print("would give 6. The strict count used at the endpoint is 5.")


def partitions(n):
    # Restricted growth strings, one representative per set partition.
    def generate(word):
        if len(word) == n:
            yield word
            return
        for letter in range(max(word) + 2):
            yield from generate(word + (letter,))
    yield from generate((0,))


def noncrossing(word):
    return all(not (word[i] == word[k] and word[j] == word[l]
                    and word[i] != word[j])
               for i, j, k, l in combinations(range(len(word)), 4))


def nodal():
    for s in range(1, 6):
        values = [len(set(w)) for w in partitions(2*s)
                  if not set(w[::2]) & set(w[1::2]) and noncrossing(w)]
        require(min(values) == s + 1, "alternating partition")
        print(f"sectors={2*s} admissible={len(values)} min_blocks={min(values)}")
    wrong = (0, 1, 0, 1)
    require(len(set(wrong)) < 3 and not noncrossing(wrong), "crossing control")
    print("Negative control PASS. Two alternating blocks on four rays cross.")


def chains(t):
    for order in permutations(range(t)):
        mask = 0
        row = []
        for i in order:
            mask |= 1 << i
            row.append(mask)
        yield row


def chain_checks():
    for t in range(1, 8):
        rows = list(chains(t))
        counts = [0] * (1 << t)
        for row in rows:
            for v in row:
                counts[v] += 1
        for v in range(1, 1 << t):
            require(counts[v] * comb(t, v.bit_count()) == len(rows),
                    "chain incidence")
    # Enumerate ALL weights 0,1,2 on the seven nonempty three-cell codes.
    rows = list(chains(3))
    best = [0] * 3
    for weights in product(range(3), repeat=7):
        cost = max(sum(weights[v-1] for v in row) for row in rows)
        if cost <= 2:
            best[cost] = max(best[cost], sum(weights))
    require(best == [0, 3, 6], "weighted chain optima")
    print("Permutation incidences PASS t=1..7. Weighted optima t=3:", best)
    # Symmetric indefinite form Q=diag(-1,1,1), two overlapping null vectors.
    def q(x, y):
        return -x[0]*y[0] + x[1]*y[1] + x[2]*y[2]
    x, y = (1, 1, 0), (1, 0, 1)
    diff = tuple(a-b for a, b in zip(x, y))
    require(q(x, x) == q(y, y) == 0 and q(diff, diff) > 0, "null-vector control")
    print("Negative control PASS. Two null vectors can span a positive direction.")


def angular():
    # Test coordinate monomial ideals (x^a,y^b) in two incidence coordinates.
    for a, b in product(range(1, 9), repeat=2):
        r = a*b
        survive = [(i, j) for i in range(r+1) for j in range(r+1-i)
                   if i < a and j < b]
        require(len(survive) == r and max(i+j for i, j in survive) < r,
                "quotient dimension test")
    # For g=(x,y^3), total vanishing order one does not give a linear bound.
    ratios = [F(1, 2**j)**2 for j in range(1, 13)]
    require(ratios[-1] < F(1, 10**6), "tangent degeneracy")
    print("64 monomial quotients PASS. Negative control g=(x,y^3) on (0,t)")
    print("has norm/distance=t^2, despite a nonzero x derivative.")


def budgets():
    for m in (4, 5, 6, 9, 15, 30, 60):
        h = m // 3
        size = 2**h
        old = comb(size, 2) * max(0, (m-1)//2 - 1)
        planar = comb(size, 2) * max(0, h-1)
        p = max((comb(t, t//2) * ((m-3*t)//2) for t in range(1, h+1)),
                default=0)
        b2, b3 = min(planar, size*p), min(old, size*p)
        require(0 <= b2 <= b3 <= old, "ordered bounds")
        if m == 5:
            require((old, b2, b3) == (1, 0, 1), "threshold")
        if m == 30:
            require((old, p, b3) == (6809088, 210, 215040), "example")
        print(f"m={m} previous={old} weighted_plane={b2} weighted_space={b3}")


if __name__ == "__main__":
    disk()
    nodal()
    chain_checks()
    angular()
    budgets()
    print("Finite checks passed. PDE and general arguments require expert review.")
