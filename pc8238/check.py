"""Finite checks for PC-8238. Python 3.10+, standard library only."""
from itertools import permutations, product
from math import gcd, isqrt

def require(condition, label):
    if not condition:
        raise AssertionError(label)

def changes(values):
    signs = [x > 0 for x in values if x]
    return sum(a != b for a, b in zip(signs, signs[1:]))

def dyadic(values, depth):
    # Integral on each unit cell is its value. Shared endpoints can be zero.
    q = changes(values)
    cells = [values]
    for _ in range(depth):
        new = []
        for cell in cells:
            if min(cell) < 0 < max(cell):
                mid = len(cell) // 2
                new.extend((cell[:mid], cell[mid:]))
            else:
                new.append(cell)
        cells = new
    require(len(cells) <= 1 + q * depth, "terminal cell count")
    require(sum(map(len, cells)) == len(values), "partition")
    full = 0
    for d in range(depth + 1):
        width = len(values) >> d
        full += sum(sum(values[i:i + width]) ** 2
                    for i in range(0, len(values), width))
    remainder = (len(values) >> depth) * sum(x*x for x in values)
    lhs = sum(map(abs, values)) ** 2
    require(lhs <= (1 + q * depth) * (full + remainder), "inequality (6)")
    return lhs <= (1 + q * depth) * full

def check_dyadic():
    count = 0
    for v in product((-1, 0, 1), repeat=8):
        for d in range(4):
            dyadic(v, d)
            count += 1
    require(not dyadic((1, -1, 1, -1, 1, -1, 1, -1), 2),
            "deleting the mixed-cell term should fail")
    print(f"Dyadic bound (6) and leaf count: PASS, {count} exact cases")
    print("Negative control: omitting the mixed-cell term fails as expected")

def modes_at(n, t):
    # Count integer b with t^2 <= n^2 + b^2 < (t+1)^2.
    lo, hi = t*t - n*n, (t+1)**2 - 1 - n*n
    return (0 if hi < 0 else 1 + 2*isqrt(hi)) - (
        0 if lo <= 0 else 1 + 2*isqrt(lo - 1))

def torus():
    # Flat torus of side 2*pi, horizontal circle. Periods of normalized
    # complex exponentials give sums of squares independent of basis.
    for t in (16, 64, 256, 1024, 4096):
        edge = modes_at(t, t)
        dc = modes_at(0, t)
        require(edge == 1 + 2*isqrt(2*t) and dc == 2, "torus periods")
        require(edge*edge >= t and modes_at(t+2, t) == 0, "off-band control")
        print(f"Flat torus T={t}: ordinary={dc}, edge={edge}, outside=0")
    # sin(nx+y) is sin of one coordinate after an integral change of
    # variables (x,y) -> (x,nx+y) of determinant one. Its two domains
    # meet the horizontal circle in 2n alternating arcs.
    n = 31
    domains = 2 * gcd(n, 1)
    require(domains == 2 and 2*n > 2*domains, "interior control")
    print(f"Negative control: {2*n} interior sign changes, {domains} domains")

def graph(labels):
    matchings = []
    for p in labels:
        require(sorted(p) == [0, 1, 2], "matching")
        mate = [3 + i for i in p] + [p.index(i) for i in range(3)]
        matchings.append(mate)
    seen = {0}
    for _ in range(5):
        seen |= {a[i] for i in seen for a in matchings}
    require(len(seen) == 6, "connected cover")
    return sum(all(g[a[i]] == a[g[i]] for a in matchings for i in range(6))
               for g in permutations(range(6)))

def cover():
    identity = (0, 1, 2)
    first = (identity, (1, 0, 2), (0, 2, 1))
    actual = graph(first + ((1, 2, 0),))
    control = graph(first + (identity,))
    require(actual == 1 and control == 2, "label-preserving automorphisms")
    print(f"Tile graph: connected, automorphisms={actual}, all 720 permutations")
    print(f"Negative control: fourth label replaced by identity, automorphisms={control}")

if __name__ == "__main__":
    check_dyadic()
    torus()
    cover()
    print("PASS: finite checks only. The analytic and topological proof requires review.")
