"""Small exact consistency tests for PC-91400. Standard library only."""

from collections import Counter, deque
from fractions import Fraction as F
from math import lcm


def require(ok, what):
    if not ok:
        raise AssertionError(what)


def graph(n):
    """Keep one neighbor entry per edge, including edges to the sink (-1)."""
    sites = [(i, y) for i in range(2*n+1) for y in range(-n, n+1)]
    index = {v: j for j, v in enumerate(sites)}
    adj = []
    for i, y in sites:
        edges = [(i, y-1), (i, y+1)]
        if y == 0:
            edges += [(i-1, y), (i+1, y)]
        adj.append([index.get(v, -1) for v in edges])
    require(sum(row.count(-1) for row in adj) == 2*(2*n+1)+2,
            "wrong count of sink edges")
    return sites, adj


def laplacian(adj):
    return [[len(row)*int(i == j) - row.count(j) for j in range(len(adj))]
            for i, row in enumerate(adj)]


def inverse(mat):
    """Gauss-Jordan for positive definite input."""
    n = len(mat)
    a = [list(map(F, row)) + [F(i == j) for j in range(n)]
         for i, row in enumerate(mat)]
    for j in range(n):
        v = a[j][j]
        a[j] = [x / v for x in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                a[i] = [x - a[i][j] * y for x, y in zip(a[i], a[j])]
    return [row[n:] for row in a]


def backbone(m, length):
    return [[2 + F(2, length) if i == j else -int(abs(i-j) == 1)
             for j in range(m)] for i in range(m)]


def harmonic(adj, h):
    return all((len(row)*h[i] - sum(h[j] for j in row if j >= 0)) % 1 == 0
               for i, row in enumerate(adj))


def add(state, v, adj):
    a = list(state)
    a[v] += 1
    lost = 0
    stack = [v]
    while stack:
        i = stack.pop()
        if a[i] >= len(adj[i]):
            a[i] -= len(adj[i])
            for j in adj[i]:
                if j >= 0:
                    a[j] += 1
                    stack.append(j)
                else:
                    lost += 1
    require(sum(a) + lost == sum(state) + 1, "grain balance")
    require(all(0 <= x < len(row) for x, row in zip(a, adj)), "stability")
    return tuple(a)


def orbit(start, moves):
    seen = {start}
    queue = deque([start])
    while queue:
        for dest in moves(queue.popleft()):
            if dest not in seen:
                seen.add(dest)
                queue.append(dest)
    return seen


def centered(x, period):
    return (x + F(period, 2)) % period - F(period, 2)


def decode(sites, h, n):
    """Extract (2)-(3) from full graph phases, including extreme lifts."""
    m, length = 2*n+1, n+1
    val = dict(zip(sites, h))
    a = [centered(val[i, 0], 1) for i in range(m)]
    labels, corrections = [], []
    for i in range(m):
        arms = []
        for sign in [1, -1]:
            k = centered(length * val[i, sign*n] - a[i], length)
            require(k.denominator == 1, "nonintegral arm label")
            arms.append(int(k))
            for j in range(1, length):
                expect = (a[i]+k)*j/length
                require((expect-val[i, sign*(length-j)]) % 1 == 0, "arm slope")
        labels.append(tuple(arms))
        z = (2+F(2, length))*a[i] + F(sum(arms), length)
        z -= a[i-1] if i else 0
        z -= a[i+1] if i+1 < m else 0
        require(z.denominator == 1 and abs(z) <= 4, "integer correction")
        corrections.append(int(z))
    return tuple(labels), tuple(corrections)


def parallel_edge_check():
    # Degenerate box used only to check the wiring convention.
    sites, adj = graph(0)
    require(sites == [(0, 0)] and adj == [[-1]*4], "parallel sink edges")
    require(add((3,), 0, adj) == (0,), "parallel-edge toppling")
    print("n=0  wiring only: four parallel sink edges and four grains lost")


def exhaustive():
    sites, adj = graph(1)
    size = len(sites)
    # Any stable state can be filled up to saturation without topplings.
    recurrent = orbit(tuple(len(row)-1 for row in adj),
                      lambda a: (add(a, i, adj) for i in range(size)))
    for i in range(size):
        require({add(a, i, adj) for a in recurrent} == recurrent, "permutation")

    # Full reduced Laplacian, independently of elimination along arms.
    inv = inverse(laplacian(adj))
    scale = lcm(*(x.denominator for row in inv for x in row))
    steps = [tuple(int(x*scale) % scale for x in col) for col in zip(*inv)]
    phases = orbit((0,)*size,
                   lambda a: (tuple((x+y) % scale for x, y in zip(a, step))
                              for step in steps))
    codes = set()
    for p in phases:
        h = [F(x, scale) for x in p]
        require(harmonic(adj, h), "full character")
        codes.add(decode(sites, h, 1))
    require(len(recurrent) == len(phases) == len(codes) == 1344, "cardinalities")
    print("n=1  recurrent=1344  full characters=1344  distinct codes=1344")
    print("n=1  all 9 addition maps are permutations, stability and grain balance OK")


def local_checks(n):
    m, length = 2*n+1, n+1
    sites, adj = graph(n)
    inv = inverse(backbone(m, length))
    k = -1 if length == 2 else 1
    for x in range(m):
        # Proposal mode, tested by an exact histogram of roots of unity.
        h = [F(y if i == x else 0, length) for i, y in sites]
        require(harmonic(adj, h), "proposal character")
        counts = Counter(t % 1 for t in h)
        require(all(counts[F(j, length)] == 2 for j in range(1, length)),
                "proposal residues")
        require(F(counts[0]-2, m*m) == 1-F(2*length, m*m), "proposal eigenvalue")

        # Single upper arm in (3) with z=0.
        a = [-k*row[x]/length for row in inv]
        single = [(a[i]+k*int(i == x and y > 0))*(length-abs(y))/length
                  for i, y in sites]
        require(harmonic(adj, single), "one-arm character")
        labels, corrections = decode(sites, single, n)
        require(not any(corrections), "zero correction")
        require(labels == tuple((k*int(i == x), 0) for i in range(m)), "labels")
    print(f"n={n}  checked {m} columns  proposal eigenvalue={1-F(2*length,m*m)}"
          "  one-arm equations OK")


def negative_tests():
    n = 2
    sites, adj = graph(n)
    length = n+1
    inv = inverse(backbone(2*n+1, length))
    a = [-row[0]/length for row in inv]

    def trial(sign):
        return [(sign*a[i]+int(i == 0 and y > 0))*(length-abs(y))/length
                for i, y in sites]

    h = trial(1)
    require(harmonic(adj, h), "negative test baseline")
    require(not harmonic(adj, trial(-1)), "reversed compensation was accepted")
    require(not harmonic(adj, trial(0)), "missing compensation was accepted")
    broken = [row.copy() for row in adj]
    broken[sites.index((0, 0))].remove(-1)
    require(not harmonic(broken, h), "missing horizontal sink edge was accepted")
    broken = [row.copy() for row in adj]
    broken[sites.index((0, n))].remove(-1)
    require(not harmonic(broken, h), "missing vertical sink edge was accepted")
    print("negative controls rejected: reversed or absent compensation,"
          " missing horizontal or vertical sink edge")


if __name__ == "__main__":
    parallel_edge_check()
    exhaustive()
    for radius in (1, 2, 3, 5):
        local_checks(radius)
    negative_tests()
    print("PASS (finite consistency checks only)")
