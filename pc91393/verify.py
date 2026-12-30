"""Small exact checks for the identities in proof.md. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

V = range(4)
ALL = frozenset(V)
SETS = tuple(frozenset(i for i in V if n >> i & 1) for n in range(16))
EMPTY = frozenset()
P = F(1, 3)
MARKS = {
    x: (frozenset([x, (x + 1) % 4]), frozenset([(x - 1) % 4, (x + 1) % 4]))
    for x in V
}
# Absent, first mark, second mark have respective weights 4,1,1 out of 6.
ENV = tuple((tuple(EMPTY if not k else MARKS[i][k - 1]
                   for i, k in enumerate(code)),
             prod(4 if not k else 1 for k in code))
            for code in product(range(3), repeat=4))
DEN = 6 ** 4
assert sum(w for _, w in ENV) == DEN


def reach(rows, starts, forbidden=EMPTY, sink=None):
    seen = set(starts - forbidden)
    stack = list(seen)
    while stack:
        v = stack.pop()
        if v != sink:
            fresh = rows[v] - seen - forbidden
            seen.update(fresh)
            stack.extend(fresh)
    return frozenset(seen)


def paths(rows, starts):
    # All simple paths to each possible sink. No departure from the endpoint.
    out = {v: [] for v in V}
    stack = [(v,) for v in starts]
    while stack:
        path = stack.pop()
        out[path[-1]].append(frozenset(path))
        stack.extend(path + (z,) for z in rows[path[-1]] if z not in path)
    return out


def check_recursion():
    counts_u, counts_f = Counter(), Counter()
    stopped = Counter()
    witnesses = 0
    bad_sink = 0
    for rows, w in ENV:
        for x in V:
            for y in reach(rows, {x}):
                counts_u[x, y] += w
            for starts in MARKS[x]:
                full = reach(rows, starts)
                routes = paths(rows, starts)
                mandatory = {u: frozenset.intersection(*routes[u]) for u in full}
                clusters = {u: reach(rows, starts, sink=u) for u in full}
                suffix = {u: reach(rows, {u}, clusters[u] - {u}) for u in full}
                wrong = {u: reach(rows, {u}, full - {u}) for u in full}
                for mask in SETS:
                    via = full - reach(rows, starts, mask)
                    first = [u for u in via if mandatory[u] & via == {u}]
                    for u in first:
                        stopped[x, mask, u, clusters[u]] += w
                    for y in V:
                        good = sum(y in suffix[u] for u in first)
                        assert good == int(y in via)
                        witnesses += 1
                        bad_sink += sum(y in wrong[u] for u in first) != good
                        counts_f[x, mask, y] += w * int(y in via)

    def U(x, y):
        return F(counts_u[x, y], DEN)

    def T(x, mask, y):
        return F(counts_f[x, mask, y], 2 * DEN)

    checks = missing_source = missing_suffix = 0
    rhs = Counter()
    wrong_rhs = Counter()
    for (x, mask, u, cluster), w in stopped.items():
        for y in V:
            factor = F(w, 2 * DEN)
            killed = U(u, y) - P * T(u, cluster, y)
            rhs[x, mask, y] += factor * (killed + P * T(u, frozenset([u]), y))
            wrong_rhs[x, mask, y] += factor * killed
    for x, y in product(V, repeat=2):
        bare = int(x == y) + P * T(x, ALL, y)
        assert U(x, y) == bare - P * T(x, frozenset([x]), y)
        missing_source += U(x, y) != bare
        for mask in SETS:
            assert T(x, mask, y) == rhs[x, mask, y]
            missing_suffix += T(x, mask, y) != wrong_rhs[x, mask, y]
            checks += 1
    assert bad_sink > 0 and missing_source > 0 and missing_suffix > 0
    print(f"Stopped vertex: {witnesses} pointwise tests, 16 first steps, {checks} averages OK")
    print(f"Negative controls: full cluster instead of stopped {bad_sink}, "
          f"missing initial subtraction {missing_source}, "
          f"missing suffix correction {missing_suffix} mismatches")


def check_walk():
    # Four equally likely lazy updates, two of them stays.
    d = (0, 0, 1, -1)
    law, escape = Counter(), Counter()
    for n in range(5):
        for steps in product(d, repeat=n):
            x = 0
            seen = []
            for s in steps:
                x = (x + s) % 4
                seen.append(x)
            law[n, x] += F(1, 4 ** n)
            escape[n] += F(int(0 not in seen), 4 ** n)
    cases = bad = 0
    for n in range(1, 5):
        for gap in range(1, n + 1):
            visited = Counter()
            for steps in product(d, repeat=n):
                x = 0
                sites = set()
                for j, step in enumerate(steps, 1):
                    x = (x + step) % 4
                    if j >= gap:
                        sites.add(x)
                visited.update(sites)
            for y in V:
                actual = F(visited[y], 4 ** n)
                assert actual == sum(law[i, y] * escape[n - i]
                                     for i in range(gap, n + 1))
                bad += actual != sum(law[i, y] for i in range(gap, n + 1))
                cases += 1
    assert bad > 0
    print(f"Last visits: {cases} exact identities OK")
    print(f"Negative control: counting multiplicities gives {bad} mismatches")


def check_boundary():
    tests = strict = 0
    for region in SETS[1:-1]:
        for seeds in SETS[1:]:
            if not seeds <= region:
                continue
            for blocked in SETS:
                if not blocked <= region - seeds:
                    continue
                fail = Counter()
                gain = F(0)
                conditional_gain = F(0)
                for rows, w in ENV:
                    rows = tuple(EMPTY if x in blocked else rows[x] for x in V)
                    stuck = frozenset(x for x in region if reach(rows, {x}) <= region)
                    if seeds <= stuck:
                        fail[stuck] += w
                    for x in region - blocked:
                        def success(mark):
                            alt = rows[:x] + (mark,) + rows[x + 1:]
                            return int(not reach(alt, seeds) <= region)
                        change = sum(success(mark) - success(EMPTY) for mark in MARKS[x])
                        gain += F(w * change, 2 * DEN)
                        if seeds <= stuck:
                            conditional_gain += F(w * change, 2 * DEN)
                lower = F(0)
                for mask, weight in fail.items():
                    exits = {x: F(sum(not h <= mask for h in MARKS[x]), 2)
                             for x in mask - blocked}
                    for rows, w in ENV:
                        inside = tuple(rows[x] if x in exits and rows[x] <= mask
                                       else EMPTY for x in V)
                        lower += F(w * weight, DEN ** 2) * sum(
                            exits.get(x, 0) for x in reach(inside, seeds))
                assert gain >= conditional_gain >= lower
                strict += gain > lower
                tests += 1
    assert strict > 0
    print(f"Boundary derivative: {tests} inequalities OK, {strict} strict")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions remain enabled.")
    check_walk()
    check_recursion()
    check_boundary()
    print("PASS (finite checks only)")
