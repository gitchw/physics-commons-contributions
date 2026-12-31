"""Finite diagnostic checks for PC-91624. Standard library only."""

from cmath import exp
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import dist, prod, sqrt

Q = 3


def require(test, message):
    if not test:
        raise AssertionError(message)


def powerset(items):
    items = tuple(items)
    for k in range(len(items) + 1):
        for subset in combinations(items, k):
            yield frozenset(subset)


def components(vertices, edges):
    # Merge components without using any deletion identities.
    blocks = {u: frozenset([u]) for u in vertices}
    for a, b in edges:
        if blocks[a] != blocks[b]:
            union = blocks[a] | blocks[b]
            for x in union:
                blocks[x] = union
    return frozenset(blocks.values())


def internal(edges, block):
    return frozenset((a, b) for a, b in edges if a in block and b in block)


def odds(u, v, z):
    r = dist(u, v)
    return exp(z * exp(-4 * r - 2 * sqrt(r))) - 1


def weights_test(z=None):
    vertices = frozenset([(0, 0), (0, 1), (1, 0), (2, 0), (2, 1)])
    root = (0, 0)
    inside = frozenset([(0, 0), (0, 1), (1, 0)])
    outside = vertices - inside
    pairs = tuple(combinations(sorted(vertices), 2))
    weights = {e: i + 2 if z is None else odds(*e, z)
               for i, e in enumerate(pairs)}

    def factor(edges):
        return prod(weights[e] for e in edges)

    def same(a, b):
        if z is None:
            return a == b
        return abs(a - b) <= 5e-12 * max(abs(a), abs(b), 1e-120)

    @lru_cache(None)
    def partition(domain):
        # Independent spin sum via the q-colour expansion.
        from itertools import product
        total = 0
        for values in product(range(Q), repeat=len(domain)):
            spins = dict(zip(sorted(domain), values))
            total += prod(1 + weights[a, b] for a, b in pairs
                          if a in spins and b in spins and spins[a] == spins[b])
        return total

    exact = defaultdict(int)
    lists = defaultdict(int)
    isolated = defaultdict(int)
    for edges in powerset(pairs):
        parts = components(vertices, edges)
        w = Q ** len(parts) * factor(edges)
        block = next(p for p in parts if root in p)
        exact[block, internal(edges, block)] += w
        label = frozenset((p, internal(edges, p)) for p in parts
                          if p & inside and p & outside)
        lists[label] += w
        if len(block) == 1:
            isolated[label] += w

    require(same(sum(exact.values()), partition(vertices)), "spin/FK sum")
    for (block, edges), value in exact.items():
        rhs = Q * factor(edges) * partition(vertices - block)
        require(same(value, rhs), "exact component weight (2)")
    for label, value in lists.items():
        deleted = frozenset().union(*(p for p, _ in label))
        prefactor = prod(Q * factor(e) for _, e in label)
        left, right = inside - deleted, outside - deleted
        rhs = prefactor * partition(left) * partition(right)
        require(same(value, rhs), "crossing list (8)")
        rhs_iso = (0 if root in deleted else
                   prefactor * Q * partition(left - {root}) * partition(right))
        require(same(isolated[label], rhs_iso), "isolation (9)")

    # Glue two prescribed two-bond graphs at their common vertex.
    a, b, c, d, e = sorted(vertices)
    first = frozenset([(a, b), (b, c)])
    second = frozenset([(c, d), (d, e)])
    wb = Q * factor(second) * partition(frozenset([a, b]))
    joined = exact[vertices, first | second]
    require(same(joined * partition(frozenset([a, b])), wb * factor(first)),
            "deletion quotient (13)")
    # A spurious q at the join or unrestricted remaining cross edges breaks it.
    require(not same(joined * partition(frozenset([a, b])),
                     Q * wb * factor(first)), "negative join control")
    require(not same(lists[frozenset()], partition(vertices)),
            "negative empty-list control")
    label = "integer odds" if z is None else "given J at beta=30+0.25i"
    print(f"PASS {label}: {2**len(pairs)} configurations, "
          f"{len(exact)} root graphs, {len(lists)} crossing lists")
    print("PASS negative controls: extra join q and ignored cross-edge closure")


def cuts(vertices, edges, n, M, allow_bypass=False):
    result = set()
    for j in range(1, n):
        line = [y for x, y in vertices if x == j]
        if len(line) != 1:
            continue
        if any(abs(y - line[0]) > M * abs(x - j) for x, y in vertices):
            continue
        if not allow_bypass and any(a[0] < j < b[0] for a, b in edges):
            continue
        result.add(j)
    return result


def change(vertices, edges, chosen):
    # Each edge, including a jump, is routed through the new hub if needed.
    new_v = {p for p in vertices if p[0] not in chosen} | {(j, 0) for j in chosen}
    new_e = set()
    for a, b in edges:
        hits = [j for j in chosen if a[0] <= j <= b[0]]
        require(len(hits) <= 1, "disjoint operation windows")
        if hits:
            j, = hits
            for p in (a, b):
                if p[0] != j:
                    new_e.add(tuple(sorted([p, (j, 0)])))
        else:
            new_e.add((a, b))
    return new_v, new_e


def geometry_test():
    # Check all rooted connected subgraphs on a six-site host.
    a, x = (0, 0), (4, 0)
    sites = [a, (1, 0), (1, 1), (2, 0), (3, 0), x]
    total = changes = bypass = 0
    for edges in powerset(combinations(sites, 2)):
        v = {a, x} | {p for edge in edges for p in edge}
        if len(components(v, edges)) != 1:
            continue
        total += 1
        actual = cuts(v, edges, 4, 100)
        loose = cuts(v, edges, 4, 100, True)
        bypass += bool(loose - actual)
        # Independent test by splitting all edges and checking connectivity.
        for j in range(1, 4):
            left = {p for p in v if p[0] <= j}
            right = {p for p in v if p[0] >= j}
            le, re = internal(edges, left), internal(edges, right)
            valid = (len(left & right) == 1 and le | re == edges
                     and len(components(left, le)) == len(components(right, re)) == 1)
            require((j in actual) == valid, "cut and connected split")
        if actual:
            continue
        # L=2. The vertical spread of this host makes (5) automatic.
        for j in range(1, 4):
            if any(p[0] <= j <= q[0] and q[0] - p[0] > 2 for p, q in edges):
                continue
            nv, ne = change(v, edges, {j})
            require(len(components(nv, ne)) == 1 and cuts(nv, ne, 4, 100) == {j},
                    "new cuts must coincide with operated columns")
            changes += 1
    require(bypass > 0 and changes > 0, "nonvacuous geometry tests")
    print(f"PASS {total} connected marked graphs, {changes} local changes")
    print(f"PASS negative control: ignoring jumps overcounts cuts in {bypass} graphs")
    # Three simultaneous operations and all nonempty subfamilies.
    v = {(j, 0) for j in range(13)}
    e = {((j, 0), (j + 1, 0)) for j in range(12)}
    e |= {((j, 0), (j + 2, 0)) for j in range(11)}
    for chosen in powerset([1, 6, 11]):
        nv, ne = change(v, e, chosen)
        require(cuts(nv, ne, 12, 100) == chosen, "simultaneous surgery")
        require(len(components(nv, ne)) == 1, "connected after surgery")
    print("PASS 8 simultaneous surgery subsets")


if __name__ == "__main__":
    weights_test()
    weights_test(30 + 0.25j)
    geometry_test()
    print("Finite diagnostics only. The infinite-volume proof is in proof.md.")
