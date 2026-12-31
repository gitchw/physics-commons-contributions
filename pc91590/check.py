"""Exact finite checks for PC-91590. Run with Python 3.9+ and no packages."""
import sys
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import prod


def require(flag, message):
    if not flag:
        raise AssertionError(message)


def graph(n, edges):
    adj = [[] for _ in range(n)]
    for label, (x, y) in enumerate(edges):
        adj[x].append((y, label))
        adj[y].append((x, label))
    return tuple(tuple(row) for row in adj)


def component(g, x, excluded):
    reached = set() if x in excluded else {x}
    todo = list(reached)
    while todo:
        for v, _ in g[todo.pop()]:
            if v not in reached and v not in excluded:
                reached.add(v)
                todo.append(v)
    return frozenset(reached)


def solve(g, interior, rhs):
    """Grounded graph Laplacian on interior. The extension outside is zero."""
    vs = sorted(interior)
    cols = {v: i for i, v in enumerate(vs)}
    a = []
    for v in vs:
        row = [Q(0)] * len(vs)
        row[cols[v]] = Q(len(g[v]))
        for w, _ in g[v]:
            if w in cols:
                row[cols[w]] -= 1
        a.append(row + [Q(rhs[v])])
    for i in range(len(vs)):
        pivot = a[i][i]
        require(pivot > 0, "not a grounded connected network")
        a[i] = [x / pivot for x in a[i]]
        for j in range(len(vs)):
            if j != i:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    return tuple(a[cols[v]][-1] if v in cols else Q(0) for v in range(len(g)))


def green(g, target, z):
    return solve(g, set(range(len(g))) - target,
                 [int(v == z) for v in range(len(g))])


def independent_law(g, target, z):
    """Enumerate directed forests, then verify the walk equations directly."""
    vs = sorted(set(range(len(g))) - target)
    ends = {v: defaultdict(int) for v in vs}
    count = 0
    for outgoing in product(*(g[v] for v in vs)):
        succ = dict(zip(vs, outgoing))
        terminal = {}
        for start in vs:
            v = start
            for _ in vs:
                w, label = succ[v]
                if w in target:
                    terminal[start] = (v, w, label)
                    break
                v = w
            else:
                break  # a cycle
        if len(terminal) == len(vs):
            count += 1
            for v in vs:
                ends[v][terminal[v]] += 1
    require(count > 0, "no forests")
    result = {}
    for y in vs:
        for x, label in g[y]:
            if x not in target:
                continue
            edge = (y, x, label)
            for v in vs:
                lhs = len(g[v]) * ends[v][edge]
                rhs = (count if v == y else 0)
                rhs += sum(ends[w][edge] for w, _ in g[v] if w in ends)
                require(lhs == rhs, "first-step equation failed")
            result[edge] = Q(ends[z][edge], count)
    require(sum(result.values()) == 1, "entry law not normalized")
    return result


def separation_probability(g, boundary, focus):
    """Exact probability of intersecting all focus-to-boundary paths."""
    @lru_cache(None)
    def visit(seen, v):
        if not any(component(g, x, seen) & boundary for x in focus - seen):
            return Q(1)
        # Solve until the walk leaves the visited set. Steps onto the
        # boundary fail, all other exits strictly increase the set.
        rhs = {x: sum(visit(seen | {y}, y) for y, _ in g[x]
                      if y not in seen and y not in boundary) for x in seen}
        return solve(g, seen, rhs)[v]
    return visit(frozenset({0}), 0)


def exhaustive():
    pairs = list(combinations(range(4), 2))
    maps = entries = drops = envelopes = separators = 0
    z = 3
    for counts in product(range(3), repeat=len(pairs)):
        g = graph(4, [e for e, m in zip(pairs, counts) for _ in range(m)])
        if len(component(g, 0, set())) < 4:
            continue
        maps += 1
        h = green(g, {0}, z)
        for mask in range(4):
            subset = {v for v in (1, 2) if (1 << (v-1)) & mask}
            target = {0} | subset
            u = green(g, target, z)
            require(0 <= h[z]-u[z] <= max(h[x] for x in target), "envelope")
            envelopes += 1
            law = independent_law(g, target, z)
            for (y, x, label), p in law.items():
                require(p == u[y], "per-edge probability")
                entries += 1
                if y == z:
                    continue
                after = green(g, target | {y}, z)
                diagonal = green(g, target, y)[y]
                drop = u[z] - after[z]
                require(drop == p*p/diagonal and drop >= p*p, "Green drop")
                drops += 1
            if not subset:
                continue
            w = component(g, 0, subset)
            if z in w:
                continue
            b = separation_probability(g, subset, w)
            require(0 < b <= 1, "separation probability")
            require(b * max(h[v] for v in w) <= green(g, subset, 0)[0],
                    "separator estimate")
            separators += 1
    print(f"Connected labeled multigraphs on 4 vertices (0-2 copies): {maps}")
    print(f"Entry probabilities: {entries}, Green drops: {drops}, "
          f"envelopes: {envelopes}, separator checks: {separators}")


def adaptive():
    # Source 7 is five steps away. Four additions cannot occupy it.
    g = graph(8, [(0, 1), (0, 1), (0, 2), (1, 2), (1, 3), (1, 4),
                  (2, 3), (2, 4), (3, 4), (3, 5), (4, 5), (5, 6), (6, 7)])
    source = 7
    h = green(g, {0}, source)
    histories = [(frozenset({0}), (), (), Q(1))]
    for _ in range(4):
        new = []
        for a, edges, probs, weight in histories:
            u = green(g, a, source)
            for x in sorted(a):
                for y, label in g[x]:
                    if y not in a and u[y]:
                        new.append((a | {y}, edges + ((y, x, label),),
                                    probs + (u[y],), weight*u[y]))
        histories = new
        require(sum(t[-1] for t in histories) == 1, "history mass")
    qmax = Q(0)
    joint = defaultdict(Q)
    normalized = defaultdict(Q)
    factors = defaultdict(set)
    for a, edges, probs, weight in histories:
        cost = sum(p*p for p in probs)
        require(cost <= max(h[x] for x in a), "pathwise bound")
        qmax = max(cost, qmax)
        for k in (2, 3, 4):
            for times in combinations(range(4), k):
                path = tuple(edges[t] for t in times)
                if path[0][1] != 0 or any(e[0] != f[1] for e, f in zip(path, path[1:])):
                    continue
                key = times, path
                factor = prod(probs[t] for t in times)
                joint[key] += weight
                normalized[key] += weight / factor
                factors[key].add(factor)
    varying = sum(len(values) > 1 for values in factors.values())
    require(varying > 0, "intervening growth never varied a tested product")
    for key, mass in joint.items():
        k = len(key[0])
        require(normalized[key] <= 1, "likelihood bound")
        require(mass**2 <= (qmax/k)**k, "adaptive product bound")
    print(f"Four-step histories: {len(histories)}, positive path/time events: "
          f"{len(joint)}, varying products: {varying}, max sum of squares: {qmax}")


def negative_controls():
    # A parent can have many possible children.
    diamond = graph(4, [(0, 1), (0, 2), (1, 3), (2, 3)])
    law = independent_law(diamond, {0}, 3)
    drop = green(diamond, {0}, 3)[3] - green(diamond, {0, 1}, 3)[3]
    require(drop == Q(1, 3) < sum(law.values())**2, "parent aggregation")
    print("Rejected parent-mass square: 1 exceeds the actual drop 1/3.")

    parallel = graph(4, [(0, 1), (0, 1), (0, 2), (1, 3), (2, 3)])
    other = independent_law(parallel, {0}, 3)
    p = sum(v for e, v in other.items() if e[0] == 1)
    simple = sum(v for e, v in law.items() if e[0] == 1)
    require(p == Q(4, 7) and simple == Q(1, 2), "parallel control")
    print("Rejected merging parallel copies: child mass changes from 4/7 to 1/2.")

    fork = graph(5, [(0, 1), (1, 2), (2, 3), (0, 4)])
    s = {2, 4}
    b = separation_probability(fork, s, {0, 1})
    r = green(fork, s, 0)[0]
    h = green(fork, {0}, 3)[1]
    require((b, r, h) == (Q(1, 2), Q(2, 3), 1) and b*h <= r < h,
            "wired resistance control")
    print("Rejected dropping the separator factor: 1 > 2/3 with b = 1/2.")

    def diameter(g):
        def eccentricity(start):
            seen = {start}
            depth = 0
            while len(seen) < len(g):
                nxt = seen | {y for x in seen for y, _ in g[x]}
                require(nxt != seen, "disconnected")
                seen = nxt
                depth += 1
            return depth
        return max(eccentricity(x) for x in range(len(g)))

    tree = [(0, 1), (1, 2)]
    require(diameter(graph(3, tree)) == 2 and
            diameter(graph(3, tree + [(0, 2)])) == 1, "shortcut control")
    print("Rejected an unselected shortcut: tree diameter 2, induced diameter 1.")


if __name__ == "__main__":
    sys.stdout.reconfigure(newline="\n")
    exhaustive()
    adaptive()
    negative_controls()
    print("PASS: finite identities and controls only. No official checker.")
