"""Finite checks of local arguments only. Run with python -B check.py."""
from heapq import heappop, heappush
from itertools import product, combinations
from functools import lru_cache

# Each simple path has a distinct edge-set cost for given endpoints.
UNIT = 1 << 128


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def edge(u, v):
    return tuple(sorted((u, v)))


def edges(path):
    return {edge(u, v) for u, v in zip(path, path[1:])}


def metric(weights):
    adj, costs = {}, {}
    require(len(weights) < 128, "tie breaker overflow")
    for i, ((u, v), base) in enumerate(sorted(weights.items())):
        cost = base * UNIT + (1 << i)
        costs[u, v] = cost
        for a, b in [(u, v), (v, u)]:
            adj.setdefault(a, []).append((cost, b))

    @lru_cache(None)
    def routes(u):
        found = {}
        queue = [(0, (u,))]
        while queue:
            d, path = heappop(queue)
            v = path[-1]
            if v not in found:
                found[v] = (d, path)
                for w, t in adj[v]:
                    if t not in found:
                        heappush(queue, (d + w, path + (t,)))
        # Independent distance certificate. Edge inequalities give a lower
        # bound on any path cost, and the displayed paths attain it.
        require(len(found) == len(adj), "connectivity")
        for v, (dv, path) in found.items():
            require(path[0] == u and path[-1] == v and
                    sum(costs[edge(a, b)] for a, b in zip(path, path[1:])) == dv,
                    "primal path certificate")
            for weight, w in adj[v]:
                require(found[w][0] <= dv + weight, "dual inequality")
        return found

    return lambda u, v: routes(u)[v]


# Two oriented finite paths share a negative half, the root and six more
# vertices. Endpoints beyond index 10 stand in for targets farther out.
x, z = 41, 42
neg = tuple(range(0, -5, -1))
primary = tuple(range(15))
other = tuple(range(7)) + tuple(range(27, 35))
lines = (primary, other)
n, K = 5, 1


def fixture(shortcut, bridge, far, alternate):
    graph = {}
    for half in (neg,) + lines:
        for e in edges(half):
            graph[e] = 100
    graph.update({edge(x, 0): 40, edge(x, 5): 495, edge(x, 7): shortcut,
                  edge(8, 28): bridge, edge(x, 14): far,
                  edge(x, 34): alternate, edge(z, 0): 30,
                  edge(z, 8): 850})
    return graph


def valid(T, half):
    return T(neg[-1], half[-1])[1] == neg[::-1] + half[1:]


def joined(T, source, half, k):
    stem = T(source, half[k])[1]
    return all(T(source, half[j])[1] == stem + half[k+1:j+1]
               for j in range(k, len(half)))


def old_joins(T, half):
    return (T(z, 0)[1] == (z, 0) and joined(T, z, neg, 0)
            and joined(T, z, half, 0))


def eligible(T, half):
    return valid(T, half) and old_joins(T, half)


def output_distance_test(T, target, radius, limit):
    # Symmetry of the graph metric and the two common output tests.
    return T(0, x)[0] <= radius and T(0, target)[0] <= limit


def check_access(before, after, target, scale, upper):
    radius, limit = 41 * UNIT, 2 * upper * scale * UNIT
    require(after(0, x)[0] <= before(0, x)[0] <= radius, "root monotonicity")
    require(output_distance_test(after, target, radius, limit), "output tests")
    cost, path = after(x, target)
    via_root = after(x, 0)[0] + after(0, target)[0]
    require(cost <= via_root <= radius + limit, "access cost bound")
    require(len(path)-1 <= 7 * scale, "access length bound")


def check_changes():
    count = usable = off_line = 0
    R = 41 * UNIT
    for args in product((665, 670, 675), (95, 100, 105),
                        (1365, 1375, 1385), (1385, 1390, 1395)):
        graph = fixture(*args)
        before = metric(graph)
        if not all(eligible(before, path) for path in lines):
            continue
        if any(joined(before, x, path, 2*n) for path in lines):
            continue
        require(K not in before(x, n)[1], "early input join")
        require(max(before(x, j)[0] for j in [-1, 0, 1, x, z]) <
                50*n*UNIT - R, "finite early separation")
        for source in lines:
            for i in range(n, 2*n):
                W = edge(source[i], source[i+1])
                for fresh in (5, 10, 15):
                    require((graph[W]-fresh)*UNIT > 2*R, "gain")
                    updated = graph.copy()
                    updated[W] = fresh
                    after = metric(updated)
                    require(eligible(after, source), "old joins or line lost")
                    require(joined(after, x, source, 2*n), "join not forced")
                    count += 1
                    for eta in lines:
                        if not eligible(after, eta):
                            continue
                        require(not joined(after, x, eta, K), "early join")
                        if not joined(after, x, eta, 2*n):
                            continue
                        check_access(before, after, eta[2*n], n, 101)
                        usable += 1
                        trunk = edges(eta[:2*n+1])
                        access = edges(after(x, eta[2*n])[1])
                        require(W in trunk | access, "inverse coverage")
                        if W not in trunk:
                            off_line += 1
                            require(W not in edges(eta) and W in access,
                                    "off-line case")
    require(count > 0 and off_line > 0, "vacuous suite")
    print(f"PASS favorable changes {count}, output witnesses {usable}")
    print(f"PASS negative control: prefix alone misses {off_line} witnesses")


def check_spaced():
    # Split every line edge into three. Lower two nonadjacent edges,
    # retaining the intervening edge. Test the resulting integer metric anew.
    graph = fixture(670, 100, 1365, 1390)
    middle = {}
    for j, e in enumerate(sorted(edges(neg) | edges(primary) | edges(other))):
        del graph[e]
        u, v = e
        a, b = 100 + 2*j, 101 + 2*j
        graph[edge(u, a)], graph[edge(a, b)], graph[edge(b, v)] = 45, 10, 45
        middle[u, v], middle[v, u] = (a, b), (b, a)

    def expand(path):
        out = [path[0]]
        for u, v in zip(path, path[1:]):
            out.extend(middle[u, v])
            out.append(v)
        return tuple(out)

    minus, plus = expand(neg), expand(primary)
    alternatives = (plus, expand(other))

    def admissible(T, p):
        return (T(minus[-1], p[-1])[1] == minus[::-1] + p[1:]
                and T(z, 0)[1] == (z, 0) and joined(T, z, minus, 0)
                and joined(T, z, p, 0))

    before = metric(graph)
    require(all(admissible(before, p) and not joined(before, x, p, 30)
                for p in alternatives), "spaced input")
    require(plus[1] not in before(x, plus[15])[1], "early spaced input")
    total = 0
    for p in alternatives:
        for i in range(15, 30, 3):
            W = {edge(p[i], p[i+1]), edge(p[i+2], p[i+3])}
            changed = graph.copy()
            for e in W:
                changed[e] = 1
            require(sum(graph[e]-changed[e] for e in W) > 2*41, "pair gain")
            after = metric(changed)
            require(admissible(after, p) and joined(after, x, p, 30),
                    "spaced forced join")
            for eta in alternatives:
                if admissible(after, eta):
                    require(not joined(after, x, eta, 1), "spaced early join")
                    if joined(after, x, eta, 30):
                        check_access(before, after, eta[30], 15, 34)
                        require(W & (edges(eta[:31]) | edges(after(x, eta[30])[1])),
                                "spaced inverse coverage")
            total += 1
    print(f"PASS two separated decreases {total} labeled cases")


def missing_radius_control():
    # A finite tree witnessing failure of the relaxed output tests alone.
    # n=5, R=1, C=11, c=5, A=7 in units of UNIT. All edges cost at
    # least 10 units, so any path with cost <=111 has <=11 edges.
    radius, limit, cap = UNIT, 2 * 11 * n * UNIT, 7 * n
    target = primary[2*n]
    branch = (x,) + tuple(range(101, 150)) + (target,)
    graph = {e: 10 for e in edges(neg) | edges(primary) | edges(branch)}
    T = metric(graph)
    require(valid(T, primary) and joined(T, x, primary, 2*n)
            and not joined(T, x, primary, K), "finite witness window")
    require(T(0, target)[0] <= limit, "short witness from root")
    require((radius + limit) // (min(graph.values()) * UNIT) <= cap,
            "uniform short-path test")
    cost, path = T(x, target)
    require(cost > radius + limit and len(path)-1 == 50 > cap,
            "expected access path beyond both bounds")
    require(T(0, x)[0] > radius and
            not output_distance_test(T, target, radius, limit),
            "missing radius guard")
    print("PASS negative control: root-distance test excludes 50 edges vs cap 35")


def negative_controls():
    g = fixture(670, 100, 1365, 1390)
    W = edge(7, 8)
    before = metric(g)
    require(eligible(before, primary) and
            not joined(before, x, primary, 2*n), "bad setup")
    g[W] = 99
    weak = metric(g)
    require(eligible(weak, primary) and not joined(weak, x, primary, 2*n),
            "expected failure with insufficient gain")
    print("PASS negative control: a small decrease need not force a join")
    near = {edge(-1, 0): 60, edge(0, 1): 50, edge(1, z): 10,
            edge(0, z): 50}
    a = metric(near)
    near[edge(0, 1)] = 1
    b = metric(near)
    require(a(-1, 1)[1] == b(-1, 1)[1] == (-1, 0, 1), "line lost")
    require(a(z, -1)[1] == (z, 0, -1) and b(z, -1)[1] == (z, 1, 0, -1),
            "expected near-root stem failure")
    print("PASS negative control: a near-root change can break an old stem")


def matchings():
    # Independent exhaustive test of the vertex-cover step on six vertices.
    pairs = list(combinations(range(6), 2))
    masks = [(1 << i) | (1 << j) for i, j in pairs]
    checked = 0
    for code in range(1, 1 << len(pairs)):
        graph = [e for i, e in enumerate(masks) if code >> i & 1]
        reachable = {0}
        for e in graph:
            reachable |= {s | e for s in reachable if not s & e}
        cover = max(reachable, key=int.bit_count)
        require(all(e & cover for e in graph), "not a cover")
        for v in range(6):
            bit = 1 << v
            degree = sum(bool(e & bit) for e in graph)
            require(degree <= cover.bit_count() or cover & bit, "degree")
        checked += 1
    print(f"PASS finite matching and degree checks {checked} graphs")


if __name__ == "__main__":
    check_changes()
    check_spaced()
    negative_controls()
    missing_radius_control()
    matchings()
    print("PASS path costs and edge inequalities for all distance tables")
    print("Finite checks only. The infinite-volume results require proof.")
