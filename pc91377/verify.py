"""Small exact tests of the encodings in proof.md. Python 3.9+, standard library."""

from collections import Counter, deque
from itertools import product


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def neighbors(v):
    x, y = v
    return ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1))


def shift(A, dx, dy):
    return frozenset((x + dx, y + dy) for x, y in A)


def corner(A):
    return min(x for x, y in A), min(y for x, y in A)


def norm(A):
    x, y = corner(A)
    return shift(A, -x, -y)


def span(A, axis):
    return max(v[axis] for v in A) - min(v[axis] for v in A) + 1


def d(A):
    return max(span(A, 0), span(A, 1))


def tree(A):
    root = min(A)
    parent = {root: None}
    queue = deque([root])
    while queue:
        v = queue.popleft()
        for u in neighbors(v):
            if u in A and u not in parent:
                parent[u] = v
                queue.append(u)
    require(len(parent) == len(A), "disconnected")
    return parent


def generate():
    levels = {1: {frozenset({(0, 0)})}}
    for n in range(1, 8):
        levels[n + 1] = {norm(A | {u}) for A in levels[n]
                         for v in A for u in neighbors(v) if u not in A}
    counts = [len(levels[n]) for n in levels]
    require(counts[:6] == [1, 2, 6, 19, 63, 216], "normalization")
    ring = frozenset(product(range(3), repeat=2)) - {(1, 1)}
    require(ring in levels[8], "hole")
    for level in levels.values():
        for A in level:
            require(len({shift(A, -x, -y) for x, y in A}) == len(A), "rooting")
    print("Fixed counts, n=1..8", *counts)
    return levels


def check_cuts(A, parent, seen):
    size = d(A)
    if size < 2:
        return 0
    axis = int(span(A, 1) > span(A, 0))
    start = min(v for v in A if v[axis] == 0)
    end = min(v for v in A if v[axis] == size - 1)
    links = {v: set() for v in A}
    for v, u in parent.items():
        if u is not None:
            links[v].add(u)
            links[u].add(v)
    order = [start]
    pred = {start: None}
    for v in order:
        for u in sorted(links[v]):
            if u not in pred:
                pred[u] = v
                order.append(u)
    path = [end]
    while path[-1] != start:
        path.append(pred[path[-1]])
    path.reverse()
    total = 0
    for s in range((size + 3) // 4, 3 * size // 4 + 1):
        first = next(v for v in path if v[axis] == s)
        C = {first}
        for v in order:
            if pred[v] in C:
                C.add(v)
        B = A - C
        require(4 * min(d(B), d(C)) >= size, "lost span")
        bx, by = corner(B)
        cx, cy = corner(C)
        key = norm(B), norm(C), cx - bx, cy - by
        require(key not in seen, "nonunique cut")
        seen.add(key)
        require(norm(key[0] | shift(key[1], *key[2:])) == A, "cut reconstruction")
        total += 1
    require(total * 4 >= size, "few cuts")
    return total


def check_partition(A, parent, K):
    incoming = {v: [] for v in A}
    pieces = []
    root = min(A)
    for v in reversed(list(parent)):
        nodes = {v}
        for branch in incoming[v]:
            nodes.update(branch)
            if len(nodes) > K:
                require(len(nodes) <= 2 * K, "oversized block")
                pieces.append((v, nodes))
                nodes = {v}
        if v != root:
            incoming[parent[v]].append(nodes)
        else:
            require(len(nodes) <= K, "remainder")
            pieces.append((v, nodes))
    covered = set(pieces[-1][1])
    for v, nodes in reversed(pieces[:-1]):
        require(covered & nodes == {v}, "misaligned pieces")
        tree(nodes)
        covered.update(nodes)
    require(covered == A, "union")
    require(sum(len(nodes) - 1 for v, nodes in pieces) == len(A) - 1, "edge mass")


def distance(x, y):
    return abs(x[0] - y[0]) + abs(x[1] - y[1])


def join(B, C, level):
    tx = max(x - u + 3 - abs(y - v - level)
             for x, y in B for u, v in C if abs(y - v - level) <= 3)
    D = shift(C, tx, level)
    h, start, target = min((distance(x, y), x, y) for x in B for y in D)
    require(h == 3, "initial clearance")
    x = min(v for v in neighbors(start) if distance(v, target) == 2)
    y = min(v for v in neighbors(x) if distance(v, target) == 1)
    left, right = B | {x}, D | {y}
    cross = [(v, u) for v in left for u in neighbors(v) if u in right]
    require(cross == [(x, y)] and left.isdisjoint(right), "bridge")
    require(norm(left - {x}) == B and norm(right - {y}) == C, "inverse")
    require(corner(right - {y})[1] - corner(left - {x})[1] == level, "offset")
    return norm(left | right)


def check_joins(levels):
    trials = 0
    for i, j in product(range(1, 5), repeat=2):
        images = Counter()
        for B in levels[i]:
            if span(B, 1) < span(B, 0):
                continue
            for C in levels[j]:
                for level in range(span(B, 1)):
                    images[join(B, C, level)] += 1
                    trials += 1
        require(max(images.values()) * min(i + 1, j + 1) <= i + j + 2, "multiplicity")
    print("Checked oriented joins", trials)


def sub(u, v):
    return u[0] - v[0], u[1] - v[1]


def cross(u, v):
    return u[0] * v[1] - u[1] * v[0]


def interior(t, p, u, v, error_numer, length):
    """Strictly interior at distance > error_numer / length from every side."""
    det = cross(u, v)
    if not det:
        return False
    w = sub(t, p)
    sign = 1 if det > 0 else -1
    for coordinate, side in ((cross(w, v), v), (cross(u, w), u)):
        x = coordinate * sign
        gap = min(x, abs(det) - x)
        if gap <= 0 or (gap * length) ** 2 <= error_numer**2 * sum(a*a for a in side):
            return False
    return True


def chords(A):
    parent = tree(A)
    f = []

    def visit(v):
        f.append(v)
        for u in neighbors(v):
            if parent.get(u) == v:
                visit(u)
                f.append(v)

    visit(min(A))
    duration = 1 << (2 * len(A) - 1).bit_length()
    f.extend([f[-1]] * (duration + 1 - len(f)))
    result = {}
    length = 1
    while length <= duration:
        items = []
        for k in range(0, duration, length):
            p = f[k]
            u = sub(f[k + length], p)
            # Piecewise linearity makes it enough to test integer times.
            # L1 bounds the Euclidean error. Keep the numerator integral.
            error = max(sum(abs((f[k+t][a] - p[a])*length - t*u[a])
                            for a in (0, 1)) for t in range(length + 1))
            items.append((p, u, error))
        result[length] = items
        length *= 2
    return result


def check_geometry(extras):
    # Disjoint integer translates must avoid the deep interior at every scale.
    horizontal = frozenset((x, 0) for x in range(9))
    vertical = frozenset((0, x) for x in range(9))
    require(interior((4, -4), (0, 0), (8, 0), (0, -8), 0, 8), "crossing control")
    require(horizontal & shift(vertical, 4, -4), "crossing overlap")
    require(not interior((1, 0), (0, 0), (8, 0), (0, 0), 0, 8), "degenerate")
    tests = 0
    for A, B in ((horizontal, vertical), (extras[1], vertical), (extras[2], horizontal)):
        forbidden = {sub(x, y) for x in A for y in B}
        allowed = {z for t in forbidden for z in neighbors(t)} - forbidden
        left, right = chords(A), chords(B)
        for length in left.keys() & right.keys():
            for (p, u, a), (q, v, b) in product(left[length], right[length]):
                neg = (-v[0], -v[1])
                if cross(u, neg) == 0:
                    continue
                for t in allowed:
                    require(not interior(t, sub(p, q), u, neg, a+b, length), "deep contact")
                    tests += 1
    require(tests > 0, "empty geometry check")
    print("Checked chord and translation combinations", tests)


def negative_tests(levels):
    try:
        tree({(0, 0), (1, 1)})
    except AssertionError as exc:
        require(str(exc) == "disconnected", "unexpected negative test")
    else:
        raise AssertionError("diagonal accepted")
    require(len({norm(A | {(0, 0)}) for A in levels[2]}) == 2, "rotation quotient")
    L = frozenset({(0, 0), (1, 0), (2, 0), (0, 1)})
    reflected = norm({(-x, y) for x, y in L})
    require({L, reflected} <= levels[4] and reflected != L, "reflection")
    # Two adjacent columns have two cross-edges. A contact need not be a bridge.
    col = {(0, 0), (0, 1)}
    require(sum(u in shift(col, 1, 0) for v in col for u in neighbors(v)) == 2,
            "bare contact assumed unique")
    # In a three-leaf star the smaller side size alone does not identify the cut.
    star = {(0, 0), (-1, 0), (1, 0), (0, 1)}
    require(sum(sum(w in star for w in neighbors(v)) == 1 for v in star) == 3,
            "unequal split assumed unique")
    print("Negative controls passed for diagonals, symmetry, contacts and unequal cuts")


def main():
    levels = generate()
    seen = set()
    cuts = blocks = 0
    extras = [frozenset((x, 0) for x in range(32)),
              frozenset(product(range(9), range(4))),
              frozenset((x, y) for x in range(12) for y in range(9)
                        if x in (0, 11) or y in (0, 8))]
    for level in [*levels.values(), extras]:
        for A in level:
            parent = tree(A)
            cuts += check_cuts(A, parent, seen)
            for K in (1, 2, 3, 4, 8):
                check_partition(A, parent, K)
                blocks += 1
    print("Checked distinct marked cuts", cuts)
    print("Checked tree partitions", blocks)
    check_joins(levels)
    check_geometry(extras)
    negative_tests(levels)
    print("PASS: finite encoding checks only")


if __name__ == "__main__":
    main()
