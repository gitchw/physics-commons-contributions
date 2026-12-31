"""Finite sanity checks accompanying the paper. Python 3.10+, no imports outside stdlib."""
from collections import deque
from itertools import product


def require(value, name):
    if not value:
        raise AssertionError(name)


def edge(a, b):
    return tuple(sorted((a, b)))


def distance(a, b):
    return max(abs(x - y) for x, y in zip(a, b))


def span(path):
    return max(max(coords) - min(coords) for coords in zip(*path))


def neighbours(a):
    x, y = a
    return ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1))


def path_edges(path):
    return {edge(a, b) for a, b in zip(path, path[1:])}


def shortest(edges, start, end):
    queue, seen = deque([(start, 0)]), {start}
    while queue:
        a, cost = queue.popleft()
        if a == end:
            return cost
        for b in neighbours(a):
            if b not in seen and edge(a, b) in edges:
                seen.add(b)
                queue.append((b, cost + 1))
    return float("inf")


def reduced_paths(w, h):
    def extend(path):
        if path[-1][1] == h:
            yield path
            return
        for z in neighbours(path[-1]):
            if 0 <= z[0] <= w and 0 < z[1] <= h and z not in path:
                yield from extend(path + (z,))
    for x in range(w + 1):
        yield from extend(((x, 0),))


def left_cells(path, w, h):
    # Ray parity from the right, tested at each unit face centre.
    vertical = [(a[0], min(a[1], b[1])) for a, b in zip(path, path[1:])
                if a[0] == b[0]]
    return {(x, y) for x in range(-1, w) for y in range(h)
            if sum(u > x and v == y for u, v in vertical) % 2}


def explore():
    w, h = 2, 3
    paths = list(reduced_paths(w, h))
    sides = [left_cells(p, w, h) for p in paths]
    edges = [path_edges(p) for p in paths]
    labels = sorted(set.union(*edges))
    require(len(labels) == 13, "relevant edge count")
    mask = lambda e: sum(1 << i for i, a in enumerate(labels) if a in e)
    need = [mask(e) for e in edges]
    read = []
    for cells in sides:
        boundary = set()
        for x, y in cells:
            boundary |= path_edges([(x, y), (x+1, y), (x+1, y+1),
                                    (x, y+1), (x, y)])
        read.append(mask(boundary))
    for i, j in product(range(len(paths)), repeat=2):
        require(any(sides[k] <= sides[i] & sides[j] and
                    e <= edges[i] | edges[j] for k, e in enumerate(edges)),
                "pair envelope")
    greedy, partial = [], set()
    for state in range(1 << len(labels)):
        allowed = {i for i, bits in enumerate(need) if state & bits == bits}
        prefix = ()
        while allowed:
            minima = [i for i in allowed if all(sides[i] <= sides[j] for j in allowed)]
            require(len(minima) == 1, "leftmost")
            i = minima[0]
            prefix += (i,)
            partial.add((prefix, state & read[i]))
            hit = {j for j in allowed if set(paths[i]) & set(paths[j])}
            require(all(max(x for x, _ in paths[i]) <= max(x for x, _ in paths[j])
                        for j in hit), "preserved margin")
            allowed -= hit
        greedy.append(prefix)
    # Enumerate every completion of every observed left prefix.
    completions = 0
    for prefix, fixed in sorted(partial):
        free = ((1 << len(labels)) - 1) ^ read[prefix[-1]]
        rest = free
        while True:
            require(greedy[fixed | rest][:len(prefix)] == prefix, "right resampling")
            completions += 1
            if rest == 0:
                break
            rest = (rest - 1) & free
    require(max(map(len, greedy)) == 3, "multiple crossings")
    print("PASS crossing envelopes, margins and prefix resampling",
          len(paths), "paths,", len(greedy), "states,", completions, "completions")


def boxes_and_clocks():
    # Test the counting step by independent breadth-first distances on a 3x3 vertex box.
    verts = list(product(range(3), repeat=2))
    edges = sorted({edge(a, b) for a in verts for b in neighbours(a) if b in verts})
    paths = list(reduced_paths(2, 2))
    tests = 0
    for bits in range(1 << len(edges)):
        opened = {e for i, e in enumerate(edges) if bits & (1 << i)}
        for path in paths:
            if not path_edges(path) <= opened:
                continue
            start, end = path[0], path[-1]
            d = shortest(opened, start, end)
            if d != len(path) - 1:
                continue
            for i, a in enumerate(path):
                for j in range(i + 1, len(path)):
                    require(shortest(opened, a, path[j]) == j-i, "subpath clock")
                    require(span(path[i:j+1]) <= j-i, "diameter versus steps")
            tests += 1
    require(tests > 0, "clock tests are nonempty")
    print("PASS shortest-path clocks", tests, "witnesses in", 1 << len(edges), "states")


def records():
    checked = 0
    for inc in product(range(4), repeat=6):
        v = [0]
        for x in inc:
            v.append(v[-1] + x)
        # Unit slope. Test all prefixes against the telescoping budget.
        bad = 0
        for k in range(1, len(v)):
            bad += any(v[k] - v[j] > k-j for j in range(k))
            require(bad <= v[k] - v[0], "density budget")
        checked += 1
    print("PASS record budget", checked, "finite increment sequences")


def negative_controls():
    # A folded path has nearby ends but no local shortcut.
    p = [(0, 0), (0, 1), (0, 2), (1, 2), (1, 1), (1, 0)]
    e = path_edges(p)
    require(distance(p[0], p[-1]) == 1 and span(p) == 2
            and shortest(e, p[0], p[-1]) == 5, "three distinct distances")
    # A shortcut below the patch can change the clock without changing its open edges.
    shortcut = path_edges([(0, 0), (0, -1), (1, -1), (1, 0)])
    require(shortest(e | shortcut, p[0], p[-1]) == 3, "external shortcut")
    # A qualifying path lying in a cluster need not start close in chemical time.
    tail = [(x, 0) for x in range(-12, 1)]
    require(shortest(e | path_edges(tail), tail[0], p[0]) == 12 > len(e),
            "unpriced attachment")
    # Admitting a cell at the quantile breaks strict rarity for a distribution with an atom.
    sample = [3, 3, 3, 4]
    require(sum(x < 3 for x in sample) < 1 < sum(x <= 3 for x in sample), "atom")
    # Comparing only with the previous index misses a record violation.
    v = [0, 4, 4]
    require(v[2]-v[1] <= 1 and v[2]-v[0] > 2, "record jump")
    print("PASS five negative controls: folded path, external shortcut, costly attachment, atom, record jump")


if __name__ == "__main__":
    explore()
    boxes_and_clocks()
    records()
    negative_controls()
    print("Finite checks only. No sampling, exponent fitting or verification of scaling limits.")
