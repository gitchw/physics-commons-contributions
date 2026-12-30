"""Exact checks for the five-dimensional KS lower bound. Python 3.10+."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def require(ok, message):
    if not ok:
        raise ValueError(message)


def pairs(items):
    return combinations(items, 2)


# Each block records available incidences in its bases, in order.
SINGLE, PAIR, TRIAD, PATH = (5,), (2, 2), (2, 2, 2), (2, 1, 2)


def shapes(m, n):
    for c in range(m // 3 + 1):
        for d in range(m // 3 - c + 1):
            if (c + d and m < 7) or 5*m > 2*n + 3*c + 2*d:
                continue
            for b in range((m - 3*c - 3*d) // 2 + 1):
                a = m - 3*c - 3*d - 2*b
                yield [TRIAD]*c + [PATH]*d + [PAIR]*b + [SINGLE]*a


def profiles(blocks, total):
    """External row sums, sorted under block and within-block permutations."""
    choices = {}
    for p in blocks:
        if p in choices:
            continue
        rows = product(*(range(k + 1) for k in p))
        if p == PATH:
            choices[p] = [r for r in rows if r[0] <= r[2]]
        else:
            choices[p] = [r for r in rows if tuple(sorted(r)) == r]

    def extend(j, prefix, remaining):
        if remaining < 0 or remaining > sum(map(sum, blocks[j:])):
            return
        if j == len(blocks):
            yield prefix
            return
        p = blocks[j]
        for row in choices[p]:
            if j and blocks[j-1] == p and prefix[-len(p):] > row:
                continue
            yield from extend(j+1, prefix+row, remaining-sum(row))

    yield from extend(0, (), total)


def patterns(m, n):
    """Yield incidence multisets. Some isomorphic multisets can occur."""
    for blocks in shapes(m, n):
        capacity = sum(blocks, ())
        group = tuple(j for j, p in enumerate(blocks) for _ in p)
        # Each key is the exact list of selected bases containing one ray.
        internal = {}
        for j, p in enumerate(blocks):
            i = group.index(j)
            if p == PAIR:
                internal[i, i+1] = 3
            elif p == TRIAD:
                internal[i, i+1, i+2] = 3
            elif p == PATH:
                internal[i, i+1, i+2] = 2
                internal[i, i+1] = internal[i+1, i+2] = 1

        required = sum(capacity) + sum(internal.values()) - n
        # The external matrix has zero diagonal blocks. Only two SINGLE
        # blocks can have an entry of two.
        bound = [[0 if group[i] == group[j] else
                  2 if capacity[i] == capacity[j] == 5 else 1
                  for j in range(m)] for i in range(m)]
        for degrees in profiles(blocks, 2*required):
            if max(degrees) > required:
                continue
            same = [[h for h in range(i) if degrees[h] == degrees[i]
                     and capacity[h] == capacity[i]
                     and (group[h] == group[i] or capacity[i] == 5)]
                    for i in range(m)]
            private = {(i,): k-v for i, (k, v) in enumerate(zip(capacity, degrees))
                       if k > v}
            for outside in matrices(degrees, bound, same, internal):
                yield {**internal, **private, **outside}


def matrices(degrees, bound, same, internal):
    """Fill one symmetric matrix from its upper triangle, row by row."""
    m = len(degrees)
    w = [[0]*m for _ in range(m)]
    three = [[i != j and sum(v for t, v in internal.items() if i in t and j in t) == 3
              for j in range(m)] for i in range(m)]

    def allowed(i, j, z):
        # Only called for a new nonzero external entry.
        for h in range(m):
            if (three[h][i] and w[h][j]) or (three[h][j] and w[h][i]):
                return False
        common = [h for h in range(i) if w[h][i] and w[h][j]]
        if any(w[h][i]+w[h][j]+z >= 5 for h in common):
            return False
        return not any(w[h][k] for h, k in pairs(common))

    def start(i, left):
        if i == m:
            require(not any(left), "incomplete matrix")
            yield {(h, j): w[h][j] for h, j in pairs(range(m)) if w[h][j]}
            return
        # After this row, the remaining edges are internal to later rows.
        rest = sum(left[i+1:]) - left[i]
        if rest < 0:
            return

        def fill(j, k):
            if j == m:
                if k:
                    return
                # Keep a lexicographic maximum among equivalent positions.
                for h in same[i]:
                    if w[h][:h] == w[i][:h]:
                        first = w[h][h+1:i] + w[h][i+1:]
                        second = w[i][h+1:i] + w[i][i+1:]
                        if first < second:
                            return
                new = (0,)*(i+1) + tuple(left[t]-w[i][t] for t in range(i+1, m))
                yield from start(i+1, new)
                return
            high = min(k, left[j], bound[i][j])
            for h in same[j]:
                if h > i and w[h][:i] == w[j][:i]:
                    high = min(high, w[i][h])
            low = max(0, k-sum(left[j+1:]), left[j]-rest//2)
            for z in range(low, high+1):
                if z and not allowed(i, j, z):
                    continue
                w[i][j] = w[j][i] = z
                yield from fill(j+1, k-z)
                w[i][j] = w[j][i] = 0

        yield from fill(i+1, left[i])

    yield from start(0, degrees)


def easy_cover(ed, m):
    """One exact cover with at most one flexible class, or two too
    large for a complete set of cross conflicts, suffices."""
    masks = {t: sum(1 << i for i in t) for t in ed}
    by_base = [[] for _ in range(m)]
    for t, mask in masks.items():
        slack = 9 - sum(ed[u] for u in ed if masks[u] & mask)
        require(slack >= 0, "bad degree")
        for i in t:
            by_base[i].append((mask, ed[t], slack))

    def extend(left, first=None, second=False):
        if not left:
            return True
        row = (left & -left).bit_length() - 1
        for mask, k, r in by_base[row]:
            if left & mask != mask:
                continue
            if not r:
                if extend(left ^ mask, first, second):
                    return True
            elif first is None:
                if extend(left ^ mask, (k, r)):
                    return True
            elif not second and (k > first[1] or first[0] > r):
                if extend(left ^ mask, first, True):
                    return True
        return False

    return extend((1 << m) - 1)


def close(adj, bases, cap):
    """Apply disjoint support in a full basis. Mutates the adjacency list."""
    while True:
        if any(x.bit_count() > cap for x in adj):
            return False
        changed = False
        for b in bases:
            outside = [i for i in range(len(adj)) if not (b >> i & 1)]
            if any((b & ~adj[i]).bit_count() < 2 for i in outside):
                return False
            for i, j in pairs(outside):
                if not (adj[i] >> j & 1) and not (b & ~(adj[i] | adj[j])):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
                    changed = True
        if not changed:
            return True


def exclude(ed, m, stats, cap=8):
    """Every actual extension has a transversal, or geometry fails."""
    rays = [t for t, count in ed.items() for _ in range(count)]
    masks = [sum(1 << h for h in t) for t in rays]
    bases = [sum(1 << i for i, t in enumerate(rays) if h in t) for h in range(m)]
    require(all(b.bit_count() == 5 for b in bases), "basis size")
    initial = [sum(1 << j for j, u in enumerate(masks) if i != j and t & u)
               for i, t in enumerate(masks)]

    def covers(left):
        if not left:
            yield ()
            return
        pivot = left & -left
        for i, mask in enumerate(masks):
            if mask & pivot and mask & left == mask:
                for tail in covers(left ^ mask):
                    yield (i,) + tail

    plans = sorted((tuple(pairs(t)) for t in covers((1 << m)-1)), key=len)

    def visit(adj):
        stats["nodes"] += 1
        if not close(adj, bases, cap):
            stats["impossible"] += 1
            return True
        free = [x.bit_count() < cap for x in adj]
        best = None
        for q in plans:
            if any(adj[i] >> j & 1 for i, j in q):
                continue
            choices = [(i, j) for i, j in q if free[i] and free[j]]
            if not choices:
                stats["protected"] += 1
                return True
            if best is None or len(choices) < len(best):
                best = choices
                if len(best) == 1:
                    break
        if best is None:
            return False
        for i, j in best:
            child = adj.copy()
            child[i] |= 1 << j
            child[j] |= 1 << i
            if not visit(child):
                return False
        return True

    return visit(initial)


def audit(n, m):
    stats = Counter()
    for ed in patterns(m, n):
        stats["patterns"] += 1
        require(sum(ed.values()) == n, "ray count")
        require(all(sum(k for t, k in ed.items() if i in t) == 5
                    for i in range(m)), "incidences")
        if easy_cover(ed, m):
            stats["direct"] += 1
        else:
            require(exclude(ed, m, stats), f"unresolved pattern {ed}")
    print(n, m, *(stats[k] for k in
                 ("patterns", "direct", "nodes", "impossible", "protected")))


def rank(vectors):
    """Exact row reduction on small integer or rational inputs."""
    rows = list(vectors)
    if not rows:
        return 0
    x = rows.pop()
    if not any(x):
        return rank(rows)
    k = next(i for i, v in enumerate(x) if v)
    return 1 + rank([[a*x[k] - b*y[k] for a, b in zip(y, x)] for y in rows])


def event_gram(graph6, contexts):
    """Solve simultaneously for all 121 ordered entries, without imposing reality."""
    bits = "".join(f"{ord(ch)-63:06b}" for ch in graph6[1:])
    require(graph6[0] == "I" and len(bits) == 48, "graph6 header")
    order = [(i, j) for j in range(10) for i in range(j)]
    edges = {(i, j) for (i, j), bit in zip(order, bits) if bit == "1"}
    pivots = {}

    def put(terms, rhs=0):
        row = {11*i+j: Fraction(v) for i, j, v in terms}
        rhs = Fraction(rhs)
        while row:
            c = min(row)
            a = row[c]
            if c not in pivots:
                pivots[c] = ({j: v/a for j, v in row.items()}, rhs/a)
                return
            vec, value = pivots[c]
            rhs -= a*value
            for j, v in vec.items():
                row[j] = row.get(j, 0) - a*v
                if not row[j]:
                    del row[j]
        require(rhs == 0, "inconsistent projected events")

    put([(10,10,1)], 1)
    for i, j in sorted(edges):
        put([(i,j,1)])
        put([(j,i,1)])
    for i in range(10):
        put([(i,i,1), (10,i,-1)])
        put([(i,i,1), (i,10,-1)])
    for labels in contexts.split():
        ids = sorted("123456789A".index(t) for t in labels)
        require(set(pairs(ids)) <= edges, "nonorthogonal context")
        for k in range(11):
            put([(k,i,1) for i in ids] + [(k,10,-1)])
            put([(i,k,1) for i in ids] + [(10,k,-1)])

    require(len(pivots) == 121, "underdetermined Gram system")
    answer = [0]*121
    for c in reversed(range(121)):
        vec, value = pivots[c]
        answer[c] = value - sum(v*answer[j] for j, v in vec.items() if j != c)
    rows = [answer[i:i+11] for i in range(0,121,11)]
    require(all(rows[i][i] > 0 for i in range(11)), "zero event")
    require(all(rows[i][j] == rows[j][i] for i,j in pairs(range(11))), "asymmetry")
    require({(i,j) for i,j in order if not rows[i][j]} == edges, "unfaithful graph")
    return dict(zip("123456789A", rows[:10]))


def rank_tests():
    # Three faithful rows of Bu, Wu and Xu, Table A1.
    h3 = event_gram("ICpdQiq^O", "157 149 379 25A 36A 48A 268A")
    h4 = event_gram("ICpdQjqNO", "25 157 268 149 379 36A 48A")
    h5 = event_gram("IUZurzmmo", "2468 1369 2579 147A 358A")

    def r(matrix, labels="123456789A"):
        return rank(matrix[t] for t in labels)

    require([r(x) for x in (h3,h4,h5)] == [4,4,6], "residual dimensions")
    require(r(h3, "268A") == 4, "H3 span")
    triples = "157 149 379 36A 48A".split()
    require(all(r(h4, x+y) == 4 for x, y in pairs(triples)), "H4 spans")
    ranks = [r(h4, t+"25") for t in triples]
    require(ranks == [3,4,4,4,4], "H4 pair")
    print("H3,H4,H5 ranks 4,4,6. H3 268A rank 4. H4 ten unions rank 4.")
    print("H4 ranks with 25 in the order 157 149 379 36A 48A:", *ranks)


def ceg():
    # Cabello, Estebaranz and Garcia-Alcaine, section 4, S4 then S5.
    rows = "1000 0010 0001 1100 0110 0011 1-00 01-0 1010 0101 010- 1001"
    rows += " 1-1- 11-- 1--1 111- 11-1 -111"
    return sorted({v for x in rows.split() for v in ("0"+x, x+"0")}
                  - {"01000", "00100"})


def witness(rows):
    vectors = [tuple(int(a) if a != "-" else -1 for a in row) for row in rows]
    require(all(len(v) == 5 and any(v) for v in vectors), "bad vector")
    require(all(rank(p) == 2 for p in pairs(vectors)), "coincident rays")
    ids = range(len(rows))
    neighbors = {i: set() for i in ids}
    for i, j in pairs(ids):
        if sum(a*b for a, b in zip(vectors[i], vectors[j])) == 0:
            neighbors[i].add(j)
            neighbors[j].add(i)

    def cliques(prefix, rest):
        if len(prefix) == 5:
            yield frozenset(prefix)
            return
        for i in sorted(rest):
            yield from cliques(prefix + (i,), {j for j in rest & neighbors[i] if j > i})

    return neighbors, list(cliques((), set(ids)))


def colorable(neighbors, bases):
    def visit(todo, forbidden):
        if not todo:
            return True
        candidates = min((b - forbidden for b in todo), key=len)
        return any(visit([b for b in todo if i not in b], forbidden | neighbors[i])
                   for i in candidates)
    return visit(bases, set())


def test_witness(rows, name):
    adj, bases = witness(rows)
    edges = sum(map(len, adj.values()))//2
    covered = {tuple(sorted(p)) for b in bases for p in pairs(b)}
    weak = {i: {j for j in adj[i] if tuple(sorted((i,j))) in covered} for i in adj}
    print(name, "rays, edges, bases, extra edges, bases-only colorable:",
          len(adj), edges, len(bases), edges-len(covered), colorable(weak, bases))
    require((len(adj), edges, len(bases), edges - len(covered)) == (29,151,16,25),
            "witness totals")
    require(not colorable(weak, bases), "bases-only control")
    require(not colorable(adj, bases), "KS witness failed")
    for i in adj:
        require(colorable(adj, [b for b in bases if i not in b]), "deletion")
    return adj, bases


def test_controls():
    adj, bases = test_witness(ceg(), "CEG")
    # Pavicic and Waegell, Appendix 2, entries in order 1 to T.
    pw = ("1-10- 10-00 1-110 01100 00100 10001 01010 1000- 010-0 11-0- "
          "11101 111-0 11-10 1-000 1-101 0010- 1-1-0 00110 11000 01-00 "
          "11110 100-0 1--10 00001 10100 11-01 0100- -1101 00010").split()
    test_witness(pw, "PW")
    ed = Counter(tuple(j for j, b in enumerate(bases) if i in b) for i in adj)
    require(not exclude(ed, len(bases), Counter(), cap=28), "false exclusion")
    try:
        witness(ceg() + [ceg()[0]])
    except ValueError as err:
        require(str(err) == "coincident rays", "wrong error")
    else:
        raise ValueError("duplicate accepted")
    # Outside rays 5 and 6 have disjoint supports on a five-ray basis.
    edges = [0]*7
    for i, j in [(5,2),(5,3),(5,4),(6,0),(6,1)]:
        edges[i] |= 1 << j
        edges[j] |= 1 << i
    require(close(edges, [31], 8) and edges[5] & (1 << 6), "missing forced edge")
    edges[5] |= 1 << 1
    edges[1] |= 1 << 5
    require(not close(edges, [31], 8), "one-coordinate outsider")
    print("PASS: 58 deletions, loose-cap KS control, duplicate and support tests.")


if __name__ == "__main__":
    rank_tests()
    test_controls()
    print("rays bases patterns direct nodes impossible protected")
    for n in (20, 21):
        for m in range(6, n//2+1):
            audit(n, m)
    print("PASS: no unresolved incidence pattern at maximum degree at most 8.")
