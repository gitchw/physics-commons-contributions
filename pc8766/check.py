"""Deterministic finite tests for PC-8766. Python standard library only."""
from itertools import product
from fractions import Fraction as Q


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def reject(test, name):
    try:
        test()
    except ValueError as err:
        require(str(err) == name, "unrelated exception")
        print("negative test passed -", name)
        return
    raise AssertionError("mutation survived - " + name)


def runs(word, k):
    return sum(all(word[t:t+k]) for t in range(len(word)-k+1))


def finite_minimum():
    # All simple corner-to-corner paths on the 3 x 3 vertex square.
    nodes = list(product(range(3), repeat=2))
    edges = [(v, w) for v in nodes for w in nodes
             if v < w and sum(abs(a-b) for a, b in zip(v, w)) == 1]
    adj = {v: [] for v in nodes}
    for i, (v, w) in enumerate(edges):
        adj[v].append((w, i))
        adj[w].append((v, i))

    def paths(v, seen, word):
        if v == (2, 2):
            yield word
            return
        for w, i in adj[v]:
            if w not in seen:
                yield from paths(w, seen | {w}, word + (i,))

    words = list(paths((0, 0), {(0, 0)}, ()))
    require(len(words) == 12 and len(edges) == 12, "grid enumeration")
    k = 2
    states = 1 << len(edges)
    costs, optimizers = [], []
    for m in range(states):
        def price(path):
            high = [(m >> e) & 1 for e in path]
            return len(path) + sum(high) + runs(high, k)
        opt = min(words, key=price)
        costs.append(price(opt))
        optimizers.append(opt)
    max_v = 0
    for m, opt in enumerate(optimizers):
        ds = [costs[m | (1 << i)] - costs[m] for i in range(len(edges))]
        require(all(0 <= d <= 1+k for d in ds), "edge increment")
        require(all(i in opt or d == 0 for i, d in enumerate(ds)), "off-path increase")
        v = sum(d*d for d in ds)
        require(v <= len(opt)*(2+k)**2, "squared-increment bound")
        max_v = max(max_v, v)
    print(f"finite minimum - {len(words)} paths, {states} fields, max squared sum {max_v}")
    reject(lambda: require(runs([1, 1, 1], 2) == 1, "discarded overlapping run"),
           "discarded overlapping run")


def forced_shells():
    # Reverse enumeration of all final k steps at first entry.
    steps = ((1, 0), (-1, 0), (0, 1), (0, -1))

    def audit(k, thickness):
        r = 2
        total = 0
        for end in product(range(-r, r+1), repeat=2):
            if max(map(abs, end)) != r:
                continue
            for moves in product(steps, repeat=k):
                z = end
                high = []
                for dx, dy in moves:
                    z = z[0]+dx, z[1]+dy
                    radius = max(map(abs, z))
                    if radius <= r:
                        break
                    high.append(radius <= r+thickness)
                else:
                    total += 1
                    require(all(high), "shell too thin")
        require(total > 0, "empty path class")
        return total

    total = sum(audit(k, k) for k in range(1, 6))
    print("last steps at first entry -", total, "suffixes")
    reject(lambda: audit(4, 3), "shell too thin")
    # A low edge redraws from the bounded high interval. A huge one stays huge.
    initial = (1, 3, 100)
    modified = tuple(3 if v < 3 else v for v in initial)
    require(all(y >= x for x, y in zip(initial, modified)), "shell monotonicity")
    reject(lambda: require(all(3 >= x for x in initial), "lowered huge exterior edge"),
           "lowered huge exterior edge")


def multiple_visits():
    # Q_2 is visited twice, separated by an exterior excursion above it.
    old = [(-6, 0), (-5, 0), (-4, 0), (-3, 0), (-2, 0), (-1, 0),
           (-1, 1), (-1, 2), (-1, 3), (0, 3), (1, 3), (1, 2),
           (1, 1), (1, 0), (2, 0), (3, 0), (4, 0), (5, 0), (6, 0)]
    inside = [i for i, z in enumerate(old) if max(map(abs, z)) <= 2]
    lo, hi = min(inside), max(inside)
    new = old[:lo] + [(j, 0) for j in range(-2, 3)] + old[hi+1:]
    for path in (old, new):
        require(len(path) == len(set(path)), "simple replacement")
        require(all(abs(x-X)+abs(y-Y) == 1
                    for (x, y), (X, Y) in zip(path, path[1:])), "adjacency")
    require(len(new) < len(old), "replacement length")
    # Enumerate high/low states of every exterior edge kept by the splice.
    count = 0
    for k in (1, 2, 3):
        for bits in product((0, 1), repeat=6):
            prefix, suffix = list(bits[:3]), list(bits[3:])
            for middle in (0, 1):
                before = prefix + [middle]*(len(old)-1-6) + suffix
                after = prefix[:] + [1] + [0]*4 + [1] + suffix[:]
                raised = 0
                for j in range(k-1):
                    for index in (2-j, len(after)-3+j):
                        raised += 1-after[index]
                        after[index] = 1
                require(runs(after, k) >= 2, "missing entry or exit run")
                require(runs(after, k)-runs(before, k) <= k*(raised+2), "run budget")
                count += 1
    print("two visits -", count, "splice checks")


def comparison():
    # Low probability 1/3 and high probability 2/3, including ties.
    # Close prices alone cannot guarantee an improvement. A constant
    # all-low competitor at 10 beats a reducible competitor at 40.
    reject(lambda: require(min(40, 10)-min(20, 10) >= 20,
                           "missing high-edge premise"), "missing high-edge premise")
    lhs = rhs = Q(0)
    close = 0
    for word in product((0, 1), repeat=5):
        prob = Q(2**sum(word), 3**len(word))

        def price(x):
            return min(20*x[0]+20*x[1]+20*x[2], 20*x[3]+20*x[4])

        def f(x):
            return min(52, max(0, 25+16-price(x)))

        changes = [f(word[:j]+(0,)+word[j+1:])-f(word)
                   for j, bit in enumerate(word) if bit]
        require(all(d >= 0 for d in changes), "nonmonotone replacement")
        if abs(25-price(word)) <= 16:
            close += 1
            require(max(changes) >= 20, "clipped price failed to gain")
        lhs += prob*sum(changes)
        rhs += prob*f(word)*(2*word.count(0)-word.count(1))
    require(lhs == rhs and lhs > 0 and close > 0, "product integration")
    print("product integration - both sides", lhs, "close fields", close)
    reject(lambda: require(lhs == -rhs, "reversed likelihood sign"),
           "reversed likelihood sign")


if __name__ == "__main__":
    finite_minimum()
    forced_shells()
    multiple_visits()
    comparison()
    print("PASS - auxiliary finite tests only. No official checker or proof certification.")
