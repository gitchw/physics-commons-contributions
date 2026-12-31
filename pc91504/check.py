"""Small exact checks for PC-91504. Run with python -B check.py."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

D = ((0, 1), (1, 0), (0, -1), (-1, 0))
O = (0, 0)
W = ((-1, 1), (1, 1), (1, -1), (-1, -1))  # twice the potential


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def require(test):
    if not test:
        raise AssertionError("check failed")


def short_cycles(m):
    """Count rooted, directed simple cycles by extending self-avoiding paths."""
    seen = {O}
    out = Counter()

    def visit(x, depth):
        for step in D:
            y = add(x, step)
            if y == O:
                out[depth + 1] += 1
            elif y not in seen and depth + 1 + abs(y[0]) + abs(y[1]) <= m:
                seen.add(y)
                visit(y, depth + 1)
                seen.remove(y)

    visit(O, 0)
    return out


def cycle_rate():
    exact = short_cycles(12)
    require(exact == {2: 4, 4: 8, 6: 24, 8: 112, 10: 560, 12: 2976})
    print("Rooted cycles (length, count)", sorted(exact.items()))
    state = Counter({(O, -1): 1})
    rate = F(0)
    for m in range(1, 25):
        nxt = Counter()
        for (x, last), count in state.items():
            for j, step in enumerate(D):
                if last < 0 or (j - last) % 4 != 2:
                    nxt[add(x, step), j] += count
        state = nxt
        require(sum(state.values()) == 4 * 3**(m - 1))
        if m >= 4 and m % 2 == 0:
            closed = sum(state[O, j] for j in range(4))
            if m <= 12:
                require(exact[m] <= closed)
                closed = exact[m]
            rate += F(closed, m * 4**m)
    rate += F(3, 4)**25 / 26
    require(rate < F(92, 10000))
    print("Long-cycle density upper bound %.9f < 0.0092" % float(rate))


def edge_checks():
    avoidance = []
    for end in (D[0], D[1]):
        earlier = Counter()
        later = Counter()
        near = []
        for x, y, step in product(range(-9, 10), range(-9, 10), D[:2]):
            e = ((x, y), add((x, y), step))
            dist = min(abs(i - k) + abs(j - l)
                       for i, j in e for k, l in (O, end))
            if 1 <= dist <= 6:
                if (2*y + step[1], 2*x + step[0]) < end[::-1]:
                    earlier[dist] += 1
                    if dist == 1:
                        near.append(e)
                else:
                    later[dist] += 1
        require(earlier == later)
        for r in range(1, 7):
            require(sum(earlier[k] for k in range(1, r+1)) == 2*r*(r+3))
        poly = Counter()
        for subset in product((0, 1), repeat=len(near)):
            vertices = {v for bit, e in zip(subset, near) if bit for v in e}
            if len(vertices) == 2*sum(subset):
                poly[sum(subset)] += 1
        val = sum(c * F(-1, 16)**i for i, c in poly.items())
        avoidance.append(val)
        print("Earlier neighbors of", end, "matching counts",
              [poly[i] for i in range(max(poly)+1)], "avoidance", val)
    require(max(avoidance) == F(2339, 4096))
    require(max(avoidance) < F(15, 16)**8)
    return max(avoidance)


def log_bounds(x):
    """Natural log interval for a positive rational. Reduce to [1,2]."""
    def unit(y):
        z = (y-1)/(y+1)
        require(0 <= z <= F(1, 3))
        lo = 2 * sum(z**k / k for k in range(1, 32, 2))
        return lo, lo + 2*z**33 / (33*(1-z*z))

    x = F(x)
    require(x > 0)
    if x < 1:
        a, b = log_bounds(1/x)
        return -b, -a
    n = 0
    while x > 2:
        n += 1
        x /= 2
    a, b = unit(x)
    c, d = unit(F(2))
    return a+n*c, b+n*d


def rates(p1):
    def upper(x):
        return log_bounds(x)[1]

    l2, u2 = log_bounds(2)
    a, d = F(1, 8), F(92, 10000)
    u, v = a/(2*(1-2*(a+d))), d/(1-2*(a+d))
    marks = upper(1+4*u+2*v)/2 + a*upper(1/u) + d*upper(1/v)
    fail = {r: F(15, 16)**(2*r*(r+3)) for r in range(1, 7)}
    factor = {r: F(2*r+3 if r < 6 else 1025, 2*r+1) for r in range(2, 7)}
    pairs = a*(p1*upper(5) + sum(fail[r]*upper(factor[r]) for r in factor))
    long = d*upper(9)
    for r in (4, 5, 6):
        ball = {(i, j) for i in range(-r, r+1) for j in range(-r, r+1)
                if abs(i)+abs(j) <= r}
        edges = {frozenset((x, add(x, h))) for x in ball for h in D}
        require(len(edges) == 4*(r+1)**2)
        long += F(15, 16)**len(edges) * upper(factor[r])
    grid = upper(1025) / 256**2
    parts = [marks, pairs, long, grid]
    c = F(947, 1000)
    print("Upper costs in bits (marks, pairs, long, grid)")
    print(" ".join("%.9f" % float(t/l2) for t in parts))
    require(sum(parts) < c*l2)
    print("Total upper cost %.9f < 0.947 bits" % float(sum(parts)/l2))
    s = F(25, 47)**2
    g = 2*sum((2*s)**k / (2*k*(2*k-1)) for k in range(1, 5))
    g += 2*(F(1, 4)-s/2)**2
    x = F(247, 500)
    axis = sum((F(1, 2)+t)*log_bounds(1+2*t)[0] for t in (x, -x))
    axis += (F(1, 4)-x*x)/2
    require(min(g, axis) > c*u2)
    print("Lower rates in bits (norm, coordinate) %.9f %.9f > 0.947"
          % (float(g/u2), float(axis/u2)))
    # Without the no-mutual penalty the proposed radial certificate fails.
    require(g - 2*(F(1, 4)-s/2)**2 < c*l2)
    print("Negative control: four-term bound without mutual exclusion fails")


def finite_walks():
    """Periodic toy graph. No shape inference is made from this check."""
    size = 4
    vertices = list(product(range(size), repeat=2))
    nbr = {x: [tuple(t % size for t in add(x, h)) for h in D]
           for x in vertices}
    block = list(product((1, 2), repeat=2))
    cycles = walks = delayed = covered = 0
    for x in range(4):
        require(add(W[x], tuple(2*i for i in D[(x+1) % 4])) == W[(x+1) % 4])
    for bg, digits in product(range(4), product(range(4), repeat=4)):
        a = {(i, j): (bg+i+2*j) % 4 for i, j in vertices}
        a.update(zip(block, digits))
        b = a.copy()
        tau, frozen = {O: 0}, {O: a[O]}
        steps = Counter()
        for k in range(1, 6):
            x, ret = O, 0
            used = set()
            while ret != 4:
                b[x] = (b[x]+1) % 4
                y = nbr[x][b[x]]
                require((x, y) not in used)
                used.add((x, y))
                steps[x, y] += 1
                tau.setdefault(x, k)
                x = y
                ret += int(x == O)
            for x in tau:
                require(frozen.setdefault(x, b[x]) == b[x])
        require(len(tau) == len(vertices))
        for x in vertices:
            require(all(abs(tau[x]-tau[y]) <= 1 for y in nbr[x]))
            path = []
            y = x
            while y != O and y not in path:
                path.append(y)
                y = nbr[y][a[y]]
            if y != x or y == O or min(path) != x:
                continue
            cycles += 1
            delayed += int(len({tau[v] for v in path}) > 1)
            covered += int(len(path) == 2 and any(b[v] == a[v] for v in path))
        for x in vertices:
            if x == O:
                continue
            q = (b[x]-a[x]-1) % 4 + 1
            for j in range(4):
                extra = int((j-a[x]-1) % 4 < q)
                require(steps[x, nbr[x][j]] == 5-tau[x]+extra)
        walks += 1
    require(cycles > 0)
    require(delayed > 0 and covered > 0)
    print("Negative controls: different discovery times", delayed,
          "two-cycles using a final edge", covered)
    print("Finite torus tests", walks, "fields,", cycles, "off-origin cycles")


def cut_tests():
    # Edge counts read backwards from a common last exit.
    def counts(b, n):
        return tuple(sum((b-i) % 4 == j for i in range(n)) for j in range(4))

    for b, m, n in product(range(4), range(13), range(13)):
        if m <= n:
            continue
        diff = [i-j for i, j in zip(counts(b, m), counts(b, n))]
        require(min(diff) >= 0 and diff[(b-n) % 4] > 0)
        if (m-n) % 4 == 0:
            require(len(set(diff)) == 1 and min(diff) > 0)
    # A two-site block, with one incoming traversal per exterior edge.
    # Four departures at both sites or three at both sites.
    b = (0, 2)
    inner = (1, 3)
    records = []
    for n in (4, 3):
        flow = [counts(j, n) for j in b]
        for i in range(2):
            require(sum(flow[i]) == 3+flow[1-i][inner[1-i]])
            require(all(flow[i][j] == 1 for j in range(4) if j != inner[i]))
        records.append(tuple((j-n) % 4 for j in b))
    require(records == [b, inner])
    print("Negative control: same shell and last exits, distinct inputs", records)

    # The mutual edge can even remain fixed if its clock is allowed to change.
    core = {(0, 0): 1, (1, 0): 3}
    ring = {add(x, h): (j+2) % 4 for x in core for j, h in enumerate(D)
            if add(x, h) not in core}
    delta = {x: (1, 1, 1, 1) for x in core}
    delta.update({x: counts(j, 1) for x, j in ring.items()})
    for x, row in delta.items():
        require(sum(row) == sum(delta.get(add(x, h), (0,)*4)[(j+2) % 4]
                                for j, h in enumerate(D)))
    require(all(add(x, D[j]) in core for x, j in ring.items()))
    print("Negative control: balanced nonzero difference with unchanged central arrows")


def box_test():
    """Synthetic rows with prescribed final arrows and external inflows.

    Enumerate local balances, even ones that might not come from a walk.
    Use a common absolute grid clock and store one clock per connected
    group of marked pairs, plus the east tail on any long cycle.
    """
    box = (O, (1, 0), (1, 1), (0, 1))
    neighbor = [[box.index(add(x, h)) if add(x, h) in box else -1
                 for h in D] for x in box]
    total = adjacent = longer = collisions = 0
    for b in ((2, 1, 0, 3), (3, 2, 1, 0), (3, 1, 1, 3), (2, 2, 0, 0)):
        require(all(neighbor[i][j] < 0 for i, j in enumerate(b)))
        rows = {}
        for i in range(4):
            for m in range(1, 9):
                a = (b[i]-m) % 4
                # Generate a forward stack independently of cut_tests.
                dest = [neighbor[i][(a+t) % 4] for t in range(1, m+1)]
                rows[i, m] = (neighbor[i][a], [dest.count(j) for j in range(4)])
        seen = {}
        no_marks = set()
        for lengths in product(range(1, 9), repeat=4):
            stack = [rows[i, m] for i, m in enumerate(lengths)]
            boundary = tuple(lengths[j]-sum(r[j] for _, r in stack) for j in range(4))
            if min(boundary) < 0 or max(boundary) > 4:
                continue
            total += 1
            nxt = [x for x, _ in stack]
            pairs = tuple((i, j) for i, j in enumerate(nxt) if j > i and nxt[j] == i)
            tau = [2-(m-1)//4 for m in lengths]
            clocks = ()
            if pairs:
                # Any two disjoint pairs in this box are adjacent.
                adjacent += int(len(pairs) == 2)
                clocks = (tau[pairs[0][0]],)
            long = -1
            if nxt in ([1, 2, 3, 0], [3, 0, 1, 2]):
                longer += 1
                long = 0 if nxt[0] == 1 else 3
                clocks = (tau[long],)
            key = (boundary, pairs, long, clocks)
            require(key not in seen)
            seen[key] = lengths
            collisions += int(boundary in no_marks)
            no_marks.add(boundary)
    require(min(adjacent, longer, collisions) > 0)
    print("Balanced box rows", total, "adjacent pairs", adjacent, "long", longer,
          "record collisions 0")
    print("Negative control: repeated boundary keys without marks", collisions)


if __name__ == "__main__":
    cycle_rate()
    rates(edge_checks())
    finite_walks()
    cut_tests()
    box_test()
    print("PASS local checks only")
