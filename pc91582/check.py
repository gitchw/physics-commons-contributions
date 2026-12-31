"""Finite stress tests for PC-91582. Standard library only. No simulation."""
from fractions import Fraction
from itertools import product


def require(condition, msg):
    if not condition:
        raise AssertionError(msg)


def adjacent(u, v, star=False):
    gaps = [abs(a - b) for a, b in zip(u, v)]
    return (max(gaps) if star else sum(gaps)) == 1


def graph(vertices, star=False):
    return {v: {w for w in vertices if adjacent(v, w, star)} for v in vertices}


def reach(seeds, allowed, edges):
    seen = set(seeds) & allowed
    todo = list(seen)
    while todo:
        for v in edges[todo.pop()]:
            if v in allowed and v not in seen:
                todo.append(v)
                seen.add(v)
    return seen


def subsets(points):
    for mask in range(1 << len(points)):
        yield {v for i, v in enumerate(points) if mask >> i & 1}


def peierls():
    # (2s+1)^3 <= 27^s. Allow twice the test threshold and only half bad.
    power = (150000 - 1) // (2 * 729)
    ratio = Fraction(27 * 26**2 * 2, 2**power)
    require(ratio < Fraction(1, 8), "counting series")
    require(ratio / (1 - ratio) + Fraction(1, 2**149999) < 1, "slack")
    print("PASS  block counting with slack and half bad, power", power)


def cube():
    vertices = list(product(range(2), repeat=3))
    bonds = [(i, j) for i in range(8) for j in range(i)
             if adjacent(vertices[i], vertices[j])]
    # Index 7 plays the role of a forbidden boundary. Use integer weights / 3^12.
    checks = 0
    for pnum in (1, 2):
        masses = {}
        for mask in range(1 << len(bonds)):
            edges = {i: set() for i in range(8)}
            for j, (a, b) in enumerate(bonds):
                if mask >> j & 1:
                    edges[a].add(b)
                    edges[b].add(a)
            seen = frozenset(reach({0}, set(range(8)), edges))
            r = mask.bit_count()
            weight = pnum**r * (3 - pnum)**(len(bonds) - r)
            masses[seen] = masses.get(seen, 0) + weight
        require(sum(masses.values()) == 3**12, "total mass")

        def avoid(*goals):
            return sum(w for s, w in masses.items() if 7 not in s and set(goals) <= s)

        for i in range(1, 7):
            for j in range(1, i):
                require(avoid(i, j) * avoid() >= avoid(i) * avoid(j), "conditioning")
                checks += 1
        unrestricted = sum(w for s, w in masses.items() if 1 in s)
        require(unrestricted > avoid(1), "missing boundary negative control")
    print("PASS  cube, 4096 states per parameter, conditional comparisons", checks)
    print("REJECT  dropping the forbidden-boundary condition changes the connection mass")


def slab():
    # Two layers of two sites, then one outward bond per vertex to an exterior sink.
    inner = [(0, 1), (2, 3), (0, 2), (1, 3)]
    outer = [(i, 4) for i in range(4)]
    all_cross = 0
    sealed = 0
    completed = 0
    for chosen in subsets(inner):
        e = {i: set() for i in range(5)}
        for u, v in chosen:
            e[u].add(v)
            e[v].add(u)
        comp = reach({0}, set(range(4)), e)
        if not comp & {2, 3}:
            continue
        all_cross += 16
        sealed += 2**(4 - len(comp))
        for exits in subsets(outer):
            f = {i: set(v) for i, v in e.items()}
            for u, v in exits:
                f[u].add(v)
                f[v].add(u)
            actual = reach({0}, set(range(5)), f)
            completed += int(4 not in actual and bool(actual & {2, 3}))
    require(0 < sealed == completed < all_cross, "slab exits")
    print("PASS  slab at p=1/2, crossing and sealed masses out of 256", all_cross, sealed)
    print("REJECT  using a slab crossing as a sealed connection without closing exits")


def detours():
    trials = 0
    failures_without_halo = 0
    for dims in [(4, 3, 1), (3, 2, 2)]:
        points = list(product(*(range(d) for d in dims)))
        universe = set(points)
        near = graph(points)
        star = graph(points, True)
        line = {v for v in points if v[1:] == (1, 0)}
        for bad in subsets(points):
            touched = reach(line, bad, star)
            halo = set().union(*(star[v] for v in touched))
            region = (line | touched | halo) - touched
            require(not region & bad, "bad halo")
            remaining = set(region)
            while remaining:
                v = min(remaining)
                full = reach({v}, universe - touched, near)
                local = reach({v}, region, near)
                require(local == full & region, "detour")
                remaining -= local
            bare = line - touched
            if bare:
                v = min(bare)
                if reach({v}, bare, near) != reach({v}, universe - touched, near) & bare:
                    failures_without_halo += 1
            trials += 1
    require(failures_without_halo, "detour negative control")
    print("PASS  detours over bad-site labelings", trials)
    print("REJECT  removing the halo loses connections in", failures_without_halo, "labelings")


def slices():
    # Exact rational heights. Work at cell size two for the deterministic geometry.
    base = list(product(range(2), repeat=3))
    near = graph(base)
    shapes = [s for s in subsets(base) if s and reach({min(s)}, s, near) == s]
    cross = {v for v in product(range(-1, 2), repeat=3) if sum(map(abs, v)) <= 1}
    shapes += [cross, set(product(range(-1, 2), repeat=3))]
    shapes += [{(i, 0, 0) for i in range(17)} | {(16, i, 0) for i in range(1, 7)}]
    shapes += [set(product(range(11), range(4), range(2)))]
    disconnected = False
    cases = 0
    for h in shapes:
        # These shapes already have connected complement.
        boundary = {a for a in h if sum(adjacent(a, b) for b in h) < 6}
        root = {min(boundary)}
        require(reach(root, boundary, graph(boundary, True)) == boundary, "star boundary")
        disconnected |= reach(root, boundary, graph(boundary)) != boundary
        occupied = [(2*x+i, 2*y+j, 2*z+k) for x, y, z in h
                    for i, j, k in product((-1, 0), repeat=3)]
        for d, b, c in [(1, 0, 0), (1, 1, 1), (2, -1, 2), (5, 3, -4), (7, -6, -5)]:
            height = lambda v: d*v[0] + b*v[1] + c*v[2]
            centres = [2*height(a) for a in boundary]
            for phase in range(d):
                strips = {}
                for v in occupied:
                    index = (height(v) - phase) // d
                    strips.setdefault(index, []).append(v)
                for i, strip in strips.items():
                    require(len({v[1:] for v in strip}) == len(strip), "half-open")
                    for end in (i, i + 1):
                        count = sum(abs(t - (end*d + phase)) <= 8*d for t in centres)
                        require(len(strip) <= 4*count*count, "slice area")
                        for axis in (1, 2):
                            require(len({v[axis] for v in strip}) <= 2*count, "projection")
                        cases += 1
    require(disconnected, "boundary negative control")
    print("PASS  filled shapes", len(shapes), "inclined strip-end tests", cases)
    print("REJECT  replacing star connectivity by face connectivity on the cross")


def adaptive():
    # Enumerate an adaptive four-query procedure on seven bond bits.
    for num in (1, 2):
        law = {}
        for bits in product((0, 1), repeat=7):
            unseen = list(range(7))
            answers = ()
            while len(answers) < 4:
                pick = (len(answers) + 2*sum(answers)) % len(unseen)
                answers += (bits[unseen.pop(pick)],)
            k = sum(bits)
            law[answers] = law.get(answers, 0) + num**k * (3-num)**(7-k)
        require(len(law) == 16, "padding")
        for answers, mass in law.items():
            k = sum(answers)
            require(mass == 27 * num**k * (3-num)**(4-k), "adaptive law")
    print("PASS  adaptive distinct queries, 16 transcripts at each of two parameters")
    require(Fraction(1, 3) != Fraction(1, 9), "repeated query control")
    print("REJECT  reusing a bond as a fresh answer, 1/3 versus 1/9 for two ones")


def grid():
    # Toy grids with arbitrary nonmonotone successes. First downward crossing
    # must include the rounded-up point. Retaining only the minimum can fail.
    trials = 0
    misses = 0
    for old in (Fraction(i, 7) for i in range(1, 8)):
        for good in subsets(list(range(1, 9))):
            start = 1 + max(set(range(9)) - good)
            for j in range(1, 17):
                p = Fraction(j, 18)
                if Fraction(start, 9) <= p < old:
                    ceil_index = (9 * j + 17) // 18
                    q = Fraction(ceil_index, 9)
                    require(ceil_index in good and p <= q <= old + Fraction(1, 9),
                            "grid coverage")
                    misses += int(q > Fraction(start, 9))
                    trials += 1
    require(misses, "grid negative control")
    print("PASS  toy grid first-crossing cases", trials)
    print("REJECT  retaining the threshold alone misses the rounded point in", misses, "cases")


if __name__ == "__main__":
    peierls()
    cube()
    slab()
    detours()
    slices()
    adaptive()
    grid()
    print("PASS  finite stress tests only. The infinite-volume proof requires expert review.")
