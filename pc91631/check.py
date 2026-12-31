"""Small, exact consistency tests for PC-91631. Python 3.10+, standard library."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

POS = ((1, 0), (0, 1), (1, -1))
DIR = POS + tuple((-x, -y) for x, y in POS)
CELL = tuple(product(range(4), repeat=2))


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def add(p, d):
    return p[0] + d[0], p[1] + d[1]


def mod4(p):
    return p[0] % 4, p[1] % 4


def matchings(free, fixed, periodic=False):
    """Fill the first available vertex. fixed stores the actual partner directions."""
    if not free:
        yield fixed.copy()
        return
    p = min(free)
    for d in DIR:
        u = add(p, d)
        if periodic:
            u = mod4(u)
        if u in free:
            fixed[p] = d
            fixed[u] = (-d[0], -d[1])
            yield from matchings(free - {p, u}, fixed, periodic)
            del fixed[p], fixed[u]


def frozen(m):
    # Parallel dimers separated by a unit vector on another axis give a flip.
    return all(m[mod4(add(p, d))] != v
               for p, v in m.items() for d in DIR if d != v and d != (-v[0], -v[1]))


def pinned(q, template):
    fixed = {p: template[mod4(p)] for p in q if add(p, template[mod4(p)]) not in q}
    return matchings(q - fixed.keys(), fixed)


def word(m, vertices):
    return tuple(m[p] for p in vertices)


def template_words(templates, vertices):
    return {tuple(t[mod4(p)] for p in vertices) for t in templates}


def split(templates, width, height):
    """Check the two augmented projection spaces via their atom incidence table."""
    q = set(product(range(width), range(height)))
    margin = (width - 4) // 2
    a = {p for p in q if p[0] < width - margin}
    b = {p for p in q if p[0] >= margin}
    regions = [sorted(x) for x in (a, b, q)]
    vocab = [template_words(templates, x) for x in regions]
    exteriors = [sorted(q - x) for x in (a, b)]
    total = common = mixed = 0
    distances = []
    obstructed = 0
    for template in templates:
        cells = Counter()
        rows, cols = Counter(), Counter()
        hits = 0
        for idx, m in enumerate(pinned(q, template)):
            total += 1
            da, db, dq = [word(m, x) in w for x, w in zip(regions, vocab)]
            require((da and db) == dq, "inconsistent gluing")
            if dq:
                common += 1
                hits += 1
                continue
            mixed += int(da or db)
            # Singleton for a local template, otherwise group by the exterior.
            i, j = [idx if flag else word(m, ext)
                    for flag, ext in zip((da, db), exteriors)]
            cells[i, j] += 1
            rows[i] += 1
            cols[j] += 1
        require(hits == 1 and cells, "missing pinned atom or complement")
        # Squared Hilbert-Schmidt norm after subtracting the common constant
        # on the non-template space. Each normalized atom has norm one.
        hs2 = sum(Fraction(v*v, rows[i]*cols[j]) for (i, j), v in cells.items()) - 1
        require(hs2 >= 0, "negative squared norm")
        distances.append(hs2)
        # If each marginal partition separates the two remaining points, both
        # projections act as the identity on their difference, unlike P_Q^*.
        if sum(rows.values()) == len(rows) == len(cols) == 2:
            obstructed += 1

    return total, common, mixed, max(distances), obstructed


def lozenges():
    """Local geometry with one central-edge endpoint per lozenge as anchor."""

    def around(origin):
        for u, v in combinations(POS, 2):
            for i, j in product(range(-4, 5), repeat=2):
                p = add(origin, (i, j))
                vertices = frozenset((p, add(p, u), add(p, v), add(add(p, u), v)))
                center = [x for x in vertices
                          if sum(add(x, d) in vertices for d in DIR) == 3]
                require(len(center) == 2, "wrong shared edge")
                yield vertices, min(center)
    origin = (0, 0)
    shapes = dict(around(origin))
    require(sum(origin in x for x in shapes) == 12, "incidence")
    counts = []
    for p, anchor in shapes.items():
        if anchor != origin:
            continue
        neighbors = [a for r, a in shapes.items() if p != r and p & r]
        require(all(max(abs(x), abs(y)) <= 2 for x, y in neighbors), "anchor distance")
        counts.append(len(neighbors))
    require(len(counts) == 3 and max(counts) <= 48, "degree")
    print("PASS lozenges per vertex = 12, intersecting neighbors =", sorted(counts))


def check_propagation(templates):
    """Build butterflies from the four outer triangles and test both toggles."""
    from math import isqrt
    patch = set(product(range(5), repeat=2))
    rings = set()
    for u, v in combinations(POS, 2):
        for x in patch:
            core = (x, add(x, u), add(add(x, u), v), add(x, v))
            if not set(core) <= patch:
                continue
            ring = []
            for a, b in zip(core, core[1:] + core[:1]):
                outer = ({add(a, d) for d in DIR} & {add(b, d) for d in DIR}) - set(core)
                require(len(outer) == 1, "outer triangle")
                ring.extend([a, outer.pop()])
            if set(ring) <= patch:
                require(len(set(ring)) == 8, "simple butterfly")
                rings.add(tuple(ring))

    def alternate(f, ring):
        for shift in (0, 1):
            if all(add(ring[i], f[mod4(ring[i])]) == ring[(i+1) % 8]
                   for i in range(shift, 8, 2)):
                return True
        return False

    steps = [(8, 0), (-8, 0), (0, 8), (0, -8)]
    tests = 0
    for f in templates:
        active = [b for b in rings if alternate(f, b)]
        require(active, "no spare butterfly")
        for b in active:
            for mark, step in product(b, steps):
                moved = tuple(add(p, step) for p in b)
                require(alternate(f, moved) and not set(b) & set(moved), "translation")
                cell = {add(mark, (i, j)) for i in range(16, 20) for j in range(16, 20)}
                require(not cell.intersection(b + moved), "touched period cell")
                for center in (mark, add(mark, step)):
                    require(all(abs(p[0]-center[0]) + abs(p[1]-center[1]) <= 64
                                for p in cell.union(b, moved)), "rigidity disk")
                tests += 1
    print(f"PASS spare butterflies in 12 templates, {tests} marked translations")

    budget = 16384
    r = 65536
    require(budget // 256 == 64 and 3*(r-6)**2 > (4*budget)**2, "collar")
    require(3*(r//2-6)**2 <= (4*budget)**2, "negative collar test")
    print("PASS negative control: half the stated collar fails the containment test")
    # Integer endpoints of central splits at and above the geometric threshold.
    lower = (2*r+4)**2
    for m in [lower + j for j in range(100)] + [10**p - j for p in range(11, 31)
                                                for j in (0, 1, 2)]:
        lo, hi, w = (2*m+4)//5, 3*m//5, isqrt(m-1)+1
        require(6*(hi-lo+1) >= m and 3*(hi+w) <= 2*m and 3*lo >= m, "split")
        require((w+2*r)**2 <= 4*m, "padded multiplicity")
    print("PASS 160 split and padded multiplicity tests")



def main():
    periodic = list(matchings(set(CELL), {}, periodic=True))
    templates = [m for m in periodic if frozen(m)]
    require((len(periodic), len(templates)) == (1920, 12), "periodic census")
    print("PASS period-four matchings = 1920, frozen templates = 12")
    for offset in CELL:
        require(len(template_words(templates, [add(p, offset) for p in CELL])) == 12,
                "ambiguous template")
    print("PASS full-period overlap distinguishes all 12 templates in 16 phases")
    require(len(template_words(templates, [(0, 0)])) < 12, "negative overlap test")
    print("PASS negative control: one full star does not determine a template")
    for n in (4, 5):
        q = set(product(range(n), repeat=2))
        counts = [sum(1 for _ in pinned(q, t)) for t in templates]
        if n == 4:
            require(counts.count(1) == 2, "negative filling test")
            print("PASS negative control: two template exteriors force a unique 4x4 filling")
        else:
            require(min(counts) >= 2, "template exterior has no alternative")
            print("PASS 5x5 template-pinned completion counts =", sorted(counts))
    narrow = split(templates, 6, 5)
    require(narrow == (1295, 12, 0, Fraction(89, 1008), 0), "narrow split")
    print("PASS 6x5, 12 template boundaries: fillings=1295, exactly one=0")
    tiny = split(templates, 8, 4)
    require(tiny == (1151, 12, 0, 1, 1), "failed to detect small-window obstruction")
    print("PASS negative control: an 8x4 fiber has two separated non-template atoms")
    for width, expected in [(10, (7204, 12, 4, Fraction(5, 18), 0)),
                            (12, (45843, 12, 36, Fraction(55, 144), 0))]:
        data = split(templates, width, 4)
        require(data == expected and data[2] > 0 and data[3] < 1, "projection test")
        print(f"PASS {width}x4, 12 template boundaries: fillings={data[0]}, "
              f"both={data[1]}, exactly one={data[2]}, max HS^2={data[3]}")
    lozenges()
    check_propagation(templates)


if __name__ == "__main__":
    main()
