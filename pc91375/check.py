"""Exact checks for the lower bound in proof.md. Python 3.10+, standard library."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from random import Random

if not __debug__:
    raise SystemExit("Run without -O. The checks use assertions.")


def bit(a, b):
    return (a & b).bit_count() % 2


def anti(a, b):
    return bit(a >> 3, b) ^ bit(b >> 3, a)


def blocks():
    for a, b, c in combinations(range(1, 64), 3):
        if not (anti(a, b) or anti(a, c) or anti(b, c)) and a ^ b != c:
            yield tuple(sorted((a, b, c, a ^ b ^ c)))


def shift(mask, b):
    return sum(1 << (x ^ b) for x in range(8) if mask >> x & 1)


def candidates():
    """Section 3. A domain has bit m set if the eight-bit mask m is allowed."""
    base = {1, 2, 4}
    opts = {i: [] for i in range(1, 8)}
    for i in opts:
        kernel = {x for x in base if not bit(x, i)}
        for m in range(256):
            if m.bit_count() > 2 * i.bit_count() + 4:
                continue
            for side in (0, 1):
                half = {8*i+x for x in range(8) if bit(i, x) == side and m >> x & 1}
                span = {0}
                for v in kernel | half:
                    span |= {v ^ x for x in span}
                if len(span) < 8:
                    break
            else:
                assert m.bit_count() >= 2 * i.bit_count()
                opts[i].append(m)

    rules, wide = {}, []
    quartets = sorted(set(blocks()))
    assert len(quartets) == 945
    for block in quartets:
        if base.intersection(block):
            continue
        cs = sorted({v >> 3 for v in block if v >> 3})
        if len(cs) <= 1:
            continue
        d = {j: sum(1 << (v % 8) for v in block if v >> 3 == j) for j in cs}
        if len(cs) == 4:
            wide.append(d)
        else:
            line = tuple(sorted({cs[0], cs[1], cs[0] ^ cs[1]}))
            assert set(cs) <= set(line)
            rules.setdefault(line, []).append(d)
    assert len(rules) == 7

    @lru_cache(None)
    def last_domain(i, m, j, n, k):
        line = tuple(sorted((i, j, k)))
        need = [d.get(k, 0) for d in rules[line]
                if not (d.get(i, 0) & m or d.get(j, 0) & n)]
        if 0 in need:
            return 0
        return sum(1 << o for o in opts[k] if all(o & t for t in need))

    missed = {(i, m): sum(1 << n for n, d in enumerate(wide) if not d.get(i, 0) & m)
              for i in opts for m in opts[i]}
    domain = {(i, s): sum(1 << m for m in opts[i] if m.bit_count() <= 2*i.bit_count()+s
                          and (i not in base or all(m <= shift(m, b) for b in range(i, 8, i))))
              for i in opts for s in range(5)}
    chosen = [0] * 8

    def visit(i, slack, remaining):
        masks = domain[i, slack]
        if i in (2, 4):
            masks &= domain[i, chosen[i//2].bit_count()-2]
        for j in range(1, i):
            k = i ^ j
            if j < k < i:
                masks &= last_domain(j, chosen[j], k, chosen[k], i)
                if not masks:
                    return
        while masks:
            lowest = masks & -masks
            masks -= lowest
            m = lowest.bit_length() - 1
            unhit = remaining & missed[i, m]
            chosen[i] = m
            if i == 7:
                if not unhit:
                    yield base | {8*j+x for j in range(1, 8) for x in range(8)
                                  if chosen[j] >> x & 1}
            else:
                yield from visit(i+1, slack+2*i.bit_count()-m.bit_count(), unhit)

    yield from visit(1, 4, (1 << len(wide)) - 1)


# A second encoding counts mismatched nonidentity tensor factors.
def letters(p, n):
    return "".join("IZXY"[2*((p >> (n+i)) & 1) + ((p >> i) & 1)]
                   for i in reversed(range(n)))


def commute(p, q):
    return sum(a != b and "I" not in (a, b) for a, b in zip(p, q)) % 2 == 0


def planes_and_neighbors():
    pts = range(1, 64)
    names = {x: letters(x, 3) for x in pts}
    nb = {x: {y for y in pts if commute(names[x], names[y])} for x in pts}
    # A commuting independent triple has exactly its own plane as centralizer.
    planes = {frozenset(nb[x] & nb[y] & nb[z]) for x, y, z in combinations(pts, 3)
              if y in nb[x] and z in nb[x] and z in nb[y] and z != x ^ y}
    assert len(planes) == 135 and all(len(P) == 7 for P in planes)
    return planes, nb


def spans(S, planes):
    return all(any(x ^ y != z for x, y, z in combinations(P & S, 3)) for P in planes)


def transformations():
    for perm in permutations((1, 2, 4)):
        T = [sum(v for j, v in enumerate(perm) if i >> j & 1) for i in range(8)]
        for a, b, c, d, e, f in product(range(2), repeat=6):
            cols = (a+2*b+4*c, b+2*d+4*e, c+2*e+4*f)
            S = [0]
            for col in cols:
                S += [x ^ col for x in S]
            yield [(T[i] << 3) + (T[z] ^ S[T[i]]) for i in range(8) for z in range(8)]


def census(planes, nb):
    samples = list(candidates())
    assert Counter(map(len, samples)) == {30: 11, 31: 317}
    print("Normalized three-qubit sets    30: 11, 31: 317, smaller: 0")
    expanded = set()
    maps = list(transformations())
    for R in samples:
        assert spans(R, planes)
        for T in maps:
            expanded.add(tuple(sorted(T[p] for p in R)))
        deg = {p: len(nb[p] & R)-1 for p in R}
        low = {p for p in R if deg[p] == 10}
        assert min(deg.values()) == 10
        if len(R) == 31:
            continue
        assert len(low) == 6 and all(y not in nb[x] for x, y in combinations(low, 2))
        assert all(low - nb[x] for x in R)
        counts = Counter()
        for P in planes:
            points = P & R
            if len(points) != 3:
                continue
            a, b, c = sorted(points, key=deg.get)
            key = deg[a], deg[b], deg[c]
            counts[key] += 1
            if key == (10, 11, 11):
                assert b ^ c not in R and len(nb[b ^ c] & R) == 18
        assert counts == {(10,11,11): 6, (10,11,13): 24, (10,12,12): 12, (10,12,13): 48}
    assert Counter(map(len, expanded)) == {30: 720, 31: 24600}
    print("Expanded fixed-basis sets      30: 720, 31: 24600")
    print("Degree triples per minimum     (10,11,11):6 (10,11,13):24 (10,12,12):12 (10,12,13):48")
    print("Six low points and commuting count 18 checked on every normalized minimum")
    # Direct deletion, and an ordinary nonminimal positive control.
    R = next(R for R in samples if len(R) == 30)
    assert all(not spans(R - {p}, planes) for p in R)
    assert spans(R | {3, 5}, planes)
    print("Controls                       all 30 deletions fail, two-point enlargement spans")

def seven_rows():
    valid = []
    for v in combinations_with_replacement(range(1, 16), 7):
        if sum(x.bit_count() for x in v) > 8:
            continue
        u = [sum(not bit(x, y) for y in v) for x in range(16)]
        if min(u) < 1 or min(u[i] for i in (1, 2, 4, 8)) < 5:
            continue
        valid.append(v)
        ones = [p for p in range(1, 16) if u[p] == 1]
        assert sorted(p.bit_count() for p in ones) == [3, 3, 4]
        for p in ones:
            hsum = sum(not bit(p, row) and not bit(q, row)
                       for q in (1, 2, 4, 8) for row in v)
            assert hsum == (2 if p == 15 else 3)
    assert len(valid) == 6
    assert (1, 1, 2, 2, 4, 4, 8) not in valid  # column sums alone fail at 15
    print("Seven rows                     6 coordinate choices, all-unit control rejected")


def extension_test(planes, nb):
    """Independent count test for Section 6, no character sums."""
    z = 1
    reps = sorted(p for p in nb[z] if not p & 1)
    ovoids = [O for O in combinations(reps, 5)
              if all(x not in nb[y] for x, y in combinations(O, 2))]
    assert len(ovoids) == 6
    blocks = [sum(1 << x for x in P) for P in planes if z not in P]
    assert len(blocks) == 120
    # For any one ovoid, its first four points form a basis. Relabeling
    # the five preserves the bracket. A change of lifts by a linear form
    # normalizes any four of the five bits. Test both remaining choices.
    def extend(yes, no):
        while True:
            start = yes | no
            opts = None
            for m in blocks:
                need = 4 - (yes & m).bit_count()
                left = m & ~(yes | no)
                if need < 0 or need > left.bit_count():
                    return False
                if need == 0:
                    no |= left
                elif need == left.bit_count():
                    yes |= left
                elif opts is None or left.bit_count() < opts.bit_count():
                    opts = left
            if yes | no == start:
                break
        if opts is None:
            return True
        p = opts & -opts
        return extend(yes | p, no) or extend(yes, no | p)

    for last in (0, 1):
        no = (1 << z) | sum(1 << (x ^ (last if j == 4 else 0))
                            for j, x in enumerate(ovoids[0]))
        yes = sum(1 << p for p in nb[z]) ^ no
        assert yes.bit_count() == 25 and not extend(yes, no)
    # Negative control against using only the outside counts.
    C = {8, 40, 27, 43, 11, 12, 46, 25, 59, 60, 62, 57}
    assert not C & nb[z]
    assert Counter(len(P & C) for P in planes if z not in P) == {1: 60, 2: 60}
    print("25-point extension             neither sign case extends, relaxed 12-set hits 60 + 60")


def local_counts():
    # A set of size 75 need not span. The identities still hold with signed excess.
    rng = Random(91375)
    basis = {1, 2, 4, 8}
    S = basis | set(rng.sample(range(16, 256), 71))
    names = [letters(p, 4) for p in range(256)]
    orth = {a: {p for p in S if commute(names[a], names[p])} for a in range(1, 16)}
    v = {}
    for i in range(1, 16):
        K = {p for p in range(16) if not bit(p, i)}
        v[i] = 0
        for side in (0, 1):
            L = K | {16*i+p for p in range(16) if bit(p, i) == side}
            assert all(commute(names[p], names[q]) for p, q in combinations(L, 2))
            v[i] += len(S & L) - 4
    assert sum(v.values()) == 7
    u = {p: len(orth[p]) + 8*(p in S) - 36 for p in orth}
    assert all(u[p] == sum(v[i] for i in v if not bit(i, p)) for p in u)
    for a, b in combinations(u, 2):
        h = len(orth[a] & orth[b]) + 4*len({a, b, a ^ b} & S) - 20
        assert 2*h == u[a] + u[b] + u[a ^ b] - 7
        assert h == sum(v[i] for i in v if not bit(i, a) and not bit(i, b))
    print("Direct incidence test          30 neighbors, 15 points and 35 lines")


def matrix_controls():
    # Direct tensor action in the computational basis. All real/imaginary
    # components and intermediate sums are small integers, exact in binary64.
    factors = {"I": ((0,1), (1,1)), "X": ((1,1), (0,1)),
               "Y": ((1,1j), (0,-1j)), "Z": ((0,1), (1,-1))}
    words = list(product("IXYZ", repeat=4))

    def column(word, j):
        row, amp = 0, 1
        for k, op in enumerate(word):
            target, mul = factors[op][(j >> (3-k)) & 1]
            row, amp = row*2 + target, amp*mul
        return row, amp

    def data(psi):
        out = []
        for word in words:
            value = 0
            for j, a in enumerate(psi):
                i, z = column(word, j)
                value += psi[i].conjugate() * z * a
            assert value.imag == 0
            out.append(value.real)
        return out

    def projector(psi):
        return [[x * y.conjugate() for y in psi] for x in psi]

    plus, minus = [1]+[0]*14+[1], [1]+[0]*14+[-1]
    left, right = data(plus), data(minus)
    diff = [a-b for a, b in zip(left, right)]
    support = {''.join(w) for w, d in zip(words, diff) if d}
    assert support == {"XXXX","XXYY","XYXY","XYYX","YXXY","YXYX","YYXX","YYYY"}
    assert all(a == b for w, a, b in zip(words, left, right) if "I" in w)
    assert left[words.index(tuple("XXXX"))] != right[words.index(tuple("XXXX"))]
    A, B = projector(plus), projector(minus)
    D = [[a-b for a, b in zip(x, y)] for x, y in zip(A, B)]
    # Exactly two off-diagonal entries on opposite corners give rank two.
    assert [(i,j,D[i][j]) for i,j in product(range(16), repeat=2) if D[i][j]] == [
        (0,15,2), (15,0,2)]
    for j in range(16):
        col = [0]*16
        for w, d in zip(words, diff):
            i, z = column(w, j)
            col[i] += d*z
        assert col == [16*row[j] for row in D]
    psi = [complex(j-5, j%3-1) for j in range(16)]
    phase = [1j*x for x in psi]
    assert projector(psi) == projector(phase) and data(psi) == data(phase)
    other = psi.copy()
    other[2] *= 1j
    assert sum(x.conjugate()*y for x, y in zip(psi, other)) != 0
    p, q = data(psi), data(other)
    assert p[0] == q[0] and p != q
    print("Tensor tests                   global phase invariant, nonorthogonal pair separated")
    print("Kernel test                    GHZ signs agree on 248 strings, rank 2, XXXX separates")


if __name__ == "__main__":
    planes, neighbors = planes_and_neighbors()
    census(planes, neighbors)
    seven_rows()
    extension_test(planes, neighbors)
    local_counts()
    matrix_controls()
    print("PASS: local exact checks for the new lower bound. No official checker.")
