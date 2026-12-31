"""Small exact tests for PC-10488. No packages, network, files or random seed."""
import sys
from collections import Counter
from itertools import combinations, product


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rejects(name, action):
    try:
        action()
    except ValueError as error:
        print("REJECT", name, "-", error)
        return
    raise RuntimeError("accepted negative control " + name)


# A coordinate is zero (None) or z^e, z = exp(2 pi i / 12).
# Reduce sums in the integer basis 1,z,z^2,z^3 using z^4 = z^2 - 1.
def reduce_sum(counts):
    a = list(counts)
    for j in range(11, 3, -1):
        a[j - 2] += a[j]
        a[j - 4] -= a[j]
    return tuple(a[:4])


def inner(u, v):
    counts = [0] * 12
    for a, b in zip(u, v):
        if a is not None and b is not None:
            counts[(b - a) % 12] += 1
    return counts


def norm_square(counts):
    # Multiply the actual inner product by its conjugate.
    coeff = [0] * 12
    terms = [(j, x) for j, x in enumerate(counts) if x]
    for a, x in terms:
        for b, y in terms:
            coeff[(a - b) % 12] += x * y
    return reduce_sum(coeff)


def gram(bases, norms):
    """Check every entry, including zeros. norms are squared column norms."""
    d = len(bases[0])
    require(len(norms) == len(bases), "norm list")
    for i, basis in enumerate(bases):
        require(len(basis) == d and all(len(v) == d for v in basis), "shape")
        for j, u in enumerate(basis):
            for k, v in enumerate(basis):
                target = norms[i] if j == k else 0
                require(reduce_sum(inner(u, v)) == (target, 0, 0, 0),
                        "within-basis Gram mismatch")
    for i, j in combinations(range(len(bases)), 2):
        for u, v in product(bases[i], bases[j]):
            sq = norm_square(inner(u, v))
            require(tuple(d * a for a in sq) == (norms[i] * norms[j], 0, 0, 0),
                    "squared cross overlap differs from 1/d")
    print(f"PASS d={d} bases={len(bases)} within={len(bases)*d*d} "
          f"cross={len(bases)*(len(bases)-1)//2*d*d}")


def gf_mul(a, b, q):
    # Binary polynomial basis, irreducible x^2+x+1 or x^3+x+1.
    c = 0
    while b:
        if b & 1:
            c ^= a
        b >>= 1
        a <<= 1
        if a >= q:
            a ^= {4: 7, 8: 11}[q]
    return c


def small_array(q, s, k):
    # Take one representative under simultaneous bit flips on field symbols.
    # For s=3 also use the four parallel classes of the affine plane of order 3.
    rows = []
    for x, y, u, v in product(range(0, q, 2), range(q), range(s), range(s)):
        row = []
        for a in range(k):
            t = x ^ gf_mul(a, y, q)
            w = (u, v, u + v, u - v)[a] % 3 if s == 3 else 0
            row.append(((t // 2) * s + w, t % 2))
        rows.append(row)
    return rows


def check_array(rows, n, k):
    target = Counter(product(range(n), range(n), range(2)))
    for a, b in combinations(range(k), 2):
        actual = Counter((r[a][0], r[b][0], r[a][1] ^ r[b][1]) for r in rows)
        require(actual == target, "coloured pair multiplicity")


def sign(r, c, h):
    if h == 12:
        if r == 0:
            return 1
        if c == 0 or c == r:
            return -1 if c == 0 else 1
        return 1 if (r - c) % 11 in (1, 3, 4, 5, 9) else -1
    return (-1) ** ((r & c).bit_count())


def columns(rows, n, k):
    bases = []
    h = 2 * n
    for a in range(k):
        basis = []
        for b in range(n):
            block = [x for x, row in enumerate(rows) if row[a][0] == b]
            require(len(block) == h, "block size")
            # Independent row order for each block.
            block = block[(a + b) % h:] + block[:(a + b) % h]
            for c in range(h):
                v = [None] * len(rows)
                for r, x in enumerate(block):
                    v[x] = (3 * rows[x][a][1] + (6 if sign(r, c, h) < 0 else 0)) % 12
                basis.append(v)
        bases.append(basis)
    return bases


def odd_triple(n):
    # Direct tensor product of three qubit bases with row/column/sum classes.
    # n=1 or 3. The first qubit basis has zeros.
    bases = []
    for a in range(3):
        basis = []
        for b, c, t in product(range(n), range(n), range(2)):
            vec = []
            for x, y, z in product(range(n), range(n), range(2)):
                if (x, y, x+y)[a] % n != b or (a == 0 and z != t):
                    vec.append(None)
                else:
                    phase = (12 // n) * c * (y if a == 0 else x)
                    vec.append((phase + z * (6*t + (3 if a == 2 else 0))) % 12)
            basis.append(vec)
        bases.append(basis)
    gram(bases, [n, 2*n, 2*n])


def rotated_triple():
    # A 3-4-5 rotation of the qubit triple. Integer pairs represent a+bi.
    bases = [(((3, 0), (-4, 0)), ((4, 0), (3, 0))),
             (((7, 0), (-1, 0)), ((-1, 0), (-7, 0))),
             (((3, 4), (-4, 3)), ((3, -4), (-4, -3)))]
    norms = [25, 50, 50]
    for i, a in enumerate(bases):
        for j, b in enumerate(bases):
            for r, u in enumerate(a):
                weights = [x*x + y*y for x, y in u]
                require(min(weights) > 0 and sum(weights) == norms[i], "zero or norm")
                require((weights[0] == weights[1]) == (i == 2), "flatness")
                for c, v in enumerate(b):
                    re = sum(x*w + y*z for (x, y), (w, z) in zip(u, v))
                    im = sum(x*z - y*w for (x, y), (w, z) in zip(u, v))
                    lhs = 2*(re*re + im*im)
                    rhs = norms[i]*norms[j]*(2*int(r == c) if i == j else 1)
                    require(lhs == rhs, "rotated triple mismatch")
    print("PASS rotated d=2 triple: no zeros, two nonflat bases")


def integer_test(n, k):
    """Expand the signed combination and compare every edge to the target."""
    pairs = list(combinations(range(k), 2))
    total = Counter()
    def add(labels, ones, weight):
        for i, j in pairs:
            total[i, j, labels.get(i, 0), labels.get(j, 0),
                  int((i in ones) != (j in ones))] += weight
    # Integer pair marginals with only colour zero.
    add({}, (), 2*n*n)
    for i, a in product(range(k), range(n)):
        add({i: a}, (), 2*n)
        add({}, (), -2*n)
    for (i, j), a, b in product(pairs, range(n), range(n)):
        add({i: a, j: b}, (), 2)
        add({i: a}, (), -2)
        add({j: b}, (), -2)
        add({}, (), 2)
    for (i, j), a in product(pairs, range(n)):
        for b in range(n):
            add({i: a, j: b}, (i,), 1)
            add({i: a, j: b}, (), -1)
        for mask, weight in [((i,), -n), ((), n), ((i,), n//2),
                             ((j,), n//2), ((i, j), -n//2), ((), -n//2)]:
            add({i: a}, mask, weight)
    target = Counter((i, j, a, b, t) for i, j in pairs for a, b, t in
                     product(range(n), range(n), range(2)))
    require(dict(total) == dict(target), "integer combination")
    # Enumerate all cut patterns directly for fractional regularity.
    for i, j in pairs:
        bits = Counter((m >> i ^ m >> j) & 1 for m in range(0, 1 << k, 2))
        require(bits == {0: 2**(k-2), 1: 2**(k-2)}, "unbalanced colours")


def boundary_checks():
    # A rank-one endpoint may be chosen on each of the six pairs.
    # Repeated choices force a common partner on the whole triangle.
    # No four indices can share one partner in the 3D traceless space.
    edges = list(combinations(range(4), 2))
    survivors = 0
    for choices in product(*edges):
        triangles = set()
        for i in range(4):
            chosen = [set(e) for e, a in zip(edges, choices) if a == i]
            for first, second in combinations(chosen, 2):
                triangles.add(frozenset(first | second))
        if len(triangles) == 1:
            tri = next(iter(triangles))
            if any(a in tri and not set(e) <= tri for e, a in zip(edges, choices)):
                continue
        elif len(triangles) > 1:
            continue
        survivors += 1
    require(survivors == 0, "four-index assignment survived")
    for n in (1, 3, 5, 7):
        # After a column permutation the first balanced sign vector is fixed.
        signs = (1,) * n + (-1,) * n
        require(all(sum(signs[j] for j in pos) != 0
                    for pos in combinations(range(2*n), n)), "second sign partner")
        require(all(((x ^ y) + (y ^ z) + (z ^ x)) % 2 == 0
                    for x, y, z in product(range(2), repeat=3)), "cut")
        require((3*n*n) % 2 == 1, "odd target")
    print("PASS boundary: 64 endpoint choices, zero survivors; odd n=1,3,5,7")


def main():
    for n, k in product((2, 4, 6), range(3, 8)):
        integer_test(n, k)
    print("PASS integer and fractional tests: n=2,4,6 k=3..7")
    for q, s, k in [(4, 1, 4), (8, 1, 6), (4, 3, 4)]:
        n = q*s//2
        rows = small_array(q, s, k)
        check_array(rows, n, k)
        gram(columns(rows, n, k), [2*n]*k)
    for n in (1, 3):
        odd_triple(n)
    rotated_triple()
    boundary_checks()
    rows = small_array(4, 1, 4)
    rows[0][0] = (0, 1)
    rejects("flipped bit in array", lambda: check_array(rows, 2, 4))
    rejects("flipped phase in bases", lambda: gram(columns(rows, 2, 4), [4]*4))
    bases = columns(small_array(4, 1, 4), 2, 4)
    bases[0][0][0] = None
    rejects("deleted amplitude", lambda: gram(bases, [4]*4))
    print("PASS finite checks only")


if __name__ == "__main__":
    sys.stdout.reconfigure(newline="\n")
    main()
