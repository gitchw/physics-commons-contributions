"""Finite checks for PC-90206. Standard library only. Run with python -B check.py."""

from itertools import combinations_with_replacement, product
from math import ceil, comb, log


def require(ok, label):
    if not ok:
        raise ValueError(label)


# Exact matrices in a diagonally rescaled occupation basis.
def add(*terms):
    result = {}
    for factor, matrix in terms:
        for key, val in matrix.items():
            result[key] = result.get(key, 0) + factor * val
    return {key: val for key, val in result.items() if val}


def mul(left, right):
    rows = {}
    for (j, k), b in right.items():
        rows.setdefault(j, []).append((k, b))
    result = {}
    for (i, j), a in left.items():
        for k, b in rows.get(j, ()):
            result[i, k] = result.get((i, k), 0) + a * b
    return {key: val for key, val in result.items() if val}


def ad(a, b):
    return add((1, mul(a, b)), (-1, mul(b, a)))


def powers(a, b, count, operation=ad):
    result = [b]
    for _ in range(count):
        result.append(operation(a, result[-1]))
    return result


def diagonal(values):
    return {(k, k): v for k, v in enumerate(values) if v}


def ladder_test(q):
    # Raising has unit coefficients on each nonzero link. Lowering has g(j).
    # Both maps vanish on a zero link. Work beyond the end of the taper.
    cap = 2 * q + 2
    basis = list(product(range(cap + 1), repeat=2))
    ids = {state: k for k, state in enumerate(basis)}

    def g(j):
        return min(j, max(0, 2 * q - j))

    lower, raise_op, number, diff = [], [], [], []
    for x in range(2):
        down, up = {}, {}
        for k, state in enumerate(basis):
            j = state[x]
            if g(j):
                dest = list(state)
                dest[x] -= 1
                row = ids[tuple(dest)]
                down[row, k] = g(j)
                up[k, row] = 1
        lower.append(down)
        raise_op.append(up)
        number.append(diagonal(s[x] for s in basis))
        diff.append(diagonal(g(s[x] + 1) - g(s[x]) for s in basis))
        require(ad(down, up) == diff[-1], "ladder difference")
    pot = diagonal(sum(n * (n - 1) // 2 for n in s) for s in basis)
    left, right = (mul(raise_op[i], lower[1 - i]) for i in range(2))
    gen = add((1, pot), (-1, left), (-1, right))
    for x in range(2):
        field = ad(gen, lower[x])
        expected = add((-1, mul(number[x], lower[x])),
                       (1, mul(diff[x], lower[1 - x])))
        require(field == expected, "field equation")
        require(ad(gen, number[x]) == add((1 - 2*x, left), (2*x - 1, right)),
                "current sign")
        naive = add((-1, mul(number[x], lower[x])), (1, lower[1 - x]))
        require(naive != field, "false canonical commutation was accepted")
    require(max(abs(x) for x in diff[0].values()) == 1, "taper")
    hard = [j if j <= q else 0 for j in range(q + 2)]
    return max(abs(a - b) for a, b in zip(hard, hard[1:]))


def path_test():
    # Five sites, two bosons. No periodicity is needed for these local identities.
    states = list(combinations_with_replacement(range(5), 2))
    idx = {s: i for i, s in enumerate(states)}
    edges = []
    for x in range(4):
        edge = {}
        for k, s in enumerate(states):
            for src, dst in [(x, x + 1), (x + 1, x)]:
                if src in s:
                    dest = list(s)
                    dest[dest.index(src)] = dst
                    edge[idx[tuple(sorted(dest))], k] = -s.count(src)
        edges.append(edge)
    ident = diagonal([1] * len(states))
    pot = diagonal(int(a == b) for a, b in states)
    full = add((1, pot), *((1, edge) for edge in edges))
    cut = add((1, full), (-1, edges[2]))
    inside = add((1, cut), (-1, edges[0]))
    failures = []
    for omitted, graph in [(None, full), (2, cut)]:
        weights = [6, 8, 12, 8, 4]
        e = diagonal(101 + int(a == b) * weights[a] for a, b in states)
        for i, edge in enumerate(edges):
            if i != omitted:
                e = add((1, e), ((weights[i] + weights[i+1]) // 2, edge))
        energy = powers(e, ident, 6, mul)
        nested = powers(e, ad(graph, e), 5)
        for m in range(1, 7):
            lhs = ad(graph, energy[m])
            terms = [mul(nested[k], energy[m-1-k]) for k in range(m)]
            rhs = add(*((comb(m, k + 1), u) for k, u in enumerate(terms)))
            require(lhs == rhs, "energy expansion")
            if lhs != add((m, terms[0])):
                failures.append((omitted, m))
    require(len(failures) == 10, "dropping higher brackets")
    print("Energy power identities: 12 passed. Omitting higher brackets fails 10.")

    # Radius one around edge 2--3 excludes site zero. Its crossing in the cut
    # graph is 0--1. Compare n! times each coefficient in powers of i*t.
    probe = diagonal((-1)**s.count(0) for s in states)
    limit = 9
    target = powers(full, probe, limit)
    approx = powers(cut, probe, limit)
    middle = [ad(edges[0], z) for z in powers(inside, edges[2], limit)]
    bad = []
    for n in range(limit + 1):
        direct = add((1, target[n]), (-1, approx[n]))
        total, wrong = {}, {}
        # Integrate monomials of durations t-s, s-u, u, u on the simplex.
        for a in range(n - 1):
            for b in range(n - 1 - a):
                for c in range(n - 1 - a - b):
                    d = n - 2 - a - b - c
                    z = ad(middle[d], approx[b])
                    z = powers(cut, z, c)[-1]
                    z = powers(full, z, a)[-1]
                    signed = (-1)**(d + 1)
                    total = add((1, total), (signed * comb(c+d, c), z))
                    wrong = add((1, wrong), (signed, z))
        require(total == direct, "double integral")
        if wrong != direct:
            bad.append(n)
    require(bad, "wrong simplex weights")
    print("Double integral: orders 0..9 passed. Wrong shared-time weights fail at", bad)


def geometry():
    # Compare a direct descending traversal to the predicted regular-layer count.
    checked = 0
    for r in range(3, 10):
        for mask in product((0, 1), repeat=r + 2):
            marked = {i for i, bit in enumerate(mask) if bit}
            regular = {k for k in range(1, r)
                       if not ({k - 1, k, k + 1} & marked)}
            depth = r - 1
            run_total = 0
            cuts = 0
            while depth:
                while depth in regular:
                    depth -= 1
                    run_total += 1
                if depth:
                    cuts += 1
                    depth -= 1
            require(run_total == len(regular) >= r - 1 - 3 * len(marked),
                    "regular steps")
            require(cuts <= 3 * len(marked), "exterior deletions")
            checked += 1
    print("Regular-layer traversals:", checked)
    # Shrinking without an empty margin would let an extended insertion touch
    # the flat part of the new weight. Test admissible spacings separately.
    count = 0
    for n in range(1, 7):
        for mask in product((0, 1), repeat=2*n):
            if sum(mask) > n:
                continue
            radii = [4*(k+1) for k, bit in enumerate(mask) if not bit][:n]
            require(len(radii) == n and radii[-1] <= 8*n, "spare shells")
            prev = 0
            for r in radii:
                require(r - prev - 2 >= 2 and r + 2 < 12*n, "weight margin")
                prev = r
            count += 1
    print("Spare-shell selections:", count)


def insertion_test():
    # Two disjoint support sites carry a fixed total N. A unitary can move all
    # particles from the farther site to the nearer one. Use dyadic weights and
    # a positive offset to check the diagonal comparison with exact integers.
    v = 256
    particles = v**10
    scale = 2**(2*v)
    offset = 100 * (v**4 + 3)
    pot = particles * (particles - 1) // 2
    # Both sites far away, at weights 1/scale^2 and 1/scale.
    require(pot < scale, "small inside contribution")
    before = offset * scale**2 + pot
    after = offset * scale**2 + pot * scale
    require(after <= 2 * before, "separated insertion")
    # Without the separation, a site of weight one is accessible.
    overlapping = (offset + pot) * scale**2
    require(overlapping > 2 * before, "unseparated insertion should fail")
    print("Separated number-preserving swap passed. Overlap violates factor two.")


def scales():
    # Illustrations of the floor/ceiling arithmetic only. Suppress the
    # unspecified constants, including the small energy fractions.
    for exponent in [128, 192, 256, 320]:
        t = 2**exponent
        v = ceil(t**0.25 * log(t)**0.75)
        r2 = 144 * v**3
        n = t // (24*r2)
        require(1 <= n <= v and 12*n*r2 + 2 <= t, "last group")
        require(n >= t // (48*r2), "floor")
        require(n * v**7 / log(v) >= t**2 * log(t)**2 / (48*144), "budget")
        prev = v**7 / log(v)
        require(v**4 + r2**2 < prev < v**2 * r2**2, "offset control")
    print("Four scale examples passed. Old per-site offset exceeds the test budget.")


if __name__ == "__main__":
    norms = [ladder_test(q) for q in [2, 3, 5, 8]]
    require(norms == [2, 3, 5, 8], "hard cap defect")
    print("Field and density identities passed for Q=2,3,5,8.")
    print("False canonical substitution rejected. Hard cutoff defect norms:", norms)
    path_test()
    geometry()
    insertion_test()
    scales()
    print("Finite diagnostics only. No official checker or asymptotic verification.")
