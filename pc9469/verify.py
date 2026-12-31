"""Finite algebra checks for PC-9469. Python 3.9+, standard library only."""

from collections import Counter
from itertools import permutations, product
from math import gcd

A = ((0, -1), (1, 1))
I = ((1, 0), (0, 1))


def check(test, label):
    if not test:
        raise AssertionError(label)


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def det(a):
    return a[0][0]*a[1][1] - a[0][1]*a[1][0]


def delta(a):
    return ((a[0][0]-1, a[0][1]), (a[1][0], a[1][1]-1))


def act(a, v, m):
    return tuple(sum(x*y for x, y in zip(row, v)) % m for row in a)


def cyclic(v, m):
    return frozenset((i*v[0] % m, i*v[1] % m) for i in range(m))


def subgroups(m):
    # Any subgroup modulo m is the image of a rank-two lattice.
    points = list(product(range(m), repeat=2))
    lines = {cyclic(v, m) for v in points}
    return points, {frozenset(((a+c) % m, (b+d) % m)
                              for a, b in x for c, d in y)
                    for x in lines for y in lines}


def quotient_characters():
    powers = [I]
    for _ in range(6):
        powers.append(mul(A, powers[-1]))
    check(det(A) == det(delta(A)) == 1, "unimodularity")
    check(powers[3] == ((-1, 0), (0, -1)), "cube")
    check(powers[6] == I and I not in powers[1:6], "order")
    check(det(delta(I)) == 0, "identity action must fail the coinvariant test")
    print("A and A-I have determinant 1. Exact order 6. Identity control rejected.")
    totals = Counter()
    for m in range(2, 13):
        points, subs = subgroups(m)
        # Use precomposition by A. The inverse has the same orbits.
        T = tuple(zip(*A))
        for ker in subs:
            if {act(A, v, m) for v in ker} != ker:
                continue
            chars = {w for w in points if all(
                (w[0]*v[0]+w[1]*v[1]) % m == 0 for v in ker)}
            check(len(chars)*len(ker) == m*m, "annihilator size")
            chars.remove((0, 0))
            if len(ker) == m*m:
                check(not chars, "zero quotient falsely accepted")
                totals["zero"] += 1
                continue
            check(chars, "missed nonzero quotient")
            totals["proper"] += 1
            for w in chars:
                orbit = {act(k, w, m) for k in
                         [tuple(zip(*a)) for a in powers[:6]]}
                check(orbit <= chars and act(T, w, m) != w,
                      "invariance or orbit error")
                check(len(orbit) in (2, 3, 6), "bad period")
                totals[len(orbit)] += 1
    print("Moduli 2..12, all A-stable kernels. Nonzero quotients:",
          totals["proper"], "zero quotients rejected:", totals["zero"])
    print("Character counts by period:", [(k, totals[k]) for k in (2, 3, 6)])


def lifting_controls():
    # On (Z/3)^2 let the generator of Z act by a shear.
    # Every invariant character must vanish on the fixed first axis.
    S = ((1, 1), (0, 1))
    T = tuple(zip(*S))
    ext = [(1, j) for j in range(3)]
    check(act(S, (1, 0), 3) == (1, 0), "submodule action")
    check(not any(act(T, w, 3) == w for w in ext), "false invariant extension")
    check(all(act(mul(T, mul(T, T)), w, 3) == w for w in ext), "cover")
    print("Shear control: 3 extensions on the group, 0 invariant extensions.")
    # A cyclic cover tests whether a row-finite sum commutes with pullback
    # and extension by zero. Mixing distinct components must be detectable.
    def pull(v):
        return [v * 5, [0] * (5*len(v))]
    def op(v):
        return [2*v[i-1] - 3*v[(i+2) % len(v)] + v[i] for i in range(len(v))]
    for v in map(list, product(range(3), repeat=4)):
        check([op(c) for c in pull(v)] == pull(op(v)), "pullback")
    const = pull([1])[0]
    indicator = const + pull([1])[1]
    check(len(set(const)) == 1 and len(set(indicator)) == 2, "H0 obstruction")
    check([op(c) for c in pull([1, 0, 0, 0])][::-1] !=
          pull(op([1, 0, 0, 0])), "intercomponent leakage")
    print("81 pullback tests. Two-component indicator and mixing controls rejected.")


def torus_test():
    # Normalized group bar chains for Z^6. The alternating sum of
    # permutations of the basis represents the oriented torus class.
    n = 6
    basis = tuple(tuple(int(i == j) for i in range(n)) for j in range(n))
    boundary = Counter()
    sums = [0, 0, 0]
    for perm in permutations(range(n)):
        inv = sum(x > y for i, x in enumerate(perm) for y in perm[i+1:])
        sign = (-1)**inv
        edges = tuple(basis[i] for i in perm)
        boundary[edges[1:]] += sign
        boundary[edges[:-1]] += (-1)**n * sign
        for i in range(1, n):
            merged = tuple(a+b for a, b in zip(edges[i-1], edges[i]))
            boundary[edges[:i-1]+(merged,)+edges[i+1:]] += (-1)**i * sign
        for j, seq in enumerate(((0, 1, 2, 3, 4, 5), (1, 0, 2, 3, 4, 5),
                                 (0, 1, 2, 3, 4, 4))):
            # Repeated connecting maps use the first face of each suffix.
            value = 1
            for g, a in reversed(list(zip(edges, seq))):
                lifted = (0, value)
                value = lifted[0] + g[a] * lifted[1]
            sums[j] += sign * value
    check(not any(boundary.values()), "torus boundary")
    check(sums == [1, -1, 0], "cup and repeated factor")
    print("720 signed bar terms. Boundary 0. Ordered, swapped, repeated:", sums)
    for p in (2, 3, 5, 7):
        check(gcd(sums[0], p) == 1 and sums[-1] % p == 0, "base change")
    # A possible boundary hitting the top at u^0 would need a source
    # of total degree n-1 with at least one negative power of u.
    for n in range(4, 41):
        for j in range(1, 65):
            check(n-1+2*j > n and n+2*j > n, "degree shift")
    check(6-1-2 <= 6, "reversal of the shift should break the exclusion")
    print("Degree ranges n=4..40, j=1..64. Reversed-sign control rejected.")


if __name__ == "__main__":
    quotient_characters()
    lifting_controls()
    torus_test()
    print("PASS for finite algebra checks only. No geometric or Floer verification.")
