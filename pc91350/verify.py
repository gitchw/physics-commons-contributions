"""Exact finite checks for PC-91350. Standard library only."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product


def require(test, label):
    if not test:
        raise AssertionError(label)


def rejected(test, label):
    try:
        require(test, label)
    except AssertionError:
        print("REJECTED:", label)
        return
    raise AssertionError("mutation passed: " + label)


def density_bound():
    """Test the implication in (4), without assuming a realizable stationary law."""
    def premise(D, t, rho):
        inv = Q(1, D)
        return 1 - 1 / t >= inv + (1 - inv) * rho / (t * (1 - rho))

    # Includes w < 0, w = 0 and w > 0. The divided premise is used at rho > 0.
    count = 0
    for D, t in ((4, Q(1)), (4, Q(4, 3)), (4, Q(2)),
                 (6, Q(7, 5)), (100, Q(103, 100))):
        w = t - Q(D, D - 1)
        bound = Q(0)
        samples = {Q(1, 100), Q(1, 3), Q(3, 8), Q(2, 5), Q(9, 10)}
        if w >= 0:
            bound = ((D - 1) * t - D) / ((D - 1) * t - 1)
            require(bound == w / (1 + w), "odds conversion")
            b = D * (t - 1)
            require(bound == (b - 1) / D - Q(1, D * (D - 1)) - w**2 / (1 + w),
                    "window expansion identity")
            if bound > 0:
                samples.update((bound / 2, bound, (1 + bound) / 2))
        for rho in samples:
            ok = premise(D, t, rho)
            require(ok == (rho / (1 - rho) <= w), "density odds")
            require(ok == (w > 0 and rho <= bound), "density endpoints")
            count += 1
    print("density implication (4):", count, "rational cases")

    # A counterexample to the algebraic inference, not a measured density.
    D, t, rho = 4, Q(2), Q(2, 5)
    m = rho - rho / t
    require(rho == t * (rho - m), "one-site balance")
    require(m == (t / D) * (rho - m + (D - 1) * (rho - m)**2 / (1 - rho)),
            "pair bound at equality")
    require(premise(D, t, rho), "denominator witness premise")
    numerator = (D - 1) * t - D
    correct = numerator / ((D - 1) * t - 1)
    wrong = numerator / ((D - 1) * t)
    require(correct == rho and wrong == Q(1, 3), "denominator witness")
    print("D=4 t=2: premise at equality, rho =", rho, "old bound =", wrong)
    rejected(rho <= wrong, "dropping -1 from the denominator in (4)")


def square(start):
    """Four unit removal marks and eight unit ordered arrows, including nulls."""
    counts = [0] * 16
    counts[start] = 1
    for _ in range(24):
        nxt = [0] * 16
        for state, weight in enumerate(counts):
            for i in range(4):
                nxt[state & ~(1 << i)] += weight
                for j in (i ^ 1, i ^ 2):
                    nxt[state | (((state >> i) & 1) << j)] += weight
        counts = nxt
    require(sum(counts) == 12**24, "lost marks")
    return [Q(x, 12**24) for x in counts]


def proposal():
    full, seed = square(15), square(1)
    p = sum(full[1::2])
    crossing = sum(w for i, w in enumerate(full) if (i & 3) == 3 or (i & 12) == 12)
    independent = 1 - (1 - p**2)**2
    require(p == 1 - seed[0], "duality")
    for name, x, digits in (("one-site", p, 44326218),
                            ("crossing", crossing, 43552588),
                            ("product", independent, 35435780)):
        require(int(x * 10**8) == digits, name)
        print(name, x)
    rejected(crossing == independent, "independent replacement of the square law")


# Simple walk killed on exiting a five-by-five square.
# The tested starting sets are one step or more from the killing boundary.
V = tuple(product(range(-2, 3), repeat=2))
eps = Q(1, 4)


def P(x, y):
    return eps if sum(abs(i - j) for i, j in zip(x, y)) == 1 else Q(0)


def inverse(rows):
    n = len(rows)
    a = [row + [Q(i == j) for j in range(n)] for i, row in enumerate(rows)]
    for j in range(n):
        # All matrices inverted here are positive definite.
        pivot = a[j][j]
        require(pivot > 0, "pivot")
        a[j] = [v / pivot for v in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                h = a[i][j]
                a[i] = [u - h * v for u, v in zip(a[i], a[j])]
    return [row[n:] for row in a]



walk = inverse([[Q(x == y) - P(x, y) for y in V] for x in V])
G = {(x, y): walk[i][j] for i, x in enumerate(V) for j, y in enumerate(V)}
gmax = max(G.values())
edge = max(G[x, y] for x in V for y in V if P(x, y))


@lru_cache(None)
def masses(A):
    # Last exit gives G_AA e = 1 for the killed walk.
    points = sorted(A)
    inv = inverse([[G[x, y] for y in points] for x in points])
    e = dict(zip(points, map(sum, inv)))
    return e, inv


def R(A):
    e, _ = masses(A)
    return sum(P(y, z) * e[y]**2 for y in A for z in A) / Q(2)


def check(A, mutate=False):
    inside = sorted(A)
    e, inv = masses(A)
    r = {x: sum(P(x, y) for y in A) for x in V}
    outside = [x for x in V if x not in A and r[x]]
    # First entrance gives k_x G_AA = G_xA.
    k = {(x, y): sum(G[x, z] * inv[i][j] for i, z in enumerate(inside))
         for x in outside for j, y in enumerate(inside)}
    h = {x: 1 - sum(k[x, y] for y in A) for x in outside}
    T = {(z, y): sum(P(z, x) * k[x, y] for x in outside) for z in A for y in A}
    W = sum(e[y]**2 for y in A)
    U = 2 * R(A)
    V2 = sum((r[y] * e[y])**2 for y in A)
    J = sum(P(y, x) * (h[x] - e[y])**2 for y in A for x in outside)
    require(all(e[y] == sum(P(y, x) * h[x] for x in outside) for y in A),
            "escape equation")
    require(sum(r[x] * h[x]**2 for x in outside) == W + U + J and V2 <= min(J, U),
            "variance split")
    require(all(T[z, y] == T[y, z] for z in A for y in A), "excursion symmetry")
    M = sum(e[z] * T[z, y] * r[y] * e[y] for z in A for y in A)
    N = Q(0)
    gain = Q(0)
    for x in outside:
        new = A | {x}
        after = masses(new)[0]
        g = G[x, x] - sum(k[x, y] * G[y, x] for y in A)
        actual = sum(after.values()) - sum(e.values())
        require(after[x] == h[x] / g and actual == h[x]**2 / g, "capacity increment")
        if mutate and 0 < h[x] < 1:
            rejected(actual == h[x] / g, "missing square in capacity increment")
            mutate = False
        require(all(after[y] == e[y] - k[x, y] * after[x] for y in A), "mass change")
        pos = (r[x] * after[x]**2 + sum(P(x, y) * after[y]**2 for y in A)) / 2
        loss = h[x] * sum(r[y] * e[y] * k[x, y] for y in A)
        require(R(new) - R(A) >= pos - loss, "addition estimate")
        gain += r[x] * pos
        N += r[x] * loss

    require(not mutate, "untested mutation")
    require(M**2 <= W * V2 and (N - M)**2 <= J * V2, "excursion comparison")
    require(gain >= eps * (W / gmax**2 + W - U) / 2 - eps * edge * W,
            "pair gains")
    I = Q(0)
    for z in A:
        pos = sum((r[y] - P(y, z)) * e[y] * e[z] * T[z, y] for y in A if y != z)
        cost = (r[z] * e[z]**2 + sum(P(y, z) * e[y]**2 for y in A)) / 2
        require(R(A - {z}) - R(A) >= pos - cost, "deletion estimate")
        I += pos
    require(I >= M - (gmax - 1) * U - (edge - eps) * W, "return correction")
    return sum(e.values())


def main():
    density_bound()
    proposal()
    patterns = {
        "singleton": [(0, 0)],
        "pair": [(0, 0), (1, 0)],
        "separated": [(-1, 0), (1, 0)],
        "elbow": [(0, 0), (1, 0), (0, -1)],
        "enclosed vacancy": [(0, 1), (0, -1), (1, 0), (-1, 0)],
        "full interior": list(product(range(-1, 2), repeat=2)),
    }
    for name, sites in patterns.items():
        A = frozenset(sites)
        print(name, "capacity", check(A, name == "pair"))
        if name == "full interior":
            require(masses(A)[0][0, 0] == 0, "zero escape case")
            rejected(all(masses(A)[0].values()), "positive escape at all sites")
    print("PASS: finite exact checks only")


if __name__ == "__main__":
    main()
