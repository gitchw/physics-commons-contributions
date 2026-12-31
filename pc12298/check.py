"""Small exact check of signs and regression. No asymptotic inference."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product


def require(value, label):
    if not value:
        raise AssertionError(label)


def vertex(x, y):
    return x + 8 * y


def edge(x, y, u, v):
    return tuple(sorted((vertex(x, y), vertex(u, v))))


def graph():
    weights = {}
    for y, x in product(range(8), repeat=2):
        if x < 7:
            weights[edge(x, y, x + 1, y)] = 289 if (x + y) % 2 == 0 else 256
        if y < 7:
            weights[edge(x, y, x, y + 1)] = 272
    for i, j in product((0, 4), repeat=2):
        for offset in (0, 1):
            sites = list(product(range(i + offset, i + offset + 3), (j, j + 1)))
            for (x, y), (u, v) in product(sites, repeat=2):
                if (x + y + u + v) % 2:
                    weights.setdefault(edge(x, y, u, v), 1)
    adjacency = [[] for _ in range(64)]
    for (p, q), w in weights.items():
        adjacency[p].append((q, w))
    return adjacency


def moments(horizontal_sign=1):
    # Anchor at (-1/2,-1/2), endpoint (7/2,7/2). Boundary legs
    # have net zero signed occupation for every cut used here.
    # The signed 1/4 terms cancel on every length-four leg.
    north = {edge(3, y, 4, y): (-1 if y % 2 == 0 else 1) for y in range(4)}
    east = {edge(x, 3, x, 4): horizontal_sign * (-1 if x % 2 else 1)
            for x in range(4)}
    adjacency = graph()

    @lru_cache(None)
    def solve(mask):
        if not mask:
            return 1, 0, 0, 0, 0
        p = (mask & -mask).bit_length() - 1
        rest = mask ^ (1 << p)
        total = [0] * 5
        for q, w in adjacency[p]:
            if rest & (1 << q):
                z, m, s, d, t = solve(rest ^ (1 << q))
                h = north.get((p, q), 0)
                gap = h - east.get((p, q), 0)
                data = (z, m + h*z, s + 2*h*m + h*h*z,
                        d + gap*z, t + 2*gap*d + gap*gap*z)
                for i, item in enumerate(data):
                    total[i] += w * item
        return tuple(total)

    results = []
    for bottom, right in product((0, 1), repeat=2):
        mask = (1 << 64) - 1
        if bottom:
            mask ^= (1 << vertex(2, 0)) | (1 << vertex(3, 0))
        if right:
            mask ^= (1 << vertex(7, 4)) | (1 << vertex(7, 5))
        z, m, s, _, t = solve(mask)
        require(z > 0, "cut has no completion")
        results.append((Q(m, z), Q(s, z), Q(t, z)))
    solve.cache_clear()
    return results


def main():
    correct = moments()
    require(all(t == 0 for _, _, t in correct), "path dependence")
    bad = moments(-1)
    require(any(t > 0 for _, _, t in bad), "sign error not detected")
    # Uniform independent cut bits. Their centered occupations span
    # exactly the two first-order Walsh functions.
    mu = [v[0] for v in correct]
    second = sum(v[1] for v in correct) / 4
    constant, right, bottom, joint = [
        sum(x*y for x, y in zip(mu, signs)) / 4
        for signs in ((1, 1, 1, 1), (1, -1, 1, -1),
                      (1, 1, -1, -1), (1, -1, -1, 1))]
    linear = second - constant**2 - right**2 - bottom**2
    conditional = second - sum(x*x for x in mu) / 4
    require(conditional > 0 and linear == conditional + joint**2, "variance split")
    require(linear != conditional, "example fails to separate predictors")
    print("PASS  four feasible cuts, identical corridor increments on both paths")
    print("PASS  reversed final east-leg sign rejected")
    print("PASS  best linear error = average fixed-cut variance + interaction squared")
    print("PASS  equality without the interaction rejected")
    print("Mixed coefficient of the conditional mean (exact):", joint)
    print("Finite algebra check only. The four cuts have an artificial uniform law.")


if __name__ == "__main__":
    main()
