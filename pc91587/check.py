"""Exact finite checks of selected identities in proof.md. Run with python -B check.py."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def reject(false_identity, name):
    require(not false_identity, "missed mutation " + name)
    print("REJECTED  " + name)


def counts():
    for n in range(4, 19):
        m = n - 2
        pairs = list(map(set, combinations(range(n), 2)))
        for e in pairs:
            require(sum(len(e & f) == 1 for f in pairs) == 2 * m, "overlap")
            require(sum(not e & f for f in pairs) == comb(m, 2), "disjoint")
        # Dilation with mu = 9. Two charges, an N-vector measure and a denominator.
        require(F(9**n, 9 ** (m + 1) * 9) == 1, "dilation")
    # Strip powers of pi. The entries multiply the LW form by 2 pi^2.
    require(2 * F(1, 4) == F(1, 2), "diagonal")
    require(2 * F(1, 4) * 2 == 1, "off-diagonal")
    require(F(4, 2) * F(1, 2) * 4 * 2 == 8, "slope in units pi / a_*")
    print("PASS      collision counts N=4..18, scaling and coefficient arithmetic")
    reject(2 * F(1, 4) == 1, "omit the free-resolvent factor two")


def conditional():
    # Four phases on Z/4Z. Conditional means and covariances use integer pairs.
    phase = [(1, 0), (0, 1), (-1, 0), (0, -1)]

    def dot(a, b):
        return a[0] * b[0] + a[1] * b[1]

    lost_variance = False
    cases = 0
    for n in range(2, 7):
        r = n // 2
        for model in range(3):
            for k in (1, 2, 3):
                acc = defaultdict(lambda: [0, 0, 0])
                total = pair = 0
                for xs in product(range(4), repeat=n):
                    if model == 0:
                        w = int(len(set(xs)) == 1)
                    elif model == 1:
                        w = 1 + (4**n // 16) * int(len(set(xs)) == 1)
                    else:
                        w = 1 + sum(a != b for a, b in combinations(xs, 2))
                    if not w:
                        continue
                    zs = tuple(phase[k * x % 4] for x in xs)
                    total += w
                    pair += w * dot(zs[0], zs[1])
                    cell = acc[xs[:r]]
                    cell[0] += w
                    cell[1] += w * zs[r][0]
                    cell[2] += w * zs[r][1]
                c = F(pair, total)
                second = cross = empirical = imag = F(0)
                for observed, (mass, re, im) in acc.items():
                    ys = tuple(phase[k * x % 4] for x in observed)
                    v = tuple(F(sum(col), r) for col in zip(*ys))
                    f = (F(re, mass), F(im, mass))
                    prob = F(mass, total)
                    second += prob * dot(f, f)
                    cross += prob * dot(f, v)
                    imag += prob * (f[1] * v[0] - f[0] * v[1])
                    empirical += prob * dot(v, v)
                require((cross, imag) == (c, 0), "conditional cross term")
                require(empirical == (1 + (r - 1) * c) / r, "empirical variance")
                require(c * c <= second * empirical, "conditional Cauchy")
                require(c <= second or r * (c - second) ** 2 <= second, "bound (5)")
                lost_variance |= c > second
                cases += 1
    print(f"PASS      {cases} exchangeable laws and frequencies on four sites")
    reject(not lost_variance, "drop the finite-sample error from (5)")


def norm2(x):
    return sum(i * i for i in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def heat():
    # Counting measure on finitely many Fourier modes, with the trace factor
    # 1/(2 pi) stripped. All momentum sums are in Z^2 without wraparound.
    modes = [(0, 0), (1, 0), (-1, 0), (0, 2), (0, -2)]
    groups = defaultdict(list)
    for x, y in product(modes, repeat=2):
        groups[add(x, y)].append((x, y))
    m = 4

    def amplitude(q, p):
        return 1 + norm2(q) + sum(norm2(x) ** 2 for x in p)

    raw = swapped = trace = bulk = single = mixed = derivative = F(0)
    terms = 0
    for rest in product(modes, repeat=m - 2):
        s = 1 + sum(map(norm2, rest))
        for q, Q in product(groups, repeat=2):
            B0 = s + F(norm2(q), 2)
            B = 1 + F(norm2(q), 2) + (m - 2) * norm2(rest[-1])
            for pair in groups[Q]:
                a = sum(map(norm2, pair))
                f = amplitude(q, pair + rest)
                for other in groups[q]:
                    b = sum(map(norm2, other))
                    prod = f * amplitude(Q, other + rest)
                    raw += F(prod, s + a + b)
                    swapped += prod / (s + F(a + b, 2) + F(norm2(q) + norm2(Q), 4))
                for other in groups[Q]:
                    b = sum(map(norm2, other))
                    prod = f * amplitude(q, other + rest)
                    rate = B0 + F(a + b, 2)
                    trace += prod / rate
                    bulk += prod * B0 / rate**2
                    single += prod * B / rate**2
                    mixed += prod * b / rate**2
                    derivative += 2 * prod * a * b / rate**3
                    terms += 1
    require(raw <= swapped <= trace, "relaxed denominator and swap (8)")
    require(trace == bulk + mixed, "time derivative (10)")
    require(bulk == single, "spectator replacement")
    require(mixed**2 <= trace * derivative, "time Cauchy")
    print(f"PASS      {terms} trace terms, heat reduction, derivative and spectator swap")
    reject(trace == bulk + 2 * mixed, "double the pair derivative in (10)")

def gaussians():
    # Integrate exp(-a |p|^2) in the plane in units of pi, removing exp(-t).
    # The trace square is in units 1/pi. The original S2 integrand is in units pi.
    cases = 0
    for m in (3, 4, 13, 100):
        for t in (F(0), F(1, m), F(1), F(5)):
            h = (1 + t)
            normal = F(1, 2)
            centers_and_rest = (2 / h)**2 * (1 / h)**(m - 2)
            trace = normal * centers_and_rest / (2 * h)**2
            raw = normal * centers_and_rest / (1 + 2 * t)**2
            require(trace == 1 / (2 * h**(m + 2)), "Gaussian trace constant")
            require(raw / (4 * trace) == (h / (1 + 2 * t))**2, "Gaussian (8)")
            spectator = 1 + (m - 1) / h
            pair = (2 / h) / 2 + 2 / h
            require(t * (spectator + pair) == t * (1 + (m + 2) / h),
                    "Gaussian derivative (10)")
            cases += 1
    print(f"PASS      {cases} rational Gaussian normalization and derivative checks")


def weights():
    cases = 0
    for m in (3, 4, 9, 32):
        for p in ([0] * m, [1] * m, [10**10] + [1] * (m - 1),
                  [2**j for j in range(m)]):
            # The entries of p are squared lengths.
            K = 1 + sum(p)
            Bsum = sum(1 + (m - 2) * x for x in p)
            require(Bsum <= m * K, "averaged multiplier (11)")
            w1 = sum(x * y for x, y in combinations(p, 2))
            w2 = sum(x + y for x, y in combinations(p, 2))
            require(2 * w1 <= K**2 and w2 <= (m - 1) * K, "averages (14)")
            cases += 1
        for x, y in product((0, F(1, m), 1, m, 10**6), repeat=2):
            small, large = sorted((x, y))
            w = x * y + F(x + y, m)
            require(w >= large * (small + F(1, m)), "weight lower bound (13)")
            require((x + y)**2 <= 4 * large**2, "numerator bound (13)")
    print(f"PASS      {cases} energy configurations and 100 rescaled weight pairs")
    reject(0 * 1 >= F(1, m), "delete the small-momentum regularizer in (13)")


if __name__ == "__main__":
    counts()
    conditional()
    heat()
    gaussians()
    weights()
    print("PASS      local algebra checks only, no continuum or official verdict")
