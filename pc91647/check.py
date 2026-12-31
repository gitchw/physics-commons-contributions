"""Finite checks for PC-91647. Run with Python 3.10+ and no third-party packages."""
from fractions import Fraction as F
from itertools import product
from math import ceil, floor, log2


def check(condition):
    if not condition:
        raise AssertionError("finite check failed")


def conventions():
    # Incidence only. The second loop touches the first but misses the seed.
    seed = {0, 1}
    loops = [{1, 2}, {2, 3}, {4, 5}]
    direct = seed.union(*(loop for loop in loops if loop & seed))
    recursive = direct.union(*(loop for loop in loops if loop & direct))
    check(direct == {0, 1, 2} and 3 in recursive and 3 not in direct)
    # Conditional independence does not pass to outputs with a common seed.
    outcomes = list(product([0, 1], repeat=3))
    a = sum(k or u for k, u, v in outcomes)
    both = sum((k or u) and (k or v) for k, u, v in outcomes)
    check(F(both, 8) == F(5, 8) != F(a, 8) ** 2)
    # An illustrative scalar step function, with an arbitrary final value.
    jump = [2 if j < 3 else F(3, 2) for j in range(4)]
    check(all(x >= y for x, y in zip(jump, jump[1:])) and jump[-2] != jump[-1])
    print("PASS negative controls | direct vs chained | shared seed | monotone jump")


def loop_counts():
    q = 16
    count = 0
    for mask in range(1, 1 << 12):
        idx = [j + 1 for j in range(12) if mask & (1 << j)]
        k = len(idx)
        # Radius at the earliest test divided by q, in last-radius units.
        check(F(q ** (idx[-1] - idx[0]), q) >= F(q ** k, q ** 2))
        count += 1
    terms = [(4 ** k * F(q ** 6, q ** (3 * k)),
              4 ** k * F(q ** 2, q ** k)) for k in range(1, 13)]
    check(all(x / u == F(1, 1024) and y / v == F(1, 4)
              for (u, v), (x, y) in zip(terms, terms[1:])))
    # One large loop at the center passes all 12 tests.
    diameter, distance = F(1, q), F(0)
    passed = [j for j in range(1, 13)
              if distance < F(2, q ** j) and diameter >= F(1, q ** (j + 1))]
    check(len(passed) == 12 and len(passed) != 1)
    # Dropping the linear tail in (1) would lose the slower ratio.
    check(terms[-1][1] > terms[-1][0])
    # Even the improved single-path test needs a sufficiently large block count.
    check(1000 / 21 > 5 / 0.69 and 1 / 20 < 3)
    print(f"PASS loop tests | {count} nonempty patterns | ratios 1/1024 and 1/4")
    print("PASS negative controls | one loop can spoil 12 scales | slow tail matters")


def tree_geometry():
    for q in range(8, 257):
        check(F(1, 3) + F(1, q) < F(1, 2))
        check(F(1, q - 1) < F(1, 2))
        check(8 - F(2 * q, q - 1) > 5)
    # Moving the center even on a failed split can lose the half-radius test.
    check(F(3, 4) + F(1, 2) > 1)
    print("PASS branching geometry | 249 ratios | failed split keeps its center")


def returns():
    # Each coordinate is the deepest return in a time annulus, in bits.
    count = 0
    for depths in product(range(6), repeat=6):
        for a in (1, 2, 3, 4):
            covered = set(range(1, depths[0] + 1))
            for j, x in enumerate(depths[1:], start=1):
                covered.update(range(j + a, j + x + 1))
            charge = depths[0] + sum(x for x in depths[1:] if x >= a)
            check(len(covered) <= charge)
            count += 1
    # At a=4, v=4^3 satisfies the time threshold for n=1.
    # X_0=1 can witness it, yet truncating X_0 at a would charge zero.
    check(4 ** 3 >= 4 ** (4 - 1) and int(1 >= 4) == 0)
    print(f"PASS remote returns | {count} profiles | untruncated outer interval needed")


def future_minima():
    count = 0
    # Twice the information, in integer units. Include rises and falls of h.
    for increments in product((0, 1, 3, 4, 6, 10), repeat=6):
        heights = [0]
        for inc in increments:
            heights.append(heights[-1] + inc - 3)
        minima = [min(heights[j:]) for j in range(7)]
        for j, inc in enumerate(increments):
            gain = minima[j + 1] - minima[j]
            check(0 <= gain <= inc * (heights[j] == minima[j]))
        count += 1
    print(f"PASS local mass | {count} finite future-minimum profiles")


def gaps():
    # All lengths normalized to one parent cell. Test boundary ties as well.
    count = 0
    for k in range(7):
        shifts = [F((p * 2 ** k) % 3, 3) for p in range(3)]
        for i in range(97):
            t = F(i, 96)
            left, right = t - F(1, 12), t + F(1, 12)
            suitable = [s + floor(left - s) for s in shifts
                        if floor(left - s) == floor(right - s)]
            check(bool(suitable))
            for m in (5, 6, 7):
                d = F(1, 2 ** m)
                for z in (left, t - 2 * d, right - 4 * d):
                    gap_end = z + 4 * d
                    check(left <= z < gap_end <= right)
                    p = suitable[0]
                    start = p + (floor((z - p) / d) + 1) * d
                    check(z < start and start + d < gap_end)
                    count += 1
    # A single grid fails at a boundary.
    check(floor(F(-1, 12)) != floor(F(1, 12)))
    for m in range(1, 21):
        check(m - log2(2 ** m - 1) >= 2 ** (-m))
    for m in range(1, 17):
        hits = [0] * 96
        for k in range(0, 80, 2):
            for i in range(k, k + m):
                hits[i] += 1
        check(max(hits) <= m)
    print(f"PASS shifted grids | {count} gaps | entropy and overlap | single grid fails")


def exponents():
    # Keep only powers of inverse tolerance, suppressing absolute constants.
    window = 4 * 2
    holder = 1 + F(window, 2) * (1 - 2 * F(2, 5))
    gap = ceil(holder) * F(5, 2)
    levels = window + gap
    loss = levels + 1 + 1
    check((window, holder, gap, levels, loss) == (8, F(9, 5), 5, 13, 15))
    print("PASS power bookkeeping | window 8 | Holder 9/5 <= 2 | gap 5 | final 15")


if __name__ == "__main__":
    for test in (conventions, loop_counts, tree_geometry, returns,
                 future_minima, gaps, exponents):
        test()
    print("Finite checks only. The continuum proof requires expert review.")
