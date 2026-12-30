"""Small exact regression checks for examples in the PC-91384 argument."""

from fractions import Fraction as F
from itertools import combinations, product


def check(ok, detail):
    if not ok:
        raise AssertionError(detail)


def valid_tags(parts, tags):
    return all(len(tags & b & c) <= 1
               for p, q in combinations(parts, 2)
               for b in p for c in q if b != c)


def min_cover(parts, tags):
    blocks = [b for part in parts for b in part]
    return next(n for n in range(1, len(blocks) + 1)
                if any(tags <= set().union(*cs)
                       for cs in combinations(blocks, n)))


def test_covers():
    pair = [[{1, 2}, {3}], [{1}, {2, 3}], [{1, 3}, {2}]]
    sites = {1, 2, 3}
    check(valid_tags(pair, sites) and min_cover(pair, sites) == 2, "pairs")
    p = [[{1, 2, 3}, {4, 5}], [{1, 2}, {3, 4, 5}]]
    tags = {1, 3, 4}
    check(valid_tags(p, tags) and min_cover(p, tags) == 2, "two triples")
    check(not valid_tags(p, set(range(1, 6))), "overlapping pairs slip through")
    sites = {1, 2, 3, 4}
    triples = [[sites - {i}, {i}] for i in sites]
    check(all(not valid_tags(triples, set(pair))
              for pair in combinations(sites, 2)), "expected tag obstruction")
    print("Covers: pairs 2, two partitions on five sites 2.")
    print("Negative: no two tags pass (2) for all four triple partitions.")


def test_rounding():
    # 12|3 then 1|23. Each site has angle 0, 1/2, 1 in normalized units.
    # The exact one-site overlap is 1/sqrt(2), the pair overlap is 1/2.
    halves = [[{1, 2}, {3}], [{1}, {2, 3}]]
    blocks = [b for layer in halves for b in layer]
    tau = F(1, 2)
    u = F(1, 2)
    check(2 * u**2 / tau == 1, "normalizer")
    choices = [[e for e, b in enumerate(blocks) if i in b] for i in (1, 2, 3)]
    counts = [len(set(c)) for c in product(*choices)]
    check(len(counts) == 8 and min(counts) == 2, "rounding support")
    expected = F(sum(counts), len(counts))
    costs = [(F(2, 3) if len(b) == 2 else u)**2 / tau for b in blocks]
    hits = [1 - (1 - u**2 / tau)**len(b) for b in blocks]
    check(all(h <= c for h, c in zip(hits, costs)), "per-run estimate")
    check(expected == sum(hits) == F(5, 2) and sum(costs) == F(25, 9),
          "expected cost")
    print(f"Two-step example: {len(counts)} choices, minimum {min(counts)}, "
          f"expectation {expected}, normalized energy {sum(costs)}.")


def test_transfer():
    # A product pair 00 moves to (00+11)/sqrt(2), carried across a switch.
    # Each normalized single angle and the normalized pair angle are 1/2.
    d2 = F(1, 2)**2
    wrong = 1 - (1 - d2)**2
    check(d2 < wrong, "expected failure without product marginals")
    print(f"Negative: correlated transfer gives {d2} < naive {wrong}.")


def test_constants():
    # Test a conservative envelope. E bounds epsilon_* from above.
    # The second cap separately gives M <= b/(64 alpha sqrt(m)).
    for n, k in [(3, 2), (4, 3), (5, 3), (7, 3), (99, 50),
                 (1025, 1024), (1000001, 2)]:
        q, r = divmod(n, k)
        m = q + 1
        d = q*k*k + r*r
        rho = 1 - F(r*n, d)
        a = rho / (16*k)
        b = a / (2*k)
        e = b*b / 32
        check(0 < r < k and m*d - n*n == q*(k-r)**2, "integer deficit")
        check(0 < rho < 1 and (n+e)**2 < m*d, "gap and upper bound")
        check(F(1, k) <= F(n, d) and (n+e)/d <= 1, "lambda")
        check(2*e <= (b/4)**2 and b/4 + 2*e < b, "interior")
        check(a/k == 2*b and 4*k*e < 1-2*a, "good times")
        check(1-rho + e + 2*k*a + 4*k*k*e + b < 1, "contradiction")
    check(F(3, 4) / 24 == F(1, 32) > F(4, 256), "crossing length")
    print("Gap arithmetic: seven nondivisible cases and crossing constants.")


if __name__ == "__main__":
    test_covers()
    test_rounding()
    test_transfer()
    test_constants()
    print("PASS (examples only, no official checker)")
