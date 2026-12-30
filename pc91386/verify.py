"""Exact checks of finite identities in proof.md, not an asymptotic verifier."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def enumerate_component(m, absent):
    """Use integer graph weights before normalization. The root has label zero."""
    pairs = list(combinations(range(m), 2))
    total = absent.denominator ** len(pairs)
    missing, present = absent.numerator, absent.denominator - absent.numerator
    sizes, trees = Counter(), Counter()
    for mask in range(1 << len(pairs)):
        graph = [set() for _ in range(m)]
        weight = 1
        for i, (a, b) in enumerate(pairs):
            if mask & (1 << i):
                graph[a].add(b)
                graph[b].add(a)
                weight *= present
            else:
                weight *= missing
        seen, todo = {0}, [0]
        while todo:
            for b in graph[todo.pop()]:
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
        k = len(seen)
        sizes[k] += weight
        if sum(len(graph[a]) for a in seen) == 2 * (k - 1):
            trees[k] += weight
    require(sum(sizes.values()) == total, "probability mass")
    # Suppress the common rho/N factor in every generator.
    return ({k: m * F(w, total) for k, w in sizes.items()},
            {k: F(w, total) for k, w in trees.items()})


def check_rates(rates, absent, wrong_sign=False):
    for j in range(1, len(rates)):
        require(sum(rates[j].values()) == j, "strike rate")
        for k in range(1, j + 1):
            factor = absent ** (k if wrong_sign else -k)
            require(rates[j - 1].get(k, 0) ==
                    F(j - k, j) * factor * rates[j][k], "adjacent ratio")


def check_trees(trees, absent, omit_internal=False):
    for m in range(1, len(trees)):
        for k in range(1, m + 1):
            forbidden = k * (m - k)
            if not omit_internal:
                forbidden += (k - 1) * (k - 2) // 2
            count = comb(m - 1, k - 1) * (1 if k == 1 else k ** (k - 2))
            require(trees[m][k] == count * (1 - absent) ** (k - 1)
                    * absent ** forbidden, "tree probability")


def check_forward(rates, fault=None):
    """Check each source column, including reference arrivals below zero."""
    n = len(rates) - 1
    for reference in rates:
        for j, actual in enumerate(rates):
            expected = Counter({j: -sum(actual.values())})
            for k, rate in actual.items():
                expected[j - k] += rate

            result = Counter()
            for k in range(1, n + 1):
                base = reference.get(k, 0)
                error = actual.get(k, 0) - base
                result[j - k] += base
                result[j] -= base
                if fault != "clip" or j >= k:
                    result[j + k if fault == "reverse" else j - k] += error
                if fault != "diagonal":
                    result[j] -= error
            require(sum(result.values()) == 0, "forward mass")
            require(all(result[i] == expected[i] for i in set(result) | set(expected)),
                    "reference plus correction")


def must_reject(label, test, *args):
    try:
        test(*args)
    except AssertionError:
        print("REJECTED", label)
    else:
        raise AssertionError("mutation escaped: " + label)


def main():
    for absent in (F(2, 3), F(3, 4)):
        rates, trees = [{}], [{}]
        for m in range(1, 6):
            row, tree = enumerate_component(m, absent)
            rates.append(row)
            trees.append(tree)
        check_rates(rates, absent)
        check_trees(trees, absent)
        check_forward(rates)
        print("PASS", "edge absence", absent, "populations 0..5, all reference columns")
    must_reject("wrong exponential sign in (16)", check_rates, rates, absent, True)
    must_reject("omitted forbidden internal edges", check_trees, trees, absent, True)
    must_reject("reversed arrival shift", check_forward, rates, "reverse")
    must_reject("lost cancellation below zero", check_forward, rates, "clip")
    must_reject("missing diagonal correction", check_forward, rates, "diagonal")
    print("PASS finite identities only")


if __name__ == "__main__":
    main()
