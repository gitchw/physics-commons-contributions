"""Exact local identity checks for PC-91348. Run with python -B verify.py.

The proof is analytical. This file does not test any asymptotic estimate.
"""
from collections import Counter
from itertools import product
from math import comb


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def rotated_complement(x):
    return tuple(1 - t for t in reversed(x))


def generator(x, right, left):
    """Off-diagonal entries in integer rate units, indexed by destination."""
    out = Counter()
    for i, bit in enumerate(x):
        if bit:
            for step, weight in ((1, right), (-1, left)):
                j = (i + step) % len(x)
                if not x[j]:
                    y = list(x)
                    y[i], y[j] = 0, 1
                    out[tuple(y)] += weight
    return out


def interval_identity(x, omit_boundary=False):
    # Multiply (19) by b.
    b, h = len(x), sum(x)
    pairs = sum(i * j for i, j in zip(x, x[1:]))
    lhs = b * pairs - h * h
    if not omit_boundary:
        lhs += (b - h) * x[-1] + h * x[0]
    rhs = sum((x[i] - x[i + 1]) * (b * sum(x[:i]) - i * h)
              for i in range(b - 1))
    require(lhs == rhs, "interval boundary or sign")


def rate_checks(x, reverse_complement=True, use_wrong_current=False):
    n, k = len(x), sum(x)
    adj = sum(x[i - 1] * x[i] for i in range(n))
    right, left = generator(x, 1, 0), generator(x, 0, 1)
    clockwise = sum(right.values())
    counter = sum(left.values())
    require(clockwise == counter == k - adj, "rate identity")
    require(all(sum(y) == k for y in right.keys() | left.keys()), "mass")
    change = rotated_complement if reverse_complement else (
        lambda y: tuple(1 - i for i in y))
    for r, l in ((3, 1), (5, 4)):
        p = generator(x, r, l)
        require(Counter({change(y): count for y, count in p.items()})
                == generator(change(x), r, l), "particle-hole conjugacy")
        for y in p:
            require(p[y] == generator(y, l, r)[x], "time reversal")
            require(p[y] == (r - l) * right[y] + l * (right[y] + left[y]),
                    "drift matching")
        drift = r * clockwise - l * counter
        require(drift == (r + l if use_wrong_current else r - l) * (k - adj),
                "net height drift")
    return adj


def gaps(x, mark):
    n = len(x)
    sites = sorted((mark - i) % n for i, bit in enumerate(x) if bit)
    return tuple(y - z - 1 for z, y in zip(sites, sites[1:] + [n]))


def move(y, i, j):
    v = list(y)
    v[i] -= 1
    v[j] += 1
    return tuple(v)


def cycles(k, n, states, drop_parallel=False):
    direct, decomposed = Counter(), Counter()
    for y in states:
        for i, count in enumerate(y):
            if count:
                direct[y, move(y, i, (i + 1) % k)] += 3
                direct[y, move(y, i, (i - 1) % k)] += 1
    bases = set()
    for y in states:
        for i, count in enumerate(y):
            if count:
                z = list(y)
                z[i] -= 1
                bases.add(tuple(z))
    require(len(bases) == comb(n - 1 + k - 1, k - 1), "cycle bases")
    for z in bases:
        ring = [tuple(x + (i == j) for j, x in enumerate(z)) for i in range(k)]
        for i in range(k):
            decomposed[ring[i], ring[(i + 1) % k]] += 3
            if not (k == 2 and drop_parallel):
                decomposed[ring[i], ring[(i - 1) % k]] += 1
    require(direct == decomposed, "parallel transfers")


def reject(label, check, *args, **kwargs):
    try:
        check(*args, **kwargs)
    except AssertionError as exc:
        require(str(exc) == label, "wrong negative test failure")
        print("REJECT", label)
        return
    raise AssertionError("negative control passed")


def main():
    words = sectors = marked = 0
    for n in range(3, 9):
        flux = Counter()
        dist = {k: Counter() for k in range(1, n)}
        for x in product((0, 1), repeat=n):
            words += 1
            interval_identity(x)
            k = sum(x)
            flux[k] += rate_checks(x)
            if 0 < k < n:
                for i, bit in enumerate(x):
                    if bit:
                        dist[k][gaps(x, i)] += 1
                        marked += 1
        for k, counts in dist.items():
            sectors += 1
            require(flux[k] * (n - 1) == comb(n, k) * k * (k - 1),
                    "stationary pair mean")
            require(len(counts) == comb(n - 1, k - 1)
                    and set(counts.values()) == {n}, "marked compositions")
            require(all(sum(y) == n-k for y in counts), "holes")
            total = sum(counts.values())
            active = sum(w for y, w in counts.items() if y[0] > 0)
            require(active * (n - 1) == total * (n - k), "marked speed")
            if k > 1:
                cycles(k, n - k, counts)
    print("PASS words", words, "nontrivial sectors", sectors, "marks", marked)
    reject("interval boundary or sign", interval_identity, (1, 0, 1),
           omit_boundary=True)
    reject("particle-hole conjugacy", rate_checks, (1, 0, 0),
           reverse_complement=False)
    reject("net height drift", rate_checks, (1, 0, 1, 0), use_wrong_current=True)
    reject("parallel transfers", cycles, 2, 1, [(1, 0), (0, 1)],
           drop_parallel=True)
    print("PASS local identities and four negative controls only")


if __name__ == "__main__":
    main()
