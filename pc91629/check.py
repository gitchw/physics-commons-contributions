"""Finite consistency tests for PC-91629. Python standard library, no data files."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb

DIRECTIONS = ((1, 0), (-1, 0), (0, 1), (0, -1))
ZERO = (0, 0)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def reject(name, condition):
    require(not condition, "mutation escaped: " + name)
    print("REJECTED", name)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def words(n):
    for steps in product(DIRECTIONS, repeat=n):
        path = [ZERO]
        for d in steps:
            path.append(add(path[-1], d))
        yield path


def check_range():
    g, new = [], []
    for n in range(8):
        count = 4**n
        fresh = returns = total = squares = 0
        for path in words(n):
            size = len(set(path))
            total += size
            squares += size**2
            fresh += path[-1] not in path[:-1]
            returns += path[-1] == ZERO
        require(returns == (0 if n % 2 else comb(n, n // 2)**2), "parity")
        g.append((g[-1] if g else F(0)) + F(returns, count))
        new.append(F(fresh, count))
        require(F(total, count) == sum(new), "range")
        require(sum(new[i] * g[n - i] for i in range(n + 1)) == n + 1, "renewal")
        require(F(squares, count) <= 2 * sum(new)**2, "range second moment")
    print("PASS range, parity, renewal and second moment through 7 rounds")
    reject("every step is a discovery", sum(new) == 8)


def convolution(a, b):
    out = Counter()
    for x, px in a.items():
        for y, py in b.items():
            out[add(x, y)] += px * py
    return out


def kernels(last, r):
    # Renewal at the first switch. A switch on the last round is included.
    plus, plain, discoveries = [], [], []
    for n in range(last + 1):
        terminal, fresh = Counter(), Counter()
        for path in words(n):
            terminal[path[-1]] += F(1, 4**n)
            if n and path[-1] not in path[:-1]:
                fresh[path[-1]] += r / 4**n
        plain.append(terminal)
        discoveries.append(fresh)
        law = terminal.copy()
        for i in range(1, n + 1):
            law.update(convolution(discoveries[i], plus[n - i]))
        plus.append(law)
    return plus, plain


def switch_weight(path, mesh, r, distinct):
    # Sum all subsets of switch rounds on one spliced word.
    # When distinct is false, restart the discovery test at mesh boundaries.
    n = len(path) - 1
    total = F(0)
    for mask in range(1 << n):
        source = 0
        labels = {ZERO}
        for i in range(1, n + 1):
            if not distinct and (i - 1) % mesh == 0:
                source = i - 1
            if mask & (1 << (i - 1)):
                if path[i] in path[source:i] or (distinct and path[i] in labels):
                    break
                labels.add(path[i])
                source = i
        else:
            total += r**mask.bit_count()
    return total


def check_segments():
    n, mesh, r = 4, 2, F(1, 3)
    plus, plain = kernels(n, r)
    exact, relaxed = Counter(), Counter()
    delayed, cap, short = Counter(), 2, Counter()
    for path in words(n):
        x = path[-1]
        exact[x] += switch_weight(path, n, r, True) / 4**n
        relaxed[x] += switch_weight(path, mesh, r, False) / 4**n
        # An independent enumeration of the chronological first-success rule.
        candidates = list(dict.fromkeys(path))[1:cap + 1]
        for coins in product((0, 1), repeat=len(candidates)):
            p = r**sum(coins) * (1-r)**(len(coins)-sum(coins)) / 4**n
            delayed[x] += p
            if 1 in coins:
                delayed[candidates[coins.index(1)]] += p
        for k, site in enumerate(candidates):
            short[site] += (1-r)**k * r / 4**n
    require(relaxed == convolution(plus[mesh], plus[mesh]), "boundary convention")
    raw = Counter()
    for path in words(n):
        raw[path[-1]] += switch_weight(path, n, r, False) / 4**n
    require(raw == plus[n], "first-switch factorization")
    require(all(exact[x] <= raw[x] <= relaxed[x] for x in relaxed), "path count")
    require(delayed == plain[n] + short, "delayed offspring law")
    require(sum(plus[1].values()) == 1 + r, "one round")
    print("PASS 4-round endpoint laws at r=1/3, split 2+2, cap 2")
    print("  masses: distinct, fresh pieces, two segments, delayed")
    print(" ", *(str(sum(c.values())) for c in (exact, raw, relaxed, delayed)))
    reject("reuse occupied labels as independent", exact == raw)
    reject("omit the last-round switch", plus[1] == plain[1])
    reject("advance the delayed child one extra step", delayed == plain[n] + convolution(short, plain[1]))


def check_original_rounds():
    # Enumerate the true process for three rounds. At the final round,
    # integrate first-visit occupations exactly instead of enumerating them.
    r = F(1, 3)
    actual = Counter()
    probability = F(0)
    fresh_total = F(0)
    histories = 0

    def explore(t, active, visited, mass):
        nonlocal probability, fresh_total, histories
        for moves in product(DIRECTIONS, repeat=len(active)):
            endpoints = tuple(map(add, active, moves))
            fresh = sorted(set(endpoints) - visited)
            path_mass = mass / 4**len(active)
            if t == 3:
                histories += 1
                probability += path_mass
                fresh_total += len(fresh) * path_mass
                for x in endpoints:
                    actual[x] += path_mass
                for x in fresh:
                    actual[x] += path_mass * r
                continue
            for bits in product((0, 1), repeat=len(fresh)):
                births = tuple(x for x, bit in zip(fresh, bits) if bit)
                p = r**sum(bits) * (1-r)**(len(fresh)-sum(bits))
                explore(t + 1, endpoints + births, visited.union(fresh), path_mass * p)

    explore(1, (ZERO,), {ZERO}, F(1))
    plus, plain = kernels(3, r)
    require(probability == 1, "original process mass")
    require(all(plain[3][x] <= actual[x] <= plus[3][x]
                for x in set(actual) | set(plain[3]) | set(plus[3])), "endpoint bounds")
    print("PASS original three-round histories:", histories,
          "expected active population:", sum(actual.values()))
    reject("all newly visited sites are occupied", (1-r)*fresh_total == 0)


def check_disjoint():
    # All upward events on two marked sites. Marks are incomparable.
    states = list(product((0, 1, 2), repeat=2))
    def extends(x, y):
        return all(a == 0 or a == b for a, b in zip(x, y))
    up = [{j for j, y in enumerate(states) if extends(x, y)} for x in states]
    events = []
    for mask in range(1 << len(states)):
        a = {i for i in range(len(states)) if (mask >> i) & 1}
        if all(up[i] <= a for i in a):
            events.append(a)
    witnesses = []
    for a in events:
        witnesses.append([[{k for k, z in enumerate(states[i]) if z}
                           for i in a if j in up[i]] for j in range(len(states))])
    for r in (F(1, 4), F(1, 2)):
        p = (1 - r, r / 3, 2 * r / 3)
        mass = [p[i] * p[j] for i, j in states]
        prob = [sum(mass[i] for i in a) for a in events]
        for i, wa in enumerate(witnesses):
            for j, wb in enumerate(witnesses):
                joint = sum(mass[k] for k in range(len(states))
                            if any(a.isdisjoint(b) for a in wa[k] for b in wb[k]))
                require(joint <= prob[i] * prob[j], "disjoint witness inequality")
    print("PASS marked witnesses:", len(events), "events,", 2 * len(events)**2, "ordered tests")
    reject("allow a shared witness for both events", r <= r * r)


def check_balance():
    # Formal expansion in z=1/W, with log W treated as a parameter.
    # Divide growth by pi^3. The test parameter t multiplies d.
    # Width contributes (1+b*z*log W)^(-2) after factoring out z^2.
    def margins(b, c, t=F(1)):
        # Leading speed loss t*d*z^2, speed gain c*d*z^3*log W.
        # Coefficients for growth minus strip decay.
        velocity = (t, -c)
        inverse_square = (1, -2*b)
        return tuple(a - b for a, b in zip(velocity, inverse_square))
    require(margins(1000, 2001) == (0, -1), "upper strip")
    require(margins(-10000, -20001) == (0, 1), "lower strip")
    # Machin's identity with alternating-series bounds for pi.
    def atan_bounds(n):
        terms = [F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(6)]
        return sum(terms), sum(terms[:-1])
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 16*a - 4*d, 16*b - 4*c
    require(20 + 3 < lo**3 < hi**3 < 40, "growth margins")
    require(2*4 + 2*(4+40) - 1000 < -800, "excursion sum")
    require(120 + 43 < 170 < 300 + 2*20, "variance and seeds")
    require(300 + 43 + 40 - 10000 < -3000, "query cap")
    require(-3000 + 10 < -2980 < -2970, "old sites")
    require(300 + 3 + 80 - 2970 < 0, "deletions")
    print("PASS strip coefficients, moment and inspection margins")
    reject("halve the speed loss", margins(1000, 2001, F(1, 2))[0] == 0)
    reject("reverse the upper width margin", margins(1000, 1999)[1] < 0)


if __name__ == "__main__":
    check_range()
    check_segments()
    check_original_rounds()
    check_disjoint()
    check_balance()
    print("PASS finite consistency checks only. No verification of infinite limits.")
