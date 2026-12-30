"""Finite diagnostics for the proof. Python 3.10+, standard library only."""
from collections import deque
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod


def check(ok, message):
    if not ok:
        raise ValueError(message)


def bits(n):
    return list(product((0, 1), repeat=n))


def prob(row, p):
    return p ** sum(row) * (1-p) ** (len(row)-sum(row))


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


def norm(x):
    return tuple(a-x[0] for a in x)


def osc(x):
    return max(x)-min(x)


def tv(x):
    return sum(max(x[i]-x[i-1], 0) for i in range(len(x)))


def step(x, row, reverse=False):
    n = len(x)
    j = -1 if reverse else 1
    return tuple(max(x[i]+row[i], x[(i+j) % n]) for i in range(n))


def direct(state, row, rule):
    # Cars move according to old gaps and old velocities, in parallel.
    g, v = state
    n = len(g)
    proposed = tuple(min(2, gap, old+1 if rule == "A" else 2)
                     for gap, old in zip(g, v))
    speed = tuple(max(0, a-b) for a, b in zip(proposed, row))
    gaps = tuple(g[i]+speed[(i+1) % n]-speed[i] for i in range(n))
    check(min(gaps) >= 0 and sum(gaps) == 2*n, "conservation")
    return (gaps, speed), tuple(2-s for s in speed)


def heights(g):
    h = [0]
    for gap in g[:-1]:
        h.append(h[-1]+2-gap)
    return tuple(h)


def projection(state, h, row, rule):
    g, v = state
    n = len(h)
    a = tuple(int(rule == "A" and s == 0) for s in v)
    b = tuple(max(h[i]+a[i]+row[i], h[(i+1) % n]) for i in range(n))
    e = tuple(int(g[i] == 1 and not a[i])*row[i] for i in range(n))
    c = sum(row[i] for i in range(n) if g[i] < 2 or a[i])
    return b, e, c


def reachable(n, rule):
    start = ((2,)*n, (2,)*n)
    work = deque([start])
    seen = {start}
    while work:
        state = work.popleft()
        for row in bits(n):
            nxt, _ = direct(state, row, rule)
            if nxt not in seen:
                work.append(nxt)
                seen.add(nxt)
    return sorted(seen)


def profiles(n, p):
    # Direct conditional weights on all speed-one gap tuples.
    raw = {}
    for g in product(range(n+1), repeat=n):
        if sum(g) == n:
            h = tuple(i-sum(g[:i]) for i in range(n))
            raw[h] = p ** g.count(0)
    total = sum(raw.values())
    return {h: w/total for h, w in raw.items()}


def balance(states, rows, rule, p):
    # Solve all but one of the balance equations and check all equations.
    size = len(states)
    index = dict(zip(states, range(size)))
    columns = []
    for state in states:
        col = [Q(0)]*size
        for row in rows:
            nxt, _ = direct(state, row, rule)
            col[index[nxt]] += prob(row, p)
        columns.append(col)
    a = [[columns[j][i]-int(i == j) for j in range(size)]+[Q(0)]
         for i in range(size-1)] + [[Q(1)]*(size+1)]
    for i in range(size):
        pivot = next(j for j in range(i, size) if a[j][i])
        a[i], a[pivot] = a[pivot], a[i]
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(size):
            if j != i:
                a[j] = [x-a[j][i]*y for x, y in zip(a[j], a[i])]
    pi = [line[-1] for line in a]
    check(min(pi) >= 0 and sum(pi) == 1, "normalization")
    for i in range(size):
        check(sum(pi[j]*columns[j][i] for j in range(size)) == pi[i],
              "balance")
    return pi


def check_projection(n, rule, p):
    rows = bits(n)
    states = reachable(n, rule)
    if n == 2:
        pi = balance(states, rows, rule, p)
        backward = {tuple(h[-i] for i in range(n)): w
                    for h, w in profiles(n, p).items()}
        delay = drift = Q(0)
    cases = 0
    for j, state in enumerate(states):
        h = heights(state[0])
        for row in rows:
            nxt, loss = direct(state, row, rule)
            cur = plus(h, loss)
            b, e, c = projection(state, h, row, rule)
            check(norm(cur) == heights(nxt[0]), "gap sign")
            check(cur == plus(b, e), "lag projection")
            if n == 2:
                mass = pi[j]*prob(row, p)
                delay += mass*sum(loss)/n
            for second in rows:
                cases += 1
                b2, _, c2 = projection(nxt, cur, second, rule)
                err = minus(b2, step(b, second))
                check(min(err) >= 0 and sum(err) <= 3*c+c2, "projection bound")
                if n == 2:
                    for w, weight in backward.items():
                        v = step(w, second, True)
                        gain = max(plus(b2, w))-max(plus(b, v))
                        drift += mass*prob(second, p)*weight*gain
    print(f"projection {rule} N={n} states={len(states)} two-row cases={cases}")
    if n == 2:
        d, _ = rate(n, p)
        check(delay == d+drift, "drift")
        print(f"  p={p} stationary delay={delay} reference={d} drift={drift}")
    return cases


def rate(n, p):
    w = [comb(n, r)*comb(n-1, r)*p**r for r in range(n)]
    m1, m2 = [sum(i**j*x for i, x in enumerate(w))/sum(w) for j in (1, 2)]
    return p+(1-p)*m1/n, 1-m1/n+(1-p)*(m2-m1**2)/(n*p)


def check_covariance(n, t, p):
    law = profiles(n, p)
    obj = mean = Q(0)
    for rows in product(bits(n), repeat=t):
        mass = prod(prob(row, p) for row in rows)
        count = sum(map(sum, rows))
        for start, a in law.items():
            out = start
            for row in rows:
                out = step(out, row)
            for end, b in law.items():
                score = max(out[i]+end[-i] for i in range(n))
                mean += a*b*mass*score
                obj += a*b*mass*score*count
    cov = obj-mean*n*t*p
    check(cov == t*p*(1-p)*rate(n, p)[1], "covariance")
    print(f"covariance N={n} t={t} p={p} exact={cov}")


def check_paths(n, t, p):
    paths = []
    for i in range(n):
        for moves in bits(t):
            sites = [i]
            for move in moves:
                sites.append((sites[-1]-move) % n)
            paths.append(tuple(sites))
    pairs = [(i, j) for i, x in enumerate(paths)
             for j, y in enumerate(paths[:i])
             if all(a != b for a, b in zip(x, y))]
    q, r = [Q(0)]*t, [Q(0)]*t
    certified = weak_fail = 0
    for rows in product(bits(n), repeat=t):
        scores = [sum(rows[k][x[k]] for k in range(t) if x[k] == x[k+1])
                  for x in paths]
        z = max(scores)
        j = max(min(scores[a], scores[b]) for a, b in pairs)
        matrix = [[max(s for s, x in zip(scores, paths)
                       if x[0] == a and x[-1] == b)
                   for b in range(n)] for a in range(n)]
        check(z == max(map(max, matrix)), "free score")
        rank_one = len(set(map(norm, matrix))) == 1
        if j < min(map(min, matrix)):
            certified += 1
            check(rank_one, "meeting")
        if j == min(map(min, matrix)) and not rank_one:
            weak_fail += 1
        mass = prod(prob(row, p) for row in rows)
        for k in range(t):
            q[k] += mass*(z > k)
            r[k] += mass*(j > k)
    check(all(b <= a*a for a, b in zip(q, r)), "BK")
    if n == 2:
        check(certified > 0, "empty synchronization test")
    else:
        # With three rows there is no common central stay for all endpoint pairs.
        check((n, t, certified) == (3, 3, 0), "short slab")
        # In five rows a central mark can be reached from and followed to any site.
        planted = [(0, 0, 0)]*2+[(1, 0, 0)]+[(0, 0, 0)]*2
        for source in range(n):
            profile = [0 if i == source else -10 for i in range(n)]
            for row in planted:
                profile = step(profile, row)
            check(profile == (1, 1, 1), "planted path")
        print("planted N=3 t=5 all endpoint scores equal one")
    print(f"paths N={n} t={t} histories={2**(n*t)} strict certificates={certified}"
          f" false positives with weak inequality={weak_fail}")
    return weak_fail


def check_bridges():
    words = 0
    for n in range(1, 8):
        counts = [0, 0]
        for up in combinations(range(2*n), n):
            words += 1
            h = [0]
            for i in range(2*n):
                h.append(h[-1]+(1 if i in up else -1))
            for u in (0, 1):
                counts[u] += sum(max(h)-h[i+1] <= u for i in up)
        den = n*comb(2*n, n)
        check(Q(counts[0], den) == Q(2, n+1), "bridge at maximum")
        check(Q(counts[1], den) == Q(6*n, (n+1)*(n+2)), "bridge within one")
    print(f"bridges n=1..7 words={words} both thresholds passed")


def check_variation():
    n = 3
    profiles3 = [(0, i, j) for i, j in product(range(-2, 3), repeat=2)]
    cases = 0
    for row in bits(n):
        for x, y in product(profiles3, repeat=2):
            after = minus(step(x, row), step(y, row))
            check(tv(after) <= tv(minus(x, y)), "variation")
            cases += 1
    print(f"variation N={n} cases={cases}")


def check_negatives():
    # Reject top-speed-only braking, a dropped restart and an omitted rise bit.
    examples = [
        (((1, 3), (2, 2)), (1, 0), "F", (1, 2)),
        (((2, 2), (0, 2)), (0, 0), "A", (2, 2)),
        (((1, 3), (2, 2)), (1, 0), "A", (1, 2)),
    ]
    for state, row, rule, mutant in examples:
        speed = direct(state, row, rule)[0][1]
        check(speed != mutant, "mutated update escaped")
    s = ((1, 3), (2, 2))
    b, e, _ = projection(s, heights(s[0]), (1, 0), "F")
    check(b != plus(b, e), "missing tag escaped")
    print("negative controls passed: brake below top speed (A,F), restart, rise bit")


if __name__ == "__main__":
    for n in (2, 3):
        for rule in ("A", "F"):
            check_projection(n, rule, Q(1, 3))
    for n, t, p in ((2, 3, Q(1, 3)), (3, 2, Q(2, 5))):
        check_covariance(n, t, p)
    count = sum(check_paths(n, t, Q(1, 3)) for n, t in ((2, 4), (3, 3)))
    check(count > 0, "weak meeting condition escaped")
    check_variation()
    check_bridges()
    check_negatives()
    print("PASS: finite diagnostics only. The growing-ring limit uses proof.md.")
