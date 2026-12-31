"""Exact checks for Section 7 and finite instances of Sections 2 and 5.

No packages, files or network needed. This checks examples, not asymptotics.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod


def require(ok, what):
    if not ok:
        raise ValueError(what)


def reject(what, func):
    try:
        func()
    except ValueError as exc:
        require(str(exc) == what, f"unexpected rejection: {exc}")
        print("REJECT", what)
    else:
        raise RuntimeError(f"negative control accepted: {what}")


def unique_solution(columns, target):
    """Solve columns * weights = target over Q, skipping dependent supports."""
    k = len(columns)
    a = [list(row) for row in zip(*columns, target)]
    for col in range(k):
        pivot = next((i for i in range(col, len(a)) if a[i][col]), None)
        if pivot is None:
            return None
        a[pivot], a[col] = a[col], a[pivot]
        a[col] = [x / a[col][col] for x in a[col]]
        for i in range(len(a)):
            if i != col:
                v = a[i][col]
                a[i] = [x - v*y for x, y in zip(a[i], a[col])]
    if any(row[-1] for row in a[k:]):
        return None
    return [row[-1] for row in a[:k]]


def score(ratio):
    """Our active entries have likelihood ratios that are powers of two."""
    k = ratio.numerator.bit_length() - ratio.denominator.bit_length()
    require(F(2)**k == ratio, "non-dyadic log score")
    return k


def classify(rows, q, C):
    """Each example has at most one nonempty projector per row and flag."""
    active = []
    v, L = {}, {}
    for x, (w, h) in enumerate(rows):
        require(len(w) == len(q) == len(h) and sum(w) == 1 and min(w) >= 0,
                "row normalization")
        require(all(0 < t <= 1 for t in h), "invalid rank fraction")
        ratios = {y: p/(q[y]*h[y]) for y, p in enumerate(w) if p}
        if max(ratios.values()) < 2**C:
            continue  # Strict divergence gap, no logarithmic approximation.
        L[x] = {y: score(t) for y, t in ratios.items()}
        mean = sum(w[y]*l for y, l in L[x].items())
        require(mean <= C, "proposed capacity radius exceeded")
        if mean == C:
            active.append(x)
            v[x] = sum(w[y]*(l-C)**2 for y, l in L[x].items())

    vertices = []
    for k in range(1, min(len(active), len(q))+1):
        for subset in combinations(active, k):
            weights = unique_solution([rows[x][0] for x in subset], q)
            if weights and min(weights) > 0:
                require(sum(weights) == 1, "incorrect vertex weights")
                vertices.append((subset, sum(p*v[x] for x, p in zip(subset, weights))))
    require(vertices, "capacity output not attained")
    low = min(a for _, a in vertices)
    high = max(a for _, a in vertices)
    require(low > 0, "expected positive dispersion")
    powers = []
    for target in (low, None, high):
        used = {x for supp, a in vertices if target is None or a == target for x in supp}
        values = [{L[x][y] for x in used if y in L[x]} for y in range(len(q))]
        require(all(values), "missing flag")
        if any(len(u) > 1 for u in values):
            powers.append(F(1, 2))
            continue
        f = [next(iter(u)) for u in values]
        power = F(0)
        for x in active:
            diff = {y: l-f[y] for y, l in L[x].items()}
            if sum(rows[x][0][y]*h for y, h in diff.items()):
                power = F(1, 2)
            elif any(diff.values()):
                power = max(power, F(1, 4))
        powers.append(power)
    return len(vertices), low, high, tuple(powers)


def report(name, rows, q, C, wanted):
    out = classify(rows, q, C)
    require(out == wanted, f"classification mismatch for {name}")
    k, v0, v1, powers = out
    print(f"PASS {name}: vertices={k}, C={C}, V=[{v0},{v1}], a=" +
          ",".join(map(str, powers)))


def projector(d, b, entry, rank):
    """Build rational matrices from amplitudes and test both marginals."""
    indices = list(product(range(d), range(b)))
    P = {(u, v): F(entry(*u, *v)) for u in indices for v in indices}
    require(sum(P[u, u] for u in indices) == rank, "rank")
    for u, v in product(indices, repeat=2):
        require(P[u, v] == P[v, u], "real symmetry")
        require(sum(P[u, k]*P[k, v] for k in indices) == P[u, v], "idempotence")
    for i, j in product(range(d), repeat=2):
        require(sum(P[(i, k), (j, k)] for k in range(b)) == F(rank, d)*(i == j),
                "input marginal")
    for i, j in product(range(b), repeat=2):
        require(sum(P[(k, i), (k, j)] for k in range(d)) == F(rank, b)*(i == j),
                "output marginal")
    return F(rank, d*b)


def identity(i, j, k, m):
    return i == k and j == m


def bell(d, signs=None):
    def entry(i, j, k, m):
        if i != j or k != m:
            return 0
        return F(1 + (signs[i]*signs[k] if signs else 0), d)
    return projector(d, d, entry, 2 if signs else 1)


def law(*counts):
    return tuple(F(x, sum(counts)) for x in counts)


def finite_checks(rows, q):
    """Test (7) and a variable low-score price as exact likelihood ratios."""
    n = 2
    pi = [(F(1, 2), law(3, 1)), (F(1, 2), law(1, 1))]
    words = list(product(range(len(rows)), repeat=n))
    tested = 0
    for ys in product(range(len(q)), repeat=n):
        ratios = {}
        sizes = {}
        for xs in words:
            P = prod(rows[x][0][y] for x, y in zip(xs, ys))
            size = prod(rows[x][1][y] for x, y in zip(xs, ys))
            ratio = P / (size*prod(q[y] for y in ys))
            ratios[xs] = ratio
            sizes[xs] = size
            # Low Choi eigenvalues versus a common output price.
            price = F(2)**(ys.count(2)+1)
            if 0 < ratio <= price:
                dim = (1, 1, 2)
                eig = prod(2*rows[x][0][y]/(2*dim[y]*rows[x][1][y])
                           for x, y in zip(xs, ys))
                require(eig <= price*prod(q[y]/dim[y] for y in ys), "CP price")
        for cut in (1, 2, 4, 8, 16):
            lhs = rhs = F(0)
            for weight, p in pi:
                out = [sum(p[x]*rows[x][0][y] for x in range(2)) for y in ys]
                for xs in words:
                    if ratios[xs] < cut:
                        continue
                    lhs += weight * prod(p[x] for x in xs) * sizes[xs]
                    post = prod(p[x]*rows[x][0][y]/o for x, y, o in zip(xs, ys, out))
                    rhs += weight * prod(out)/prod(q[y] for y in ys)*post/ratios[xs]
            require(lhs == rhs, "posterior identity")
            tested += 1
    return tested


def integrated_atoms():
    # Integrate the binomial polynomial directly, without a beta function.
    # m = n/2 erasures. Bound the uniform-theta density after substitution.
    for root in (4, 8, 16):
        m = root**2//2
        p0, p1 = F(2, root+1), F(4, root+2)
        density_bound = F((root+2)**2, 2*root)
        for k in range(m+1):
            def primitive(p):
                return comb(m, k)*sum((-1)**j * comb(m-k, j) *
                                      p**(j+k+1)/(j+k+1) for j in range(m-k+1))
            require(primitive(F(1)) == F(1, m+1), "binomial integral")
            bound = density_bound * (primitive(p1)-primitive(p0))
            require(0 < bound <= density_bound/(m+1), "mixture bound")
        print(f"PASS n={root**2}: {m+1} atoms, upper bound {density_bound/(m+1)}")


def main():
    print("Scores in ln(2) units, variances in ln(2)^2, errors below/at/above 1/2")
    e = projector(2, 1, identity, 2)
    r = projector(2, 2, identity, 4)
    b = bell(2)
    deph = bell(2, (1, -1))
    e4 = projector(4, 1, identity, 4)
    b4 = bell(4)
    pair4 = bell(4, (1, 1, -1, -1))
    print("PASS 7 projector rank, symmetry, idempotence and marginal checks")
    q = law(2, 2, 1, 1, 1, 1)
    h = (F(1),)*6
    base = [(law(1, 1, *[2*(i == j) for j in range(4)]), h) for i in range(4)]
    extras = [law(3, 1, 1, 1, 1, 1), law(2, 0, 1, 1, 0, 0), law(1, 1, 0, 0, 0, 0)]
    q2 = law(1, 1, 2)
    qb = (q2, (e, e, b))
    qe = [(law(3, 1, 4), (e, e, r)), (law(1, 0, 1), (e, e, deph)),
          (law(1, 1, 0), (e, e, r))]
    tests = 0
    for i, a in enumerate((F(0), F(1, 4), F(1, 2))):
        want = (1, 1, 1, (a,)*3)
        report(f"DMC {i+1}", base + [(extras[i], h)], q, 1, want)
        report(f"qubit {i+1}", [qb, qe[i]], q2, 1, want)
        tests += finite_checks([qb, qe[i]], q2)
    print(f"PASS {tests} conditional mixture comparisons at n=2 and low-score prices")
    rows4 = [(q2, (e4, e4, b4)), (law(1, 0, 1), (e4, e4, pair4)),
             (law(0, 1, 1), (e4, e4, pair4))]
    want4 = (2, 1, 4, (F(1, 4), F(1, 2), F(1, 4)))
    report("dimension four", rows4, q2, 2, want4)
    integrated_atoms()
    reject("proposed capacity radius exceeded",
           lambda: classify(base + [(law(1, 0, 0, 0, 0, 0), h)], q, 1))
    reject("input marginal", lambda: projector(2, 2, lambda i,j,k,m: i == k == 0 and j == m, 2))
    reject("output marginal", lambda: projector(2, 2, lambda i,j,k,m: j == m == 0 and i == k, 2))
    reject("classification mismatch for median restricted to maximum variance",
           lambda: report("median restricted to maximum variance", rows4, q2, 2,
                          (2, 1, 4, (F(1, 4),)*3)))
    print("PASS exact examples and negative controls only. No official checker.")


if __name__ == "__main__":
    main()
