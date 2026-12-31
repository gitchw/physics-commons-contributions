"""Exact finite audits for PC-91397. Python 3.10+, standard library only."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import lcm


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def reject(why, run):
    try:
        run()
    except ValueError as exc:
        if str(exc) != why:
            raise
        print("rejected:", why)
        return
    raise ValueError("accepted bad control: " + why)


# Lists of remote settings are the local answer alphabets.
def game(A, B, s, t):
    X, Y = range(len(A)), range(len(B))
    return {(x, y): {(a, b): max(s[x] * (a == y), t[y] * (b == x))
                     for a in A[x] for b in B[y]} for x in X for y in Y}


def flip(L):
    return {(y, x): {(b, a): v for (a, b), v in M.items()}
            for (x, y), M in L.items()}


def first(L):
    # Work directly from cell costs, including ties.
    jobs = {}
    for (x, y), M in L.items():
        for a, b in M:
            jobs.setdefault(x, {}).setdefault(a, {}).setdefault(y, {})[b] = M[a, b]
    opts, bound = {}, 0
    for x, menus in jobs.items():
        costs = {a: sum(min(row.values()) for row in z.values()) for a, z in menus.items()}
        v = min(costs.values())
        bound += v
        opts[x] = {a: {y: [b for b in row if row[b] == min(row.values())]
                       for y, row in z.items()} for a, z in menus.items() if costs[a] == v}
    return bound, opts


def span_rows(opts, rev):
    def entry(x, y, a, b):
        return ((y, x), (b, a)) if rev else ((x, y), (a, b))

    def change(x, a):
        return dict(entry(x, y, a, bs[0]) for y, bs in opts[x][a].items())

    base = {}
    for x in opts:
        base.update(change(x, next(iter(opts[x]))))
    yield base
    for x in opts:
        for a, replies in opts[x].items():
            now = base | change(x, a)
            yield now
            for y, bs in replies.items():
                for b in bs[1:]:
                    k, z = entry(x, y, a, b)
                    yield now | {k: z}


def dimension(L, bound, prime=None):
    # Rank of homogeneous deterministic points. Modular success suffices
    # because an integer minor nonzero modulo a prime is nonzero over Q.
    i = 0
    coords = {}
    for k, M in L.items():
        for z in list(M)[1:]:
            i += 1
            coords[k, z] = i
    pivots = {}
    for rev, T in enumerate((L, flip(L))):
        v, opts = first(T)
        need(v == bound, "ordered minimum")
        for p in span_rows(opts, rev):
            need(sum(L[k][z] for k, z in p.items()) == bound, "non-saturating point")
            r = {coords[k, z]: 1 for k, z in p.items() if (k, z) in coords}
            r[0] = 1
            while r:
                j = max(r)
                if j not in pivots:
                    inv = pow(r[j], -1, prime) if prime else F(1) / r[j]
                    pivots[j] = {k: v * inv % prime if prime else v * inv
                                 for k, v in r.items()}
                    break
                a = r[j]
                for k, v in pivots[j].items():
                    w = r.get(k, 0) - a * v
                    if prime:
                        w %= prime
                    if w:
                        r[k] = w
                    else:
                        r.pop(k, None)
    return i, len(pivots)


def check_rank(d, rank):
    need(d == rank, "insufficient saturating rank")


def kron(*args):
    out = [[1]]
    for B in args:
        out = [[a * b for a in r for b in s] for r in out for s in B]
    return out


def lin(*terms):
    return [[sum(c * M[i][j] for c, M in terms) for j in range(len(terms[0][1]))]
            for i in range(len(terms[0][1]))]


def eye(d):
    return [[int(i == j) for i in range(d)] for j in range(d)]


def trace(M):
    return sum(M[j][j] for j in range(len(M)))


def psd(M):
    # Fraction-free symmetric elimination after clearing denominators.
    _, A = integers(M)
    if any(c != A[j][i] for i, row in enumerate(A) for j, c in enumerate(row)):
        return False
    prev = 1
    for i, row in enumerate(A):
        if row[i] < 0:
            return False
        if not row[i]:
            if any(row[i + 1:]):
                return False
            continue
        for j in range(i + 1, len(A)):
            line = A[j]
            for k in range(j, len(A)):
                v, rem = divmod(row[i] * line[k] - row[j] * row[k], prev)
                need(rem == 0, "nonexact elimination")
                line[k] = v
        prev = row[i]
    return True


I, X, Z, J = eye(2), [[0, 1], [1, 0]], [[1, 0], [0, -1]], [[0, -1], [1, 0]]


def simplex(k):
    if k == 2:
        return [Z, lin((-1, Z))], X
    need(k in (3, 4), "test label count")
    # Vertices of a rational tetrahedron, recentered after truncation.
    G = [kron(X, I, I), kron(Z, I, I), kron(J, J, I), kron(J, X, J)]
    pts = [(2, 0, 1, 1), (-2, 0, 1, 1), (0, 2, -1, -1), (0, -2, -1, -1)][:k]
    cols = list(zip(*pts))
    return [lin(*[(F(v * k - sum(col), 2 * k), g)
                   for v, col, g in zip(p, cols, G)]) for p in pts], kron(J, Z, J)


def process(G, extra, p, q):
    d = len(extra)
    U = eye(d)
    # W is a direct sum after reordering the two output registers first.
    return {(i, (j, sign)): lin((F(1, d*d), eye(d*d)),
                                 (p / (d*d), kron(U, A)),
                                 (sign * q / (d*d), kron(B, extra)))
            for i, A in enumerate(G) for j, B in enumerate(G) for sign in (-1, 1)}


def validate(W, d):
    # On output-diagonal matrices the replacement identities amount to
    # independence of two partial traces and vanishing mixed differences.
    a, b = next(iter(W))
    m, n = {i for i, j in W}, {j for i, j in W}
    need(set(W) == set(product(m, n)), "missing block")
    need(sum(map(trace, W.values())) == len(W), "trace")
    scale = lcm(*(x.denominator for M in W.values() for r in M for x in r))
    V = {key: [[int(x * scale) for x in row] for row in M] for key, M in W.items()}
    for (i, j), M in V.items():
        need(psd(M), "PSD")
        need(lin((1, M), (1, V[a, b])) == lin((1, V[i, b]), (1, V[a, j])),
             "two-output dependence")
    for u, v in product(range(d), repeat=2):
        def ta(M):
            return sum(M[z*d+u][z*d+v] for z in range(d))

        def tb(M):
            return sum(M[u*d+z][v*d+z] for z in range(d))

        need(len({sum(ta(V[i, j]) for i in m) for j in n}) == 1, "Bob output")
        need(len({sum(tb(V[i, j]) for j in n) for i in m}) == 1, "Alice output")


def instrument(inst, labels, d):
    # Each triple contributes E tensor |i><i| to the Choi matrix of answer a.
    need(all(i in labels and psd(E) for a, i, E in inst), "Choi positivity")
    need(lin(*[(1, E) for a, i, E in inst]) == eye(d), "Choi normalization")


def integers(M):
    den = lcm(*(x.denominator for r in M for x in r))
    return den, [[int(v * den) for v in r] for r in M]


def born(W, d, MA, NB, L):
    validate(W, d)
    for side, group in enumerate((MA, NB)):
        for inst in group:
            instrument(inst, {z[side] for z in W}, d)
    blocks = {k: integers(M) for k, M in W.items()}
    effects = {}
    value = F(0)
    for (x, y), M in L.items():
        table = dict.fromkeys(M, F(0))
        for (a, i, E), (b, j, H) in product(MA[x], NB[y]):
            key = tuple(map(tuple, E)), tuple(map(tuple, H))
            if key not in effects:
                h, A = integers(kron(E, H))
                effects[key] = h, [(u, v, z) for u, r in enumerate(A)
                                   for v, z in enumerate(r) if z]
            h, entries = effects[key]
            den, B = blocks[i, j]
            prob = F(sum(z * B[v][u] for u, v, z in entries), h * den)
            need(prob >= 0, "negative probability")
            table[a, b] += prob
        need(sum(table.values()) == 1, "Born normalization")
        value += sum(M[z] * w for z, w in table.items())
    return value


def setup(A, B, pairs, left, right, k):
    # Label arrays for Alice and Bob. Receivers take the first two answers.
    G, extra = simplex(k)
    d = len(extra)
    U = eye(d)
    half = F(1, 2)

    def avoid(menu, labels):
        a, b = menu[:2]
        T = lin((half, G[labels[a]]), (-half, G[labels[b]]))
        return [(a, lin((half, U), (-half, T))), (b, lin((half, U), (half, T)))]

    inv = {y: x for x, y in pairs.items()}
    MA = [[(pairs[x], left[x], U)] if x in pairs else
          [(a, left[x], E) for a, E in avoid(A[x], right)] for x in range(len(A))]
    NB = [[(inv[y], (right[y], z), lin((half, U), (z * half, extra))) for z in (-1, 1)]
          if y in inv else [(b, (0, 1), E) for b, E in avoid(B[y], left)]
          for y in range(len(B))]
    c = F(2*k + 1, 4*k)
    return process(G, extra, c, c), d, MA, NB

def audit(name, L, bound, test, expected, prime=None):
    need(sum(min(M.values()) for M in L.values()) == 0 < bound, "trivial inequality")
    d, rank = dimension(L, bound, prime)
    check_rank(d, rank)
    value = born(*test, L)
    need(value < bound, "no strict violation")
    need(value == expected, "loss mismatch")
    print(f"{name}: orders={bound},{bound} unrestricted=0 d={d} "
          f"rank={rank} ({'mod ' + str(prime) if prime else 'Q'}) "
          f"loss={value} gap={bound - value}")


def pair_graph(m, copies):
    tests = [e for e in combinations(range(m), 2) for _ in range(copies)]
    rows = [tuple(j + m for j, e in enumerate(tests) if i in e) for i in range(m)]
    return rows + tests


def endpoint_colours(m, copies, colours):
    # Exact search on one component. For a fixed colour class C, try all
    # first answers within C, then every available reply at each test.
    A = pair_graph(m, copies)
    masks = {}

    def ok(C):
        if C not in masks:
            masks[C] = any(all(any(b not in C or picks[C.index(b)] == y
                                   for b in A[y]) for y in range(m, len(A)))
                           for picks in product(*(A[x] for x in C)))
        return masks[C]

    return any(all(ok(tuple(i for i, z in enumerate(f) if z == c))
                   for c in set(f)) for f in product(range(colours), repeat=m))


def pair_example():
    A = pair_graph(3, 3)
    L = game(A, A, [1]*12, [1]*12)
    P = {0: 3, 1: 4, 2: 6, 3: 0, 4: 1, 6: 2}
    names = [0, 1, 2] + [0]*9
    test = setup(A, A, P, names, names, 3)
    audit("three labels, three copies", L, 12, test, 11, 1009)
    need(not endpoint_colours(3, 3, 2) and endpoint_colours(3, 3, 3), "colour count")
    need(endpoint_colours(3, 2, 2), "two-copy boundary")
    print("endpoint search m=3: 3 copies need 3 colours, 2 copies allow 2")
    reject("ordered minimum", lambda: dimension(L, 13))
    # Connect the two components without changing any binary test.
    A[0] = A[0] + (0,)
    audit("with point-to-point edge", game(A, A, [1]*12, [1]*12),
          12, test, 11, 1009)


def weighted():
    A = [(0, 1, 2, 3)] * 2 + [(4, 5)] * 3
    B = [(0, 1)] * 2 + [(0, 4)] * 2 + [(2, 3, 4)] * 2
    L = game(A, B, [1, 1, 2, 2, 2], [1, 1, 1, 1, 2, 2])
    P = {0: 0, 1: 1, 2: 4, 3: 5}
    test = setup(A, B, P, [0, 0, 0, 0, 1], [0, 0, 0, 0, 0, 1], 2)
    audit("asymmetric weighted", L, 8, test, F(15, 2))
    W, d, MA, NB = test
    reject("Choi normalization", lambda: instrument(MA[-1][:1], {0, 1}, d))
    alt = NB[:-2] + [NB[-1], NB[-2]]
    # Relabel the reported answers back, keeping the wrong quantum encoding.
    alt[-2] = [(2, t, E) for _, t, E in alt[-2]]
    alt[-1] = [(3, t, E) for _, t, E in alt[-1]]
    reject("no strict violation", lambda: need(born(W, d, MA, alt, L) < 8,
                                               "no strict violation"))
    G, H = simplex(2)
    reject("PSD", lambda: validate(process(G, H, F(1), F(1)), d))
    bad = {key: lin((F(1, 4), eye(4)), (F((-1)**(key[0] + key[1][0]), 8),
                                           kron(Z, Z))) for key in W}
    reject("two-output dependence", lambda: validate(bad, d))
    reject("Bob output", lambda: validate({key: lin((F(1, 4), eye(4)),
            (F(key[1][1], 8), kron(I, Z))) for key in W}, d))
    reject("Alice output", lambda: validate({key: lin((F(1, 4), eye(4)),
            (F((-1)**key[0], 8), kron(Z, I))) for key in W}, d))


def boundary():
    A = [(0, 1)] * 2
    L = game(A, A, [1, 1], [1, 1])
    # Yu Sections 3 and 4.3 with target (0,1). Identify the bit with
    # the first output label and use the second output sign for return.
    W = process(*simplex(2), F(12, 13), F(5, 13))
    def proj(G, z):
        return lin((F(1, 2), I), (F(z, 2), G))
    MA = [[(0, 0, proj(Z, 1)), (1, 1, proj(Z, -1))], [(1, 0, I)]]
    NB = [[(0, (0, 1), proj(Z, 1)), (1, (0, 1), proj(Z, -1))],
          [(1, (0, z), proj(X, z)) for z in (-1, 1)]]
    audit("perfect matching (Yu)", L, 2, (W, 2, MA, NB), F(97, 52))
    A = A + [(2, 3)] * 2
    d, rank = dimension(game(A, A, [1]*4, [1]*4), 4)
    need((d, rank) == (48, 47), "two balanced components")
    print("two balanced components: d=48 rank=47 (Q)")
    reject("insufficient saturating rank", lambda: check_rank(d, rank))



def small_menus():
    # Unit weights and all ordered menus of size >= 2 on 3+3 settings.
    # A code in 0..2 omits exactly that remote setting. Code 3 omits none.
    def orbit(c):
        vals = set()
        for r, s in product(permutations(range(3)), repeat=2):
            a = tuple((s + (3,))[c[r.index(i)]] for i in range(3))
            b = tuple((r + (3,))[c[3+s.index(i)]] for i in range(3))
            vals.update((a+b, b+a))
        return vals

    seen, counts = set(), [0, 0, 0]
    for code in product(range(4), repeat=6):
        if code in seen:
            continue
        copies = orbit(code)
        need(code in copies and seen.isdisjoint(copies), "orbit")
        seen.update(copies)
        A = [tuple(j for j in range(3) if j != v) for v in code]
        L = game(A[:3], A[3:], [1]*3, [1]*3)
        # Compare facet status with full rational rank, independently
        # of the spanning graph. Count singleton components too.
        d, rank = dimension(L, 3)
        groups = [{i} for i in range(6)]
        for x, y in product(range(3), repeat=2):
            if y in A[x] and x in A[y+3]:
                adj = {x, y+3}
                old = [g for g in groups if adj & g]
                groups = [g for g in groups if not adj & g] + [set.union(*old)]
        delta = [sum(1 if i < 3 else -1 for i in g) for g in groups]
        tight = len(delta) == 1 or (len(delta) == 2 and delta[0]*delta[1] < 0)
        need(rank == d - len(delta) + int(any(delta)) + 1, "component codimension")
        need(tight == (rank == d), "component classification")
        counts[0] += 1
        counts[1] += int(tight)
        counts[2] += len(copies)*int(tight)
    need(len(seen) == 4096, "menu coverage")
    print(f"3+3 unit menus: {len(seen)} tables, {counts[0]} orbits, "
          f"{counts[1]} tight orbits, {counts[2]} tight tables (Q)")

if __name__ == "__main__":
    small_menus()
    pair_example()
    weighted()
    boundary()
    print("PASS: exact checks of finite examples and controls")
