"""Exact, local consistency checks for the examples in proof.md (Python 3.9+)."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial, lcm


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def sites(n):
    return tuple(range(1, n + 1))


def rates(n, items):
    w = {}
    for B, rate in items:
        key = frozenset(B)
        require(key <= set(sites(n)) and len(key) == len(B) >= 2 and rate > 0,
                "invalid update")
        w[key] = w.get(key, 0) + Q(rate)
    return w


def order_test(n, w, level):
    # A chain of antichains. Test each cover against every nonempty remainder.
    for x in sites(n):
        for y in sites(n):
            if level[y] != level[x] + 1:
                continue
            pool = sorted(set(sites(n)) - {x, y})
            for k in range(1, len(pool) + 1):
                for A in combinations(pool, k):
                    diff = w.get(frozenset(A + (x,)), 0) - w.get(frozenset(A + (y,)), 0)
                    if diff > 0 and any(level[z] >= level[y] for z in A):
                        return False
                    if diff < 0 and any(level[z] <= level[x] for z in A):
                        return False
    return True


def chain(n):
    return {i: i for i in sites(n)}


def tag(n, w):
    K = [[Q() for j in sites(n)] for i in sites(n)]
    for B, rate in w.items():
        for i in B:
            K[i-1][i-1] -= rate
            for j in B:
                K[i-1][j-1] += rate / len(B)
    return K


def full(n, w):
    # State p lists the sites of labels 1 through n. Enumerate every shuffle.
    states = list(permutations(sites(n)))
    index = {p: j for j, p in enumerate(states)}
    L = [[Q() for p in states] for q in states]
    for B, rate in w.items():
        mass = rate / factorial(len(B))
        for i, p in enumerate(states):
            L[i][i] -= rate
            for perm in permutations(B):
                mapping = dict(zip(B, perm))
                q = tuple(mapping.get(x, x) for x in p)
                L[i][index[q]] += mass
    return states, L


def psd_nullity(G, gamma):
    # Integer fraction-free elimination on -G - gamma (I - 11^T/N).
    # A nonzero row with zero diagonal in a PSD matrix is impossible.
    N = len(G)
    require(all(sum(row) == 0 for row in G), "generator row sum")
    require(all(G[i][j] == G[j][i] for i in range(N) for j in range(i)), "symmetry")
    A = [[-v + Q(gamma, N) - gamma * (i == j) for j, v in enumerate(row)]
         for i, row in enumerate(G)]
    scale = lcm(*(v.denominator for row in A for v in row))
    A = [[int(scale * v) for v in row] for row in A]
    prev = 1
    zeros = 0
    for k in range(N):
        pivot = A[k][k]
        if pivot < 0:
            return None
        if not pivot:
            if any(A[k][k+1:]):
                return None
            zeros += 1
            continue
        for i in range(k+1, N):
            for j in range(i, N):
                num = pivot * A[i][j] - A[k][i] * A[k][j]
                A[i][j], rem = divmod(num, prev)
                require(rem == 0, "inexact elimination")
        prev = pivot
    return zeros


def check_gap(G, gamma, multiplicity):
    require(psd_nullity(G, gamma) == 1 + multiplicity, "gap or multiplicity")
    require(psd_nullity(G, gamma + Q(1, 100)) is None, "overclaim was accepted")


def differences(K):
    # The jth column is D K applied to the unit step after j.
    n = len(K)
    return [[sum(K[i+1][j+1:]) - sum(K[i][j+1:]) for j in range(n-1)]
            for i in range(n-1)]


def irreducible(M):
    m = len(M)
    require(all(M[i][j] >= 0 for i in range(m) for j in range(m) if i != j),
            "negative off-diagonal")
    for i in range(m):
        seen = {i}
        for _ in range(m):
            seen |= {j for k in seen for j in range(m) if M[k][j] > 0}
        if len(seen) != m:
            return False
    return True


def local_identities():
    # Unnormalized group algebra, independent of the generator construction.
    def add(*terms):
        C = {}
        for a, A in terms:
            for p, x in A.items():
                C[p] = C.get(p, 0) + a*x
        return {p: x for p, x in C.items() if x}

    def mul(A, B):
        C = {}
        for p, a in A.items():
            for q, b in B.items():
                pq = tuple(p[i] for i in q)
                C[pq] = C.get(pq, 0) + a*b
        return {p: x for p, x in C.items() if x}

    def sub(A, B):
        return add((1, A), (-1, B))

    I = {(0, 1, 2): 1}
    s, t, r = ({p: 1} for p in [(1, 0, 2), (0, 2, 1), (2, 1, 0)])
    alt = {p: (-1)**sum(p[i] > p[j] for i, j in combinations(range(3), 2))
           for p in permutations(range(3))}
    X, Y, Z = sub(I, s), sub(I, t), sub(I, r)
    A = add((1, mul(t, X)), (1, mul(s, Y)))
    require(sub(mul(A, A), mul(Z, Z)) == add((2, alt)), "triangle identity")
    require(sub(mul(mul(X, Y), X), X) == alt, "triangle equality relation")

    for b in range(2, 6):
        I = {tuple(range(b+1)): 1}
        s = {tuple(range(b-1)) + (b, b-1): 1}
        P = {p+(b,): 1 for p in permutations(range(b))}
        T = add((1, P), (1, mul(mul(s, P), s)))
        U = mul(T, sub(I, s))
        require(U and mul(T, U) == add(((b+1)*factorial(b-1), U)), "paired identity")
    print("group algebra: both three-site identities and paired blocks b=2..5 PASS")


def eleven():
    n = 11
    items = [(B, 1) for k in (4, 5) for B in combinations(sites(n), k)
             if max(B) - min(B) <= k]
    nums = [610, 261, 653, 217, 653, 217, 653, 261, 610]
    items += [((i, i+1, i+2), Q(v, 20)) for i, v in enumerate(nums, 1)]
    w = rates(n, items)
    require(len(w) == 69 and order_test(n, w, chain(n)), "eleven-site rates")
    K = tag(n, w)
    M = differences(K)
    require(irreducible(M) and all(sum(row) == -10 for row in M), "gradient matrix")
    for i, row in enumerate(M):
        for j in range(n):
            require(K[i+1][j] - K[i][j] == (row[j-1] if j else 0)
                    - (row[j] if j < n-1 else 0), "intertwining")
    require([sum(v*(j-6) for j, v in enumerate(row, 1)) for row in K]
            == [-10*(i-6) for i in sites(n)], "tag mode")
    check_gap(K, 10, 1)
    print("n=11  blocks=69  order=PASS  DK=MD  M irreducible  M*1=-10*1")
    print("tag gap=10 (simple)  collective gap=10 by theorem only  no 11! matrix")
    bad = dict(w)
    bad[frozenset((1, 2, 3, 5))] += 1
    require(not order_test(n, bad, chain(n)), "perturbed rate accepted")
    print("negative: asymmetric interior rate increase rejected")


def five():
    n = 5
    items = [(B, 1) for B in combinations(sites(4), 3)]
    items += [((1, 2, 3), 3), ((2, 3, 4, 5), 2)]
    items += [((i, i+1), v) for i, v in enumerate((26, Q(112, 3), 44, 34), 1)]
    w = rates(n, items)
    K = tag(n, w)
    require(order_test(n, w, chain(n)) and irreducible(differences(K)), "five-site order")
    check_gap(K, 10, 1)
    _, L = full(n, w)
    check_gap(L, 10, 4)
    print("n=5   total order    exact gaps=10,10  multiplicities=1,4  full size=120")

    items = [(B, 3 if 1 in B else 1) for B in combinations(sites(4), 3)]
    items += [((4, 5), Q(38, 21)), ((1, 2), 2), ((1, 3), 2)]
    w = rates(n, items)
    require(order_test(n, w, {1: 1, 2: 1, 3: 1, 4: 2, 5: 3}), "poset")
    require(not any(order_test(n, w, dict(enumerate(p, 1))) for p in permutations(sites(n))),
            "an unexpected total order works")
    check_gap(tag(n, w), 1, 1)
    _, L = full(n, w)
    check_gap(L, 1, 4)
    print("n=5   partial order  exact gaps=1,1    multiplicities=1,4  full size=120")
    print("negative: all 120 total orders rejected for the partial-order example")
    print("negative: every tested gap plus 1/100 rejected")


def four():
    w = rates(4, [((1, 3, 4), 3), ((1, 2), 2), ((2, 3), 2), ((2, 4), 2)])
    require(not order_test(4, w, chain(4)), "bad system accepted in given order")
    M = differences(tag(4, w))
    require(all(M[i][j] == -4*(i == j) for i in range(3) for j in range(3)), "scalar")
    states, L = full(4, w)
    f = [int(p[:2] == (1, 4)) for p in states]
    image = [sum(a*b for a, b in zip(row, f)) for row in L]
    swap = {2: 3, 3: 2}
    require(all(f[i] == f[states.index(tuple(swap.get(x, x) for x in p))]
                for i, p in enumerate(states)), "initial symmetry")
    a = image[states.index((1, 2, 3, 4))]
    b = image[states.index((1, 3, 2, 4))]
    require((a, b) == (1, Q(1, 2)), "failure witness")
    print("negative: M=-4I alone fails gradient comparison  Lf values=1,1/2")


if __name__ == "__main__":
    local_identities()
    eleven()
    five()
    four()
    print("PASS (supplementary exact checks, not an official checker)")
