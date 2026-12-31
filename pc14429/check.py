"""Finite algebra checks for PC-14429. Standard library only."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial


def require(ok, label):
    if not ok:
        raise ValueError(label)


def rejects(label, operation):
    try:
        operation()
    except ValueError as err:
        require(str(err) == label, "unexpected rejection")
        print("PASS negative |", label)
    else:
        raise AssertionError("missed negative control")


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def eliminate(a):
    n = len(a)
    rows = [list(map(F, row)) + e for row, e in zip(a, eye(n))]
    det = F(1)
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        require(pivot is not None, "singular input")
        if i != pivot:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            det = -det
        y = rows[i][i]
        det *= y
        rows[i] = [v/y for v in rows[i]]
        for j in range(n):
            x = rows[j][i]
            if j != i and x:
                rows[j] = [v-x*w for v, w in zip(rows[j], rows[i])]
    return det, [row[n:] for row in rows]


def block(a, b, q):
    # Matrix over Q[t]/(t^2+q) represented by real rational blocks.
    return ([x+[-q*v for v in y] for x, y in zip(a, b)]
            + [y+x for x, y in zip(a, b)])


def qdet(a, b, q):
    # Independent row-subset expansion of det(a+t*b).
    n = len(a)
    out = [F(0), F(0)]
    for mask in range(1 << n):
        rows = [b[j] if mask >> j & 1 else a[j] for j in range(n)]
        try:
            value = eliminate(rows)[0]
        except ValueError as err:
            require(str(err) == "singular input", "expansion failure")
            continue
        k = bin(mask).count("1")
        out[k % 2] += value*(-q)**(k//2)
    return out


def edge(x, y):
    return min(x, y), max(x, y)


def switch(n, d, edges, v):
    require(n > d >= 3 and n*d % 2 == 0, "degree or parity")
    require(all(0 <= x < y < n for x, y in edges), "simple graph")
    require(all(sum(i in e for e in edges) == d for i in range(n)), "regularity")
    require(len(v) >= 4 and len(v) % 2 == 0 and len(set(v)) == len(v),
            "repeated endpoint")
    pairs = {edge(x, y) for x, y in zip(v[::2], v[1::2])}
    require({edge(x, y) for x, y in combinations(v, 2)} & edges == pairs,
            "induced matching")
    w = list(v)
    w[1], w[3] = w[3], w[1]
    return ((edges - pairs) | {edge(x, y) for x, y in zip(w[::2], w[1::2])}, w)


def compute(n, d, edges, v):
    m = len(v)
    q = d-1
    D, inv = eliminate([[int(edge(i, j) in edges) for j in range(n)]
                        for i in range(n)])
    # I - iK = I + t*b with t = i*sqrt(q).
    b = [[(int(i ^ 1 == j)-d*inv[x][y])/q
          for j, y in enumerate(v)] for i, x in enumerate(v)]
    bminus = [[-x for x in row] for row in b]
    den = block(eye(m), b, q)
    U = mul(block(eye(m), bminus, q), eliminate(den)[1])
    P = [D*x/2**m for x in qdet(eye(m), b, q)]
    f0 = [[U[i][j]+int(i == j) for j in range(m)] for i in range(m)]
    f1 = [row[:m] for row in U[m:]]
    a, c = qdet(f0, f1, q)
    require([P[0]*a-q*P[1]*c, P[0]*c+P[1]*a] == [D, 0], "D = P F")
    return D, U, P


def transport(U, d, sign=1):
    m, q = len(U)//2, d-1
    h2 = [[F(int(i == j)-int(i ^ 2 == j) if i < 4 else 0)
           for j in range(m)] for i in range(m)]
    C = [[int(i == j)-h2[i][j]/d for j in range(m)] for i in range(m)]
    S = [[sign*h2[i ^ 1][j]/d for j in range(m)] for i in range(m)]
    W = block(C, S, q)
    result = mul(mul(W, U), W)
    ix = list(range(2*m))
    for i in [0, m]:
        ix[i+1], ix[i+3] = ix[i+3], ix[i+1]
    return [[result[i][j] for j in ix] for i in ix]


def check_example(n, d, v, edges, target):
    edges = set(edges)
    new, w = switch(n, d, edges, v)
    require(switch(n, d, new, w) == (edges, v), "involution")
    D, U, P = compute(n, d, edges, v)
    D1, U1, P1 = compute(n, d, new, w)
    require((D, D1) == target and D*D1 < 0, "determinants")
    require(P == P1 and U1 == transport(U, d), "switch formula")
    print(f"PASS n={n} d={d} m={len(v)} | det {D} -> {D1} | involution, P, U, D = P F")
    if d == 3:
        rejects("wrong phase", lambda: require(U1 == transport(U, d, -1), "wrong phase"))
        rejects("repeated endpoint", lambda: switch(n, d, edges, [3, 4, 3, 4]))
        rejects("induced matching", lambda: switch(n, d, edges, [0, 1, 3, 4]))
        rejects("degree or parity", lambda: switch(11, d, edges, v))


def check_pivots():
    # Direct moments of sum of squared Gaussian coordinates vs beta moments.
    coeff = [1]+[0]*8
    for j in range(1, 17):
        coeff = [sum(coeff[k-r]*comb(2*r, r) for r in range(k+1)) for k in range(9)]
        if j == 1:
            continue
        beta = F(1)
        for k in range(1, 9):
            beta *= F(2*k, j+2*k-1)
            moment = F(factorial(k)**2*coeff[k]*factorial(j-1), factorial(j+2*k-1))
            require(moment == beta, "pivot moments")
    print("PASS 120 exact beta moment identities | j=2..16 k=1..8")


if __name__ == "__main__":
    check_example(12, 3, [3, 4, 11, 8, 5, 9],
                  [(0,1),(0,3),(0,10),(1,5),(1,11),(2,4),(2,9),(2,10),(3,4),
                   (3,10),(4,6),(5,7),(5,9),(6,8),(6,11),(7,8),(7,9),(8,11)],
                  (9, -108))
    check_example(13, 4, [10, 11, 4, 6],
                  [(0,1),(0,2),(0,7),(0,12),(1,2),(1,3),(1,9),(2,4),(2,11),
                   (3,4),(3,5),(3,12),(4,5),(4,6),(5,6),(5,7),(6,7),(6,8),
                   (7,11),(8,9),(8,10),(8,12),(9,10),(9,11),(10,11),(10,12)],
                  (48, -44))
    check_example(14, 5, [1, 3, 7, 9],
                  [(0,2),(0,3),(0,7),(0,12),(0,13),(1,2),(1,3),(1,8),(1,10),
                   (1,13),(2,3),(2,4),(2,9),(3,4),(3,5),(4,5),(4,6),(4,11),
                   (5,6),(5,7),(5,12),(6,7),(6,8),(6,13),(7,8),(7,9),(8,9),
                   (8,10),(9,10),(9,11),(10,11),(10,12),(11,12),(11,13),(12,13)],
                  (-740, 435))
    rejects("singular input", lambda: eliminate([[1, 1], [1, 1]]))
    check_pivots()
    print("All finite checks passed. No asymptotic theorem is machine-certified.")
