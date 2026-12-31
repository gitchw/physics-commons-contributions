"""PC-13031. Exact cubic rank certificate and supplemental tests. Python 3.9+."""

from itertools import combinations_with_replacement as cwr, product
from math import prod, comb

p = 1009


def mm(a, b):
    return [[sum(x * y for x, y in zip(u, v)) % p for v in zip(*b)] for u in a]


def mv(a, b):
    return [sum(x * y for x, y in zip(u, b)) % p for u in a]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def reduce_rows(a, w):
    a = [r[:] for r in a]
    t = 0
    for j in range(w):
        k = next((k for k in range(t, len(a)) if a[k][j] % p), None)
        if k is None:
            continue
        a[t], a[k] = a[k], a[t]
        inv = pow(a[t][j], -1, p)
        a[t] = [(v * inv) % p for v in a[t]]
        for i in range(len(a)):
            if i != t and a[i][j]:
                c = a[i][j]
                a[i] = [(v - c * u) % p for u, v in zip(a[t], a[i])]
        t += 1
    return t, a


def inverse(a):
    n = len(a)
    t, M = reduce_rows([u + v for u, v in zip(a, eye(n))], n)
    if t != n:
        return
    return [row[n:] for row in M]


def makeF(A, C):
    n = len(A)
    return [
        [(a, (i, j, j)) for j, a in enumerate(row)]
        + [
            (row[j] * C[j][k], (i, j, k))
            for j in range(n)
            for k in range(j + 1, n)
            if C[j][k]
        ]
        for i, row in enumerate(A)
    ]


def jet(terms, x, indices):
    n = len(indices)
    val = 0
    D = [0] * n
    B = [[0] * n for i in indices]
    for a, t in terms:
        val += a * prod(x[i] for i in t)
        for j, c in enumerate(t):
            if c not in indices:
                continue
            u = t[:j] + t[j + 1 :]
            k = indices.index(c)
            D[k] += a * prod(x[i] for i in u)
            for h, b in enumerate(u):
                if b in indices:
                    B[k][indices.index(b)] += a * prod(x[i] for i in u[:h] + u[h + 1 :])
    return val % p, [b % p for b in D], [[b % p for b in row] for row in B]


def trace(A):
    return sum(A[i][i] for i in range(len(A))) % p


def dot(A, B):
    return sum(a * b for row, col in zip(A, zip(*B)) for a, b in zip(row, col)) % p


def jac_rows(F, x, d):
    m = len(x)
    n = m - 1
    s = max(i for i, z in enumerate(x) if z)
    assert x[s] == 1
    indices = [i for i in range(m) if i != s]
    assert jet(F[s], x, indices)[0] != 0
    data = [jet(F[i] + [(-a, t + (i,)) for a, t in F[s]], x, indices) for i in indices]
    assert all(v == 0 for v, _, _ in data)
    M = [row for _, row, _ in data]
    U = inverse(M)
    T = trace(M)
    assert U and T
    powers = [eye(n)]
    for k in range(n):
        powers.append(mm(M, powers[-1]))
    rows = [[] for k in range(2, n + 1)]
    for j in range(m):
        for t in cwr(range(m), d):
            H = [
                jet(
                    [(1, t)] if i == j else [(-1, t + (i,))] if j == s else [],
                    x,
                    indices,
                )
                for i in indices
            ]
            dx = mv(U, [-v for v, _, _ in H])
            B = [
                [(z + b) % p for z, b in zip(h, mv(q, dx))]
                for (_, h, _), (_, _, q) in zip(H, data)
            ]
            for k, row in enumerate(rows, 2):
                row.append(
                    (T * dot(powers[k - 1], B) - trace(powers[k]) * trace(B)) % p
                )
    return rows


A = [[14, 26, 15, 21], [7, 11, 5, 30], [5, 15, 19, 11], [21, 18, 16, 21]]
C = [[0, 2, 5, 7], [0, 0, 3, 1], [0, 0, 0, 7], [0, 0, 0, 0]]


def quadratic(m):
    A = [[1 if i == j else 2 + i * m + j for j in range(m)] for i in range(m)]
    F = [[(a, (i, j)) for j, a in enumerate(row)] for i, row in enumerate(A)]
    points = []
    for mask in range(1, 1 << m):
        S = [j for j in range(m) if mask >> j & 1]
        U = inverse([[A[i][j] for j in S] for i in S])
        x = [0] * m
        for i, row in zip(S, U):
            x[i] = sum(row) % p
        assert all(x[i] for i in S)
        points.append([y * pow(x[S[-1]], -1, p) % p for y in x])
    rows = [row for x in points for row in jac_rows(F, x, 2)]
    result = rank(rows)
    assert result == m * comb(m + 1, 2) - m * m - m
    print("quadratic m=%d, %d points, rank=%d" % (m, len(points), result))


# The simple points alone suffice. The proof does not need all 40 points.
POINTS = [
    [1, 0, 0, 0],
    [0, 1, 0, 0],
    [445, 1, 0, 0],
    [562, 1, 0, 0],
    [0, 0, 1, 0],
    [859, 0, 1, 0],
    [145, 0, 1, 0],
    [0, 798, 1, 0],
    [0, 208, 1, 0],
    [365, 554, 1, 0],
    [540, 554, 1, 0],
    [156, 452, 1, 0],
    [953, 452, 1, 0],
    [1002, 0, 0, 1],
    [920, 11, 0, 1],
    [60, 11, 0, 1],
    [0, 0, 613, 1],
    [0, 0, 389, 1],
    [668, 0, 426, 1],
    [222, 0, 426, 1],
    [0, 602, 788, 1],
    [0, 60, 788, 1],
    [234, 977, 552, 1],
    [90, 977, 552, 1],
    [798, 393, 552, 1],
    [694, 393, 552, 1],
    [584, 189, 450, 1],
    [817, 189, 450, 1],
    [83, 478, 450, 1],
    [740, 478, 450, 1],
]


def rank(M):
    return reduce_rows(M, len(M[0]))[0]


def cubic(x):
    # Independent unexpanded homogeneous evaluation.
    y = [
        x[i] * (x[i] + sum(C[i][j] * x[j] for j in range(i + 1, 4))) % p
        for i in range(4)
    ]
    return [a * b % p for a, b in zip(x, mv(A, y))]


def add(x, z, scale=1):
    return [(a + scale * b) % p for a, b in zip(x, z)]


def centered(x, y):
    return [a * ((p + 1) // 2) % p for a in add(x, y, -1)]


def deriv(f, x):
    # Exact symmetric differences for a homogeneous cubic.
    cols = [add(centered(f(add(x, e)), f(add(x, e, -1))), f(e), -1) for e in eye(4)]
    return [list(row) for row in zip(*cols)]


def homogeneous_rows(x):
    # Keep the eigenvalue of the lift fixed and let all four coordinates move.
    lam = cubic(x)[max(i for i, t in enumerate(x) if t)]
    assert lam and all((a - lam * b) % p == 0 for a, b in zip(cubic(x), x))
    K = [add(row, e, -lam) for row, e in zip(deriv(cubic, x), eye(4))]
    U = inverse(K)
    assert U
    radial = 2 * lam % p
    T = (trace(K) - radial) % p
    assert T
    # Second elementary symmetric function after removing the radial eigenvalue.
    s2 = (
        sum(K[i][i] * K[j][j] - K[i][j] * K[j][i] for i in range(4) for j in range(i))
        - radial * T
    ) % p
    rows = [[], []]
    for i in range(4):
        for t in cwr(range(4), 3):

            def H(z):
                w = [0] * 4
                w[i] = prod(z[j] for j in t) % p
                return w

            dx = mv(U, [-a for a in H(x)])
            plus, minus = deriv(cubic, add(x, dx)), deriv(cubic, add(x, dx, -1))
            E = [add(a, centered(b, c)) for a, b, c in zip(deriv(H, x), plus, minus)]
            dT = trace(E)
            ds2 = (
                sum(
                    K[i][i] * E[j][j]
                    + E[i][i] * K[j][j]
                    - K[i][j] * E[j][i]
                    - E[i][j] * K[j][i]
                    for i in range(4)
                    for j in range(i)
                )
                - radial * dT
            )
            rows[0].append((T * ds2 - 2 * s2 * dT) % p)
            # Logarithmic differential of det(K)/(radial*T^3).
            rows[1].append((T * trace(mm(U, E)) - 3 * dT) % p)
    return rows


def exact_minor(rows):
    # Integer determinant using fraction-free elimination with row exchanges.
    cols = list(range(39)) + [
        40,
        41,
        42,
        43,
        44,
        46,
        50,
        52,
        60,
        61,
        62,
        64,
        65,
        70,
        71,
    ]
    M = [[row[j] for j in cols] for row in rows[:54]]
    prev = sign = 1
    for i in range(53):
        if M[i][i] == 0:
            j = next(j for j in range(i + 1, 54) if M[j][i])
            M[j], M[i] = M[i], M[j]
            sign = -sign
        pivot = M[i][i]
        for j in range(i + 1, 54):
            for k in range(i + 1, 54):
                M[j][k], rem = divmod(pivot * M[j][k] - M[j][i] * M[i][k], prev)
                assert rem == 0
        prev = pivot
    return sign * M[-1][-1] % p


def cubic_certificate():
    assert len(POINTS) == len(set(map(tuple, POINTS))) == 30
    F = makeF(A, C)
    R = [row for x in POINTS for row in jac_rows(F, x, 3)]
    assert len(R) == 60 and all(len(row) == 80 for row in R)
    assert rank(R) == 54
    print("cubic m=4, 30 distinct simple chart roots, 60x80 matrix, rank=54")
    assert exact_minor(R) == 13
    print("integer elimination: 54x54 minor = 13 modulo 1009")
    Q = [row for x in POINTS for row in homogeneous_rows(x)]
    assert rank(Q) == rank(R + Q) == 54
    assert all(
        rank(R[i : i + 2] + Q[i : i + 2]) == rank(R[i : i + 2]) == rank(Q[i : i + 2])
        for i in range(0, 60, 2)
    )
    print(
        "homogeneous coefficient check: rank=54, stacked rank=54, 30/30 row spans agree"
    )
    x = [0, 0, 0, 1]
    data = [
        jet(F[i] + [(-a, t + (i,)) for a, t in F[3]], x, [0, 1, 2]) for i in range(3)
    ]
    M = [d for _, d, _ in data]
    assert all(v == 0 for v, _, _ in data) and M == [
        [0, 0, 0],
        [0, 9, 0],
        [0, 0, p - 10],
    ]
    assert inverse(M) is None
    print("negative: last axis has singular fixed equations diag(0,9,-10), excluded")
    assert rank(R[:52]) < 54
    print(
        "negative: first 26 chart points alone cannot certify 54, rank=%d"
        % rank(R[:52])
    )


def exponents(m, d):
    for t in cwr(range(m), d):
        yield tuple(t.count(i) for i in range(m))


def shadows(m, r):
    # Enumerate actual multiples without using inclusion-exclusion.
    U = sorted(exponents(m, r - 1), reverse=True)[:4]

    def shadow(k, degree):
        return {
            tuple(a + b for a, b in zip(u, v))
            for u in U[:k]
            for v in exponents(m, degree)
        }

    a, b, c, e = [comb(m + j - 1, j) for j in (r + 1, r, r - 1, r - 2)]
    assert len(shadow(2, r + 1)) == 2 * a - b
    assert len(shadow(3, r + 1)) == 3 * a - 3 * b + c
    top = {u for u in shadow(4, r + 1) if max(u) <= r}
    low = shadow(4, 1)
    assert len(top) == 4 * a - 6 * b + 3 * c - e - 7 * m + 16
    assert len(low) == 4 * m - 6 and len(top) + len(low) > 3 * b - 3
    print(
        "shadow m=%d r=%d: top=%d low=%d sum=%d vs %d"
        % (m, r, len(top), len(low), len(top) + len(low), 3 * b - 3)
    )


def character_tests(m, r):
    # Conjugate each support representative to its indicator vector. Keep
    # full chart derivatives and isolate characters by their column indices.
    d = r + 1
    A = [[1 if i == j else 2 + i * m + j for j in range(m)] for i in range(m)]
    blocks = {}
    for col, (i, t) in enumerate(product(range(m), cwr(range(m), d))):
        if len(set(t)) == 1 or (t.count(i) == 1 and len(set(t)) == 2):
            continue
        v = [t.count(j) - (i == j) for j in range(m)]
        q = tuple(a % r for a in v)
        blocks.setdefault(q, []).append((col, [a // r for a in v]))
    matrices = {q: [] for q in blocks}
    for mask in range(1, 1 << m):
        S = [j for j in range(m) if mask >> j & 1]
        if len(S) < 2:
            continue
        U = inverse([[A[i][j] for j in S] for i in S])
        u = [1] * m
        for i, row in zip(S, U):
            u[i] = sum(row) % p
        assert all(u)
        F = [
            [(a * u[j] % p, (i,) + (j,) * r) for j, a in enumerate(row)]
            for i, row in enumerate(A)
        ]
        x = [int(i in S) for i in range(m)]
        rows = jac_rows(F, x, d)
        for q, block in blocks.items():
            if any(q[j] for j in range(m) if j not in S):
                continue
            factors = [prod(pow(y, b, p) for y, b in zip(u, v)) % p for col, v in block]
            matrices[q].extend(
                [
                    [row[col] * scale % p for (col, v), scale in zip(block, factors)]
                    for row in rows
                ]
            )
    gaps = [
        len(block) - int(sum(q) == r) - rank(matrices[q]) for q, block in blocks.items()
    ]
    assert min(gaps) == 0
    print(
        "chart tests m=%d r=%d: %d characters, missing ranks=%d"
        % (m, r, len(blocks), sum(gaps))
    )
    return sum(gaps)


def boundary():
    # On the coordinate power map, simple fixed points need not pass the rank test.
    # In P^2, degree 2, a support of size 2 even has zero shifted trace.
    F = [[(1, (i, i))] for i in range(3)]
    x = [1, 1, 0]
    M = [jet(F[i] + [(-1, (1, 1, i))], x, [0, 2])[1] for i in (0, 2)]
    assert inverse(M) and trace(M) == 0
    print("negative: quadratic power map at [1,1,0] is simple with zero shifted trace")

    # Cubic power map has a nonzero expression of rank at most three vanishing at every fixed lift.
    # PQ - R^2 = x0^3*x1 - x0*x1^3, with P=x0*x1, Q=x0^2+x0*x1-x1^2, R=x0*x1.
    def h(x):
        a, b = x[:2]
        P, Q, R = a * b, a * a + a * b - b * b, a * b
        return P * Q - R * R

    grid = list(product((-1, 0, 1), repeat=4))
    assert all(all(z**3 == z for z in x) and h(x) == 0 for x in grid)
    assert h((2, 1, 0, 0)) == 6
    print("negative: cubic power map violates Fact 2 on all 81 affine grid points")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O, assertions are required")
    assert all(p % j for j in range(2, 32))
    print("Arithmetic modulo 1009 for ranks, integers for counts and grid")
    cubic_certificate()
    for m in (3, 4, 5):
        quadratic(m)
    for m, r in ((4, 2), (5, 3), (6, 4), (7, 5), (8, 6), (8, 4)):
        shadows(m, r)
    assert character_tests(4, 2) == 2
    assert character_tests(5, 2) == 0
    assert character_tests(5, 3) == 0
    boundary()
    print("PASS: local certificate and examples only. No official machine checker.")
