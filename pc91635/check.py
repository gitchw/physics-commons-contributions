"""PC-91635. Exact finite identities and independent floating-point stress tests.
Run python -B check.py with NumPy available. This is not a certification of the
infinite family of block inequalities. See proof.md and reduction.md.
"""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as F
from itertools import combinations, product, permutations
from collections import defaultdict
import numpy as np

I = range(3)
PAIRS = list(combinations(I, 2))
rng = np.random.default_rng(91635)
tol = 3e-10


def check(condition, why):
    if not condition:
        raise ArithmeticError(why)


def mat(m, n):
    return rng.normal(size=(m, n)) + 1j * rng.normal(size=(m, n))


def same(x, y, why):
    check(np.max(np.abs(x - y)) < tol, why)


def entropy(a):
    same(a, a.conj().T, "state Hermiticity")
    w = np.linalg.eigvalsh(a)
    check(w.min() >= -tol and abs(w.sum() - 1) <= tol, "state spectrum")
    w = w[w > 1.e-14]
    return -np.dot(w, np.log(w))


def ent_block(y):
    a = y @ y.conj().T
    t = np.trace(a).real
    return 0.0 if t == 0 else t * entropy(a / t)


def exact_test(T, c, k):
    # T is column stochastic. c gives nonnegative magnitudes keyed by i < j.
    check(all(sum(T[i][j] for i in I) == 1 for j in I), "TP")
    check(all(min(row) >= 0 for row in T), "nonnegative")
    check(all(0 <= c[i, j] and c[i, j]**2 <= T[i][j]*T[j][i]
              for i, j in PAIRS), "CP")
    target2 = sum(T[i][k]**2 for i in I)
    target3 = T[0][k]*T[1][k]*T[2][k]
    quad, cub = defaultdict(F), defaultdict(F)
    for i, j in product(I, repeat=2):
        quad[tuple(sorted((i, j)))] += target2 - sum(row[i]*row[j] for row in T)
    for i, j in PAIRS:
        quad[i, j] -= 2*c[i, j]**2
    for i, j, l in product(I, repeat=3):
        cub[tuple(sorted((i, j, l)))] += T[0][i]*T[1][j]*T[2][l] - target3
    for i, j in PAIRS:
        for l in I:
            cub[tuple(sorted((i, j, l)))] -= c[i, j]**2*T[3-i-j][l]
    cub[0, 1, 2] -= 2*c[0, 1]*c[0, 2]*c[1, 2]
    return min(quad.values()) >= 0 and (target3 == 0 or min(cub.values()) >= 0)


def symmetric(a):
    return [[1-2*a if i == j else a for j in I] for i in I]


def absolute(d):
    return {pair: d for pair in PAIRS}


def exact_checks():
    a, b, d = F(5, 12), F(1, 6), F(1, 4)
    check(exact_test(symmetric(a), absolute(d), 0), "full-rank example")
    check(a-d == b and b > 0 and b*b-d*d == -F(5, 144), "NPT minor")
    n = 0
    for v in product(range(6), repeat=3):
        T = [[F(0) for j in I] for i in I]
        for j in I:
            T[(j+1)%3][j] = F(v[j], 5)
            T[(j+2)%3][j] = 1-F(v[j], 5)
        c = {(i, j): min(T[i][j], T[j][i]) for i, j in PAIRS}
        k = max(I, key=lambda j: sum(row[j]**2 for row in T))
        check(exact_test(T, c, k), "zero diagonal")
        n += 1
    print(f"PASS exact tests: {n} zero-diagonal tables and rank-9 example, NPT minor -5/144")
    try:
        exact_test(symmetric(a), absolute(F(1, 2)), 0)
    except ArithmeticError as e:
        check(str(e) == "CP", "bad negative control")
    else:
        raise ArithmeticError("accepted non-CP map")
    check(not exact_test(symmetric(F(1, 3)), absolute(F(1, 3)), 0),
          "uniform countertest should be inconclusive")
    check(F(2, 3) > F(16, 27), "strict determinant gap")
    print("PASS controls: non-CP rejected, uniform positive cycle inconclusive, strict sign gap")


def signed_compress(y):
    # y[i][j] is a block in a 3 by 6 table, with the last three private.
    x = np.block(y)
    norm = np.linalg.norm(x)
    x /= norm
    l = np.array([[np.linalg.norm(z)/norm for z in row] for row in y])
    for j in I:
        l[(j+1)%3, j] *= -1
    inside = sum(ent_block(z/norm) for row in y for z in row)
    return entropy(x @ x.conj().T) - entropy(l @ l.T) - inside


def block_trials():
    n = 0
    for m, r in [(1, 1), (2, 3), (3, 2), (4, 4)]:
        for k in range(90):
            y = [[np.zeros((m, r), complex) for _ in range(6)] for i in I]
            for i in I:
                for j in list(I) + [3+i]:
                    if i == j or (k % 4 == 0 and rng.random() < 0.35):
                        continue
                    y[i][j] = mat(m, r)*10**rng.uniform(-5 if k % 3 else -1, 1)
            if not np.linalg.norm(np.block(y)):
                y[0][3] = mat(m, r)
            check(signed_compress(y) >= -tol, "nine-block bound")
            n += 1
    # Equality with a common rectangular block and three nonzero private columns.
    v = mat(3, 5)
    y = [[v*(1+i+j)*(-1 if i == (j+1)%3 else 1)
          if (j < 3 and j != i) or j == i+3 else v*0 for j in range(6)] for i in I]
    check(abs(signed_compress(y)) < tol, "nine-block equality")
    # The opposite sign choice would wrongly bound the skew matrix from below.
    u = np.ones((3, 3))-np.eye(3)
    w = u.copy()
    for j in I:
        w[(j+1)%3, j] *= -1
    check(entropy(w @ w.T/6) + 0.17 < entropy(u @ u.T/6), "wrong-sign control")
    print(f"PASS nine blocks: {n} tests, common-block equality and wrong-sign control")


def channel(T, C):
    # Choi matrix in input-output order, diagonalized independently of the proof.
    J = np.diag(T.T.reshape(-1)).astype(complex)
    for i, j in permutations(I, 2):
        J[3*j+i, 3*i+j] = C[i, j]
    w, v = np.linalg.eigh(J)
    check(w.min() >= -tol, "Choi positivity")
    K = [np.sqrt(x)*z.reshape(3, 3).T for x, z in zip(w, v.T) if x > 1.e-14]
    same(sum(k.conj().T @ k for k in K), np.eye(3), "Kraus TP")
    return K, J


def apply(K, rho):
    return sum(k @ rho @ k.conj().T for k in K)


def direct(T, C, x):
    # Action on a single state from the matrix-unit definition.
    return np.diag(T @ np.diag(x)) + C*x.T


def sample_partner(d):
    z = mat(3*d, 3)
    u = np.linalg.qr(z)[0]
    return list(u.reshape(d, 3, 3))



def alignment(T, C, x, partner, output):
    # Assemble a purification in the proof's order without diagonalizing Choi.
    Y = [np.column_stack([k @ v for k in partner]) for v in x]
    b = np.zeros((3, 3))
    width = 3*len(partner)
    z = [[np.zeros((3, width), complex) for _ in range(6)] for _ in I]
    for i, j in PAIRS:
        l = 3-i-j
        limit = np.sqrt(T[i, j]*T[j, i])
        if limit > 0:
            for r, s in [(i, j), (j, i)]:
                b[r, s] = T[r, s]*abs(C[i, j])/limit
                z[r][l][:, :len(partner)] = np.sqrt(b[r, s])*Y[s]
            z[i][l] *= np.exp(1j*np.angle(C[i, j]))
    for i in I:
        z[i][3+i] = np.column_stack([np.sqrt(max(0, T[i, j]-b[i, j]))*Y[j] for j in I])
    Z = np.block(z)
    same(Z @ Z.conj().T, output, "independent array assembly")
    check(signed_compress(z) >= -tol, "block compression at channel output")


def scalar_trials():
    # Check (6) as a quadratic form in all six real symmetric directions.
    basis = []
    for i, j in list(PAIRS) + [(k, k) for k in I]:
        a = np.zeros((3, 3))
        a[i, j] = a[j, i] = 1
        basis.append(a)
    for _ in range(200):
        L = np.zeros((3, 6))
        for t, (i, j) in enumerate(PAIRS):
            L[i, t], L[j, t] = np.exp(rng.uniform(-3, 1, 2))*[1, -1]
            L[t, 3+t] = np.exp(rng.uniform(-3, 1))
        L /= np.linalg.norm(L)
        w, v = np.linalg.eigh(L @ L.T)
        logR = (v * np.log(w)) @ v.T
        m = np.diag(w)
        for i, j in PAIRS:
            m[i, j] = m[j, i] = (w[i]-w[j])/(np.log(w[i])-np.log(w[j]))
        B = np.array([v.T @ a @ v for a in basis])
        gap = np.einsum("ijk,ljk,jk->il", B, B, m)
        for t, col in enumerate(L.T):
            weight = col @ col
            d = col / np.sqrt(weight)
            r = np.array([d @ a @ d for a in basis])
            gap -= weight*np.outer(r, r)
            if t < 3:
                i, j = PAIRS[t]
                perp = np.zeros(3)
                perp[i], perp[j] = -d[j], d[i]
                u = 2*abs(d[i]*d[j])
                s = np.array([perp @ a @ d for a in basis])
                gap -= weight*u/(u-logR[i, j])*np.outer(s, s)
        check(np.linalg.eigvalsh(gap).min() >= -tol, "six-column curvature")
    print("PASS 200 full quadratic-form tests of the column estimate")


def graph_checks():
    rows = ("ABU", "CDV", "EFW")
    cols = ("AC", "BE", "DF", "U", "V", "W")
    vertices = set("".join(rows))
    links = {a+b for group in rows+cols for a, b in combinations(group, 2)}
    degree = [sum(ch in e for e in links) for ch in vertices]
    check(len(links) == 12 and max(degree) == 3, "degree")
    tree = links - {"BU", "DV", "FW", "DF"}
    seen = {"A"}
    for _ in vertices:
        for e in tree:
            if seen.intersection(e):
                seen.update(e)
    check(seen == vertices and len(tree) == 8, "tree")
    print("PASS link graph: 12 links, maximum degree 3, 8 tree links, 1 closing column")


def channel_trials():
    count = 0
    for case in range(5):
        for step in range(48):
            T = rng.random((3, 3))
            if case == 1:
                np.fill_diagonal(T, 0)
            if case == 2:
                T = np.array(symmetric(5/12))
            if case == 3:
                T = np.array(symmetric(1/3))
            T /= T.sum(axis=0)
            C = np.zeros((3, 3), complex)
            for i, j in PAIRS:
                bnd = np.sqrt(T[i, j]*T[j, i])
                t = bnd * (rng.random() if step % 2 else 1)
                if case == 0:
                    z = -t*np.exp(1j*(i-j)*0.72)
                elif case == 2:
                    z = (-1 if step % 2 else 1)*0.25
                elif case == 3:
                    z = 1/3
                else:
                    z = t*np.exp(1j*rng.uniform(-np.pi, np.pi))
                C[i, j], C[j, i] = z, z.conjugate()
            K, J = channel(T, C)
            if case == 2:
                check(len(K) == 9, "rank-nine example")
                pt = J.reshape(3, 3, 3, 3).transpose(2, 1, 0, 3).reshape(9, 9)
                check(np.linalg.eigvalsh(pt)[0] < -0.08, "NPT")
            L = sample_partner([1, 2, 3, 6, 9][step % 5])
            x = mat(3, 3)
            if step % 12 == 0:
                x = np.eye(3, dtype=complex)
            if step % 12 == 1:
                x[1:] = 0
            x /= np.linalg.norm(x)
            p = np.sum(abs(x)**2, axis=1)
            root = np.sqrt(p)
            y = np.outer(root, root)
            minus = direct(T, -np.abs(C), y)
            actual = direct(T, C, y)
            same(apply(K, y), actual, "orientation")
            v = x.reshape(-1)
            rho = np.outer(v, v.conj())
            output = apply([np.kron(k, l) for k in K for l in L], rho)
            alignment(T, C, x, L, output)
            branch = sum(p[j]*entropy(apply(L, np.outer(x[j], x[j].conj())/p[j]))
                         for j in I if p[j] > 0)
            check(entropy(output) >= entropy(minus) + branch - tol, "joint bound")
            if case == 0:
                same(entropy(actual), entropy(minus), "cycle gauge")
            if case in (1, 2):
                check(entropy(minus) >= min(entropy(np.diag(a)) for a in T.T) - tol,
                      "column minimum")
            if case == 3:
                check(entropy(actual) > entropy(direct(T, -np.abs(C), np.ones((3, 3))/3)) + 0.001,
                      "inconclusive case")
            if case == 2 and step % 12 == 1:
                same(entropy(output), entropy(minus)+branch, "product saturation")
            count += 1
    print(f"PASS channel tests: {count} Choi/Kraus and array comparisons with partner ranks 1,2,3,6,9")


if __name__ == "__main__":
    exact_checks()
    block_trials()
    channel_trials()
    scalar_trials()
    graph_checks()
    print("PASS finite checks only. Analytic proof required.")
