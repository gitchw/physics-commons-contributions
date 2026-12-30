"""Exact checks for the three-site block threshold. Python 3.10+ stdlib."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial


def require(test, message):
    if not test:
        raise ValueError(message)


S = (0, 1, 2, 4, 6)
KEEP = (0, 1, 2, 4)
N = 18
W = [[(-1) ** ((u & v).bit_count()) for v in range(8)] for u in range(8)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def mul(m, a):
    return [dot(row, a) for row in m]


def mat(c, s, d, j):
    return [[sum(W[u][v] * W[u][w] * c[j + u.bit_count()] for u in range(8))
             + (1 - 2*j) * d[i] * (v == w) for w in s]
            for i, v in enumerate(s)]


def decode(z):
    a0, a1, a2, x1, x2, x3, y1, y2, y3, r = z[:10]
    a = [a0, a1, a2, a2, 5 - a0 - a1 - 2*a2]
    x, y = [a0, x1, x2, x2, x3], [Q(0), y1, y2, y2, y3]
    c = z[10:14] + [4]
    d = z[14:17] + z[16:18]
    return a, x, y, r, c, d


def equations(z):
    a, x, y, r, c, d = decode(z)
    m, n = [mat(c, S, d, j) for j in (0, 1)]
    out = [x[i]**2 + y[i]**2 - a[i]**2 for i in KEEP[1:]]
    p = [0] * 5
    for u, w in enumerate(W):
        v = [w[k] for k in S]
        j = u.bit_count()
        p[j] += dot(v, a)**2
        p[j+1] += dot(v, x)**2 + dot(v, y)**2
    out += [p[j] - 25*comb(4, j)*r**j for j in range(1, 5)]
    for b, indices in [(mul(m, a), KEEP), (mul(n, x), KEEP),
                       (mul(n, y), KEEP[1:])]:
        out.extend(b[i] for i in indices)
    return out


def jac(z):
    # The fourth-order centered difference with step 1 is exact through degree 4.
    cols = []
    for i in range(N):
        def at(h):
            x = z.copy()
            x[i] += h
            return equations(x)
        cols.append([(a - 8*b + 8*c - d) * Q(1, 12)
                     for a, b, c, d in zip(at(-2), at(-1), at(1), at(2))])
    return [list(row) for row in zip(*cols)]


def inverse(a):
    rows = [list(row) + [Q(i == j) for j in range(N)] for i, row in enumerate(a)]
    for i in range(N):
        k = next(j for j in range(i, N) if rows[j][i])
        rows[i], rows[k] = rows[k], rows[i]
        t = rows[i][i]
        rows[i] = [q / t for q in rows[i]]
        for j in range(N):
            if j != i and rows[j][i]:
                p = rows[j][i]
                rows[j] = [q - p*r for q, r in zip(rows[j], rows[i])]
    return [row[N:] for row in rows]


def approximate():
    z = list(map(Q, ("1.061 .941 .986 .777 .927 1.003 .531 -.336 -.215 "
                     ".338 -4.65 2.02 2.18 2.40 15.69 18.48 17.53 16.20").split()))
    scale = 10**65
    for _ in range(6):
        w = mul(inverse(jac(z)), equations(z))
        z = [Q(round((a-b)*scale), scale) for a, b in zip(z, w)]
    return z


def isolate(z):
    require(len(z) == N and all(abs(q) < 30 for q in z), "box center")
    b = inverse(jac(z))
    norm = max(sum(map(abs, row)) for row in b)
    require(norm < 10**6, "inverse bound")
    eps = Q(1, 10**40)
    require(max(map(abs, mul(b, equations(z)))) < eps/2, "Newton displacement")
    require(norm * N**2 * 10**8 * eps < Q(1, 2), "contraction")
    a, x, y, r, c, d = decode(z)
    require(min(a) > Q(9, 10) and y[1] > Q(1, 2), "seed signs")
    require(min(c[i+1]-c[i] for i in range(4)) > Q(1, 10), "strict weights")
    require(c[0] < -4 and min(d) > 15, "dual signs")
    require(min(x[1], x[2], -y[2]) > Q(1, 4), "distinct directions")
    require(Q(33, 100) < r < Q(34, 100), "odds range")
    return 1/(1+r+eps), 1/(1+r-eps)

# For the other 18 orbit representatives. A zero marks a block allowed rank two.
# Multipliers are in units of 4/4.28656 times 1/10000.
TABLE = {
    "01247": [163304, 190281, 190361, 189986, 179307],
    "01256": [182464, 176816, 176811, 188601, 188606],
    "0123":  [0, 196375, 196375, 173610],
    "0124a": [0, 194242, 194242, 194242],
    "0124b": [172827, 0, 193226, 193226],
    "0125a": [0, 184495, 199308, 186803],
    "0125b": [192914, 172441, 0, 193731],
    "0127a": [0, 191519, 191519, 191022],
    "0127b": [184390, 0, 180222, 196785],
    "0127c": [169466, 190313, 190313, 0],
    "0167":  [0, 196110, 184965, 180783],
    "0356":  [0, 184450, 184450, 184450],
    "012a":  [0, 0, 208350],
    "012b":  [203499, 0, 0],
    "016a":  [0, 0, 207102],
    "016b":  [0, 202112, 0],
    "016c":  [202460, 0, 0],
    "035":   [0, 0, 199695],
}


def orbit(s, ranks):
    configs = set()
    for p in permutations(range(3)):
        t = [sum(((v >> j) & 1) << p[j] for j in range(3)) for v in s]
        for h in range(8):
            y = [0]*8
            for v, r in zip(t, ranks, strict=True):
                y[v ^ h] = r
            configs.add(tuple(y))
    return configs


def principal(m, skip):
    # All leading principal minors of the retained submatrix via exact elimination.
    a = [[q for q in row[skip:]] for row in m[skip:]]
    require(all(abs(q) < 400 for row in a for q in row), "matrix size bound")
    det = Q(1)
    while a:
        n = len(a)
        det *= a[0][0]
        require(det > Q(1, 10**15), "minor margin")
        a = [[a[i][j] - a[i][0] * a[0][j] / a[0][0]
              for j in range(1, n)] for i in range(1, n)]


def dual(z, table):
    _, _, _, _, c, d = decode(z)
    for j in (0, 1):
        principal(mat(c, S, d, j), 1+j)
    seen = orbit(S, [1]*5)
    for key, row in table.items():
        s = tuple(int(v) for v in key if v.isdigit())
        ranks = [2 if v == 0 else 1 for v in row]
        require(sum(ranks) == 5 and min(row) >= 0, "rank pattern")
        more = orbit(s, ranks)
        require(not (seen & more), "duplicate pattern")
        seen.update(more)
        ds = [Q(40*v, 428656) for v in row]
        for j in (0, 1):
            principal(mat(c, s, ds, j), 0)
    require(seen == {v for v in product(range(3), repeat=8) if sum(v) == 5},
            "missing patterns")
    require(factorial(5)*5*401**4*9*Q(1, 10**40) < Q(1, 10**15),
            "minor perturbation")
    return len(seen)


def expectation(c, f):
    return sum(comb(4, j)*c[j]*f**(4-j)*(1-f)**j for j in range(5))


def bracket(lo, hi):
    digits = 74736336186027887816530693817908914997
    lower, upper = Q(digits, 10**38), Q(digits+1, 10**38)
    require(Q("0.7473632") < lower < lo < hi < upper, "threshold bracket")
    require(16*lower**4 > 4 and 16*upper**4 < 5, "Bell comparisons")
    require((2*(lower+Q("0.000311029")))**4 > 5, "remaining gap")
    return digits


def geometry(z):
    a, x, y, _, c, _ = decode(z)
    require(max(map(abs, a+x+y)) < Q(19, 10) and max(map(abs, c)) < Q(49, 10),
            "local bounds")
    basis = {}
    pinv = {}
    for i, t in enumerate(S):
        require(a[i]+x[i] > Q(11, 10) and abs(y[i]) < Q(3, 4), "basis chart")
        b = y[i]/(a[i]+x[i])
        basis[t] = [(1, b), (-b, 1)]
        pinv[t] = (1+b*b)/a[i]
    for t in set(range(8))-set(S):
        basis[t] = [(1, 0), (0, 1)]
    grad = []
    for t in range(8):
        p = q = r = 0
        for h in range(8):
            v = [W[h][s] for s in S]
            j = h.bit_count()
            p += W[h][t]*c[j]*dot(v, a)
            q += W[h][t]*c[j+1]*dot(v, x)
            r += W[h][t]*c[j+1]*dot(v, y)
        grad.append(((p+q, r), (r, p-q)))
    return c, basis, pinv, grad


def replay_paulis(z):
    # Independent check at the rational center using all real X^a Z^b words.
    a, x, y, r, c, _ = decode(z)
    matrix = [[Q(0)]*16 for _ in range(16)]
    for j, t in enumerate(S):
        i = 2*t
        matrix[i][i] = (a[j]+x[j])/2
        matrix[i+1][i+1] = (a[j]-x[j])/2
        matrix[i][i+1] = matrix[i+1][i] = y[j]/2
    masses = [Q(0)]*5
    gradient = [[Q(0)]*16 for _ in range(16)]
    for flip, phase in product(range(16), repeat=2):
        k = (flip | phase).bit_count()
        signs = [(-1)**((i & phase).bit_count()) for i in range(16)]
        u = sum(signs[i]*matrix[i ^ flip][i] for i in range(16))
        masses[k] += u*u
        for i in range(16):
            gradient[i ^ flip][i] += c[k]*u*signs[i]
    require(all(isinstance(v, Q) for v in masses), "rational arithmetic")
    require(all(abs(v-25*comb(4, k)*r**k) < Q(1, 10**45)
                for k, v in enumerate(masses)), "direct Pauli profiles")
    require(sum(masses) == 16*sum(dot(w, w) for w in matrix), "Parseval")
    g = geometry(z)[3]
    require(all(gradient[i][j] == (g[i//2][i%2][j%2] if i//2 == j//2 else 0)
                for i, j in product(range(16), repeat=2)), "direct gradient")
    require(max(abs(dot(v, w)) for v in gradient for w in matrix)
            < Q(1, 10**45), "stationarity at center")


def form(z, mask, sign):
    c, basis, pinv, grad = geometry(z)
    def active(t, i):
        return t in S and i == 0
    ids, vectors = [], []
    for t in range(8):
        s = t ^ mask
        for i, u in enumerate(basis[t]):
            for j, v in enumerate(basis[s]):
                if active(t, i) or active(s, j):
                    ids.append((t, i, s, j))
                    vectors.append((dot(u, v), u[0]*v[1]+u[1]*v[0],
                                    u[0]*v[1]-u[1]*v[0], u[0]*v[0]-u[1]*v[1]))
    def entry(a, b):
        t, i, s, j = ids[a]
        T, I, R, J = ids[b]
        m = vectors[a]
        n = vectors[b]
        common = m[0]*n[0]
        other = dot(m[1:], n[1:])
        v = 0
        for h in range(8):
            w = (mask | h).bit_count()
            v += W[h][t]*W[h][T]*(c[w]*common + c[w+1]*other)
        def curvature(t, i, s, j, T, I, R, J):
            if s != T or not active(s, j) or not active(T, I) or t != R:
                return 0
            if active(t, i) or active(R, J):
                return 0
            u, v = basis[t][i], basis[R][J]
            return pinv[s]*dot(u, [dot(row, v) for row in grad[t]])
        return v + sign*(curvature(t,i,s,j,T,I,R,J) + curvature(T,I,R,J,t,i,s,j))
    return ids, [[entry(i, j) for j in range(len(ids))] for i in range(len(ids))]


def retained(ids, mask, sign):
    if mask == 0:
        gone = [(0, 0, 0, 0), (0, 0, 0, 1)]
        if sign == -1:
            gone.append((1, 0, 1, 1))
    elif mask in (1, 2, 4):
        gone = [(0, 0, mask, 1)]
    else:
        gone = []
    return [i for i, q in enumerate(ids) if q not in gone]


def positive(matrix):
    n = len(matrix)
    require(0 < n <= 32, "Hessian size")
    require(all(isinstance(x, Q) for row in matrix for x in row), "exact form")
    b = [[round(x*10**14) - 100*int(i == j) for j, x in enumerate(row)]
         for i, row in enumerate(matrix)]
    require(all(b[i][j] == b[j][i] for i in range(n) for j in range(n)), "symmetry")
    last = 1
    for k in range(n):
        p = b[k][k]
        require(p > 0, "Hessian minor")
        for i in range(k+1, n):
            for j in range(k+1, n):
                b[i][j], r = divmod(p*b[i][j] - b[i][k]*b[k][j], last)
                require(r == 0, "exact elimination")
        last = p


def hessian(z):
    for sign, expected in [(1, 130), (-1, 129)]:
        total = kept = 0
        for mask in range(8):
            ids, m = form(z, mask, sign)
            r = retained(ids, mask, sign)
            positive([[m[i][j] for j in r] for i in r])
            total += len(ids)
            kept += len(r)
        require((total, kept) == (135, expected), "Hessian dimensions")
    require(32*(Q(1, 2*10**14) + Q(10**15, 10**40)) < Q(100, 10**14),
            "Hessian perturbation")


def reject(fn, reason):
    try:
        fn()
    except ValueError as exc:
        require(str(exc) == reason, "unexpected rejection")
        return
    raise ValueError("negative control accepted")


def main():
    z = approximate()
    lo, hi = isolate(z)
    digits = bracket(lo, hi)
    print("Root certified by a contraction on radius 10^-40.")
    print(f"0.{digits} < F_block < 0.{digits+1}")
    print("4 < 16 F_block^4 < 5. Bell gap < 0.000311029.")
    total = dual(z, TABLE)
    print(f"Dual verified for {total} rank allocations in {len(TABLE)+1} orbits.")
    replay_paulis(z)
    print("Direct 256-word center check passed for profiles, Parseval and gradient.")
    hessian(z)
    print("Hessian positive on 130 real and 129 imaginary directions (16 blocks).")
    c = decode(z)[4]
    floor = (5*c[0]+11*c[1])/16
    eps = Q(1, 10**40)
    require(floor - eps > -Q(65, 1000), "unrestricted floor")
    require(expectation(c, Q("0.7476")) + eps < -Q(27, 10000),
            "near-endpoint value")
    print("Outside weight > 1/25 if F >= 0.7476 in any rank-five preparation.")
    wrong = z.copy()
    wrong[9] += Q(1, 10**18)
    reject(lambda: isolate(wrong), "Newton displacement")
    reject(lambda: dual(z, {k: v for k, v in TABLE.items() if k != "012b"}),
           "missing patterns")
    reject(lambda: dual(z, dict(TABLE, **{"012b": [1, 0, 0]})), "minor margin")
    reject(lambda: bracket(Q("0.74767"), Q("0.74768")), "threshold bracket")
    reject(lambda: positive(form(z, 0, 1)[1]), "Hessian minor")
    print("Rejected perturbed root, incomplete table, bad multiplier, false bracket")
    print("and a request for strict positivity including symmetry directions.")
    print("PASS. No unrestricted endpoint decision.")


if __name__ == "__main__":
    main()
