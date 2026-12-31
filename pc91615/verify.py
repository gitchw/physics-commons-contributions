"""PC-91615. Rigorous finite checks using integer endpoints, Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


Q = 1 << 320


class I:
    """Closed interval [a/Q,b/Q]. No floating-point operations."""
    __slots__ = ("a", "b")

    def __init__(self, a, b):
        require(isinstance(a, int) and isinstance(b, int) and a <= b, "endpoints")
        self.a, self.b = a, b

    def __add__(self, other):
        o = iv(other)
        return I(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.b, -self.a)

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return iv(other) + (-self)

    def __mul__(self, other):
        o = iv(other)
        a, b, c, d = self.a, self.b, o.a, o.b
        vals = (a*c, a*d, b*c, b*d)
        return I(min(vals)//Q, -(-max(vals)//Q))

    __rmul__ = __mul__

    def inv(self):
        require(self.a*self.b > 0, "division by interval containing zero")
        return I((Q*Q)//self.b, -((-Q*Q)//self.a))

    def __truediv__(self, other):
        return self * iv(other).inv()

    def __rtruediv__(self, other):
        return iv(other) * self.inv()

    def sqrt(self):
        require(self.a >= 0, "square root")
        return I(isqrt(self.a*Q), isqrt(self.b*Q)+1)

    def __lt__(self, other):
        return self.b < iv(other).a

    def __gt__(self, other):
        return self.a > iv(other).b


def iv(n):
    if isinstance(n, I):
        return n
    require(isinstance(n, (int, F)), "exact input")
    t = n*Q
    return I(t//1, -((-t)//1))


def inside(x, lo, hi):
    require(iv(x) > F(lo) and iv(x) < F(hi), f"outside ({lo},{hi})")


def poly(x):
    return 4*(1-2*x)*(1+2*x*x)**3*(1-x*x)**2 - (1-2*x*x)


def root():
    # P on (0,1/2) has a unique zero by the substitution in the proof.
    a, b = F(459, 1000), F(460, 1000)
    for _ in range(260):
        m = (a+b)/2
        if poly(m) > 0:
            a = m
        else:
            b = m
    require(poly(a) > 0 > poly(b), "isolating bracket")
    return I(iv(a).a, iv(b).b)


def tr(m):
    return list(map(list, zip(*m, strict=True)))


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), iv(0))


def mv(a, x):
    return [dot(r, x) for r in a]


def mm(a, b):
    bt = tr(b)
    return [[dot(r, c) for c in bt] for r in a]


def diag(x):
    return [[iv(v if i == j else 0) for j in range(len(x))] for i, v in enumerate(x)]


def minus(a, b):
    return [[iv(x)-y for x, y in zip(r, s, strict=True)] for r, s in zip(a, b, strict=True)]


def inverse(a):
    n = len(a)
    aug = [list(map(iv, r))+e for r, e in zip(a, diag([1]*n), strict=True)]
    for j in range(n):
        scale = aug[j][j].inv()
        aug[j] = [v*scale for v in aug[j]]
        for i in range(n):
            if i != j:
                t = aug[i][j]
                aug[i] = [x-t*y for x, y in zip(aug[i], aug[j], strict=True)]
    return [r[n:] for r in aug]


def negatives(a):
    """Inertia of a symmetric matrix via successive symmetric Schur complements."""
    n = len(a)
    a = [list(map(iv, r)) for r in a]
    count = 0
    for i in range(n):
        pivot = a[i][i]
        scale = pivot.inv()
        count += int(pivot < 0)
        for j in range(i+1, n):
            t = a[j][i]*scale
            for k in range(i+1, n):
                a[j][k] = a[j][k]-t*a[i][k]
    return count


def above(a, bound):
    require(negatives(minus(a, diag([bound]*len(a)))) == 0, "spectral bound")


def flat(m):
    return [v for row in m for v in row]


def reshape(x):
    require(len(x) == 15, "shape")
    return [x[:5], x[5:10], x[10:]]


def columns(vs):
    return tr([flat([[x if i == j else 0 for i in range(5)] for x in v])
               for j, v in vs])


def positive_circuit(cols):
    """One-dimensional null space spanned by a strictly positive vector."""
    m = tr(cols)
    r = 0
    free = []
    for j in range(len(cols)):
        row = next((i for i in range(r, 5) if m[i][j]), None)
        if row is None:
            free.append(j)
            if len(free) > 1:
                return False
            continue
        m[r], m[row] = m[row], m[r]
        for i in range(5):
            if i != r and m[i][j]:
                m[i] = [m[r][j]*x-m[i][j]*y for x, y in zip(m[i], m[r], strict=True)]
        r += 1
    if len(free) != 1:
        return False
    pivots = [j for j in range(len(cols)) if j != free[0]]
    return all(m[i][j]*m[i][free[0]] < 0 for i, j in enumerate(pivots))


def cone():
    cube = [s for s in product((1, -1), repeat=5) if s.count(-1) % 2 == 0]
    supports = set()
    for n in range(1, 7):
        for cols in combinations(cube, n):
            if positive_circuit(cols):
                supports.add(frozenset(cols))
    known = set()
    for n in (3, 5):
        for pos in combinations(range(5), n):
            for tail in product((1, -1), repeat=n-1):
                w = [0]*5
                for j, v in zip(pos, (1,)+tail, strict=True):
                    w[j] = v
                d = [sum(x*y for x, y in zip(w, s, strict=True))**2-1 for s in cube]
                require(min(d) == 0 and all(sum(x*y for x, y in zip(row, d, strict=True)) == 0
                                            for row in tr(cube)), "slack")
                known.add(frozenset(s for s, x in zip(cube, d, strict=True) if x))
    require(supports == known and len(known) == 56, "circuit enumeration")


def model():
    z = root()
    u = (1-z*z).sqrt()
    v = 1/(2*u*(1+2*z*z))
    c, d, e = z*u, z*z, 1-2*z*z
    t = c/(1-2*v*v)
    a, b = t-c, (t*t-c*c).sqrt()
    cap = (4*t*t+e*e).sqrt()
    total = 4*v*t+2*z+e
    R = total/cap
    inside(1/R, "0.54216597086942458092", "0.54216597086942458093")
    lens = [w/cap for w in [2*v*t, 2*v*t, z, z, e]]
    X = [[iv(w)/cap for w in row] for row in
         [[a, a, c, c, 0], [b, -b, 0, 0, 0], [0, 0, d, -d, e]]]
    y = cap*cap/total
    l, m, n = y*v/(4*t), y*(u-v)/(8*c), y*z/2
    inside(l, ".119", ".120")
    inside(m, ".108", ".109")
    inside(n, ".164", ".165")
    p = [l, l, m, m, n, n, m, m]
    return R, lens, X, p


labels = ("+++++", "++++-", "+-+++", "+-++-", "+-+-+", "+--+-", "+---+", "+----")
signs = [tuple(1 if c == "+" else -1 for c in label) for label in labels]
S = tr(signs)
K = [[1, -1, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 1, -1, 0, 0],
     [0, 0, 1, -1, 0, 0, 1, -1]]


def sign_tests(X):
    active = []
    for s in product((1, -1), repeat=5):
        y = mv(X, s)
        if tuple(s[0]*w for w in s) in signs:
            # Consistency only. Identity on active pairs is proved symbolically.
            inside(dot(y, y), "0.9999999", "1.0000001")
            for w in active:
                require(dot(y, w) < F(76, 100), "contact separation")
            active.append(y)
        else:
            require(dot(y, y) < F(81, 100)**2, "inactive norm")
    require(len(active) == 16, "active count")


def chart(R, X, p):
    C = mm(mm(S, diag(p)), tr(S))
    B = [[R*C[i % 5][j % 5] if i//5 == j//5 else 0 for j in range(15)]
         for i in range(15)]
    A = [flat([[v*q for q in s] for v in mv(X, s)]) for s in signs]
    above(mm(S, tr(S)), 1)
    above(mm(A, tr(A)), F(1, 4))
    Bi = inverse(B)
    P = mm(Bi, tr(A))
    Z = mm(P, inverse(mm(A, P)))
    W = minus(Bi, mm(Z, tr(P)))
    return Z, W


def gap_tests(R, X, lens, p, Z, W, factor=1):
    D = [0]*10 + [1, 0, 0, 0, 0]
    D[9] = -1
    gaps = []
    for k, alpha, low in zip(K, [1, 1, F(-2, 3)], [388, 116, 187], strict=True):
        h = [factor*alpha*x for x in k]
        Y = [a+b for a, b in zip(mv(W, D), mv(Z, h), strict=True)]
        require(dot(Y, Y) < 4, "witness length")
        g = []
        for s, w in zip(signs, h, strict=True):
            v = mv(reshape(Y), s)
            g.append((dot(v, v)-w*w)/2)
        gap = dot(D, Y)-(lens[0]+lens[4])/2-R*dot(p, g)
        inside(gap, F(low, 1000), F(low+1, 1000))
        gaps.append(low)
    return gaps


def curvature(R, X, lens, Z, W):
    axes = [[x/t for x in col] for col, t in zip(tr(X), lens, strict=True)]
    basis = []
    for j, (a, b, c) in enumerate(axes):
        vectors = [(-b, a, 0), (0, 0, 1)] if j < 2 else [(-c, 0, a), (0, 1, 0)]
        basis.extend((j, v) for v in vectors)
    D = columns(basis)
    J0 = mm(tr(Z), D)[:7]
    above(mm(J0, tr(J0)), F(1, 10000))
    L = minus(diag(lens*3), W)
    H = mm(mm(tr(D), L), D)
    H = [[x/(R*R) for x in row] for row in H]
    bins = [67178, 71965, 78107, 94166, 102691, 110606, 119484]
    for j, l in enumerate(bins):
        for side in (0, 1):
            q = F(l+side, 10**6)
            count = negatives(minus(H, diag([q]*10)))
            require(count == 3+j+side, "curvature inertia")
    return bins


def vector_deficit(R, X, lens, p):
    # Inertia of the restriction to ker A from a bordered matrix.
    A = [flat([[v*q for q in s] for v in mv(X, s)]) for s in signs]
    C = mm(mm(S, diag(p)), tr(S))
    Q0 = []
    for i in range(15):
        row = []
        for j in range(15):
            val = R*C[i % 5][j % 5] if i//5 == j//5 else iv(0)
            if i % 5 == j % 5:
                k = i % 5
                val -= (int(i == j)-X[i//5][k]*X[j//5][k]/(lens[k]*lens[k]))/lens[k]
            row.append(val)
        Q0.append(row)
    for i, b in enumerate((483110, 612877, 681318, 1591288)):
        for side in (0, 1):
            q = F(b+side, 10**6)
            part = minus(Q0, diag([q]*15))
            bordered = [r+c for r, c in zip(part, tr(A), strict=True)]
            bordered += [r+[0]*8 for r in A]
            require(negatives(bordered) == 8+3+i+side, "bordered inertia")


def negative(f, reason):
    try:
        f()
    except ValueError as err:
        require(str(err) == reason, f"wrong rejection: {err}")
        return
    raise ValueError("invalid control accepted")


def main():
    cone()
    print("PASS all 56 minimal positive supports: triangle or pentagon")
    R, lens, X, p = model()
    sign_tests(X)
    print("PASS 0.54216597086942458092 < 1/R < 0.54216597086942458093")
    print("PASS all 32 signs: 16 active checks, 16 inactive norms < .81")
    print("PASS distinct oriented active directions have inner product < .76")
    Z, W = chart(R, X, p)
    print("PASS SS^T > I and AA^T > I/4")
    print("PASS 1000 times witness margins lie in (n,n+1) for n =",
          gap_tests(R, X, lens, p, Z, W))
    bins = curvature(R, X, lens, Z, W)
    print("PASS seven independent mass differentials")
    print("PASS 10^6 times positive curvatures lie in (n,n+1) for n =", bins)
    vector_deficit(R, X, lens, p)
    print("PASS restricted vector Hessian bins: 483110 612877 681318 1591288 (millionths)")
    negative(lambda: sign_tests([[2*x for x in r] for r in X]),
             "outside (0.9999999,1.0000001)")
    negative(lambda: above(mm(S, tr(S)), 3), "spectral bound")
    negative(lambda: gap_tests(R, X, lens, p, Z, W, 0),
             "outside (97/250,389/1000)")
    print("PASS negative controls: doubled tuple, false spectral bound, erased shifts")


if __name__ == "__main__":
    main()
