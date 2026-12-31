"""Exact rank certificate for planar polynomial foliations. Python 3.9+."""
if not __debug__:
    raise RuntimeError("Do not disable the certificate assertions with -O")

p = 10007
q = p*p


def inv(x):
    return pow(x, -1, p)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b)) % p


def transpose(A):
    return list(zip(*A))


def kernel(A):
    """Reduced row echelon form, returning a right null basis and pivot columns."""
    M = [list(row) for row in A]
    m, n = len(M), len(M[0])
    piv = []
    for j in range(n):
        k = len(piv)
        i = next((i for i in range(k, m) if M[i][j]), None)
        if i is None:
            continue
        M[i], M[k] = M[k], M[i]
        c = inv(M[k][j])
        M[k] = [x*c % p for x in M[k]]
        for i in range(m):
            if i != k and M[i][j]:
                c = M[i][j]
                M[i] = [(x-c*y) % p for x, y in zip(M[i], M[k])]
        piv.append(j)
    basis = []
    for j in range(n):
        if j not in piv:
            z = [0]*n
            z[j] = 1
            for i, col in enumerate(piv):
                z[col] = -M[i][j] % p
            basis.append(z)
    return basis, piv


def product(lines, mons):
    F = {(0, 0): 1}
    for a, b in lines:
        G = {}
        for (i, j), c in F.items():
            for h, k, u in ((1, 0, -a), (0, 1, 1), (0, 0, -b)):
                G[i+h, j+k] = (G.get((i+h, j+k), 0) + c*u) % p
        F = G
    return [F.get(ij, 0) for ij in mons]


def sample(d, mons, seed):
    def rand():
        nonlocal seed
        seed = (1664525*seed + 1013904223) % (1 << 32)
        return seed % p
    A, B = [[(rand(), rand()) for _ in range(d)] for _ in range(2)]
    pts = []
    for a, b in A:
        for c, e in B:
            x = (e-b)*inv(a-c) % p
            pts.append((x, (a*x+b) % p))
    if len(set(pts)) != d*d:
        raise ValueError("repeated affine intersection")
    return product(A, mons)+product(B, mons), pts


def powers(x, n):
    seq = [1]
    for _ in range(n):
        t = seq[-1]*x
        seq.append(t % q)
    return seq


def coprime(f, g):
    def trim(a):
        while a and not a[-1]:
            a.pop()
        return a
    f, g = trim(f[:]), trim(g[:])
    while g:
        while len(f) >= len(g):
            k = len(f)-len(g)
            b = f[-1]*inv(g[-1])
            for j, a in enumerate(g):
                f[k+j] = (f[k+j]-b*a) % p
            trim(f)
        f, g = g, f
    return len(f) == 1


def check_infinity(d, mons, F):
    P, D = [0]*(d+1), [0]*(d+2)
    for k, (i, j) in enumerate(mons):
        if i+j == d:
            P[j] = F[k]
            D[j+1] += F[k]
            D[j] -= F[k+len(mons)]
    D = [x % p for x in D]
    assert D[-1] and coprime(D, P)
    assert coprime(D, [j*D[j] % p for j in range(1, d+2)])


def infinity(d, mons, F):
    """Rows of H. First differentiate the rational coefficients, then clear
    denominators. Each (a,b) multiplies (delta P_i, delta D_i) at t.
    """
    m, n = d+1, len(mons)
    groups = [[] for _ in range(3)]
    for k, (i, j) in enumerate(mons):
        if d-i-j < 3:
            groups[d-i-j].append((k, j))
    for t in range(4*m-3):
        T = powers(t, 4*m)
        P, D = [], []
        for block in groups:
            P.append(sum(F[k]*T[j] for k, j in block))
            D.append(t*P[-1]-sum(F[k+n]*T[j] for k, j in block))
        X, Y, Z = P
        U, V, W = D
        Up = sum((j+1)*T[j]*F[k]-j*T[j-1]*F[k+n] for k, j in groups[0])
        B = Y*U-X*V
        C = Z*U*U-Y*U*V+X*(V*V-U*W)
        data = [
            [(U, -X)],
            [(-U*V, 2*X*V-Y*U), (U*U, -X*U)],
            [(U*(V*V-U*W), -Z*U*U+2*Y*U*V+X*(2*U*W-3*V*V)),
             (-U*U*V, -Y*U*U+2*X*U*V), (U*U*U, -X*U*U)]]
        for h in range(3):
            if t >= (h+2)*m-h-1:
                continue
            row = [0]*(2*n+6*m)
            for block, (a, b) in zip(groups, data[h]):
                for k, j in block:
                    row[k] = (a+t*b)*T[j]
                    row[k+n] = -b*T[j]
            for j in range(m+1):
                row[2*n+j] = (T[j]*Up-j*T[j-1]*U if not h else
                               B*T[j] if h == 1 else 2*C*T[j])
            if h:
                offset = 2*n+m+1+(2*m if h == 2 else 0)
                for j in range(2*m if h == 1 else 3*m-1):
                    row[offset+j] = T[j]*((h+1)*Up-h*X)-j*T[j-1]*U
            yield h, row


def at(d, mons, F, x, y):
    xs, ys = powers(x, d), powers(y, d)
    def basis(i, j):
        return (xs[i]*ys[j], i*xs[i-1]*ys[j], j*xs[i]*ys[j-1],
                i*(i-1)*xs[i-2]*ys[j], i*j*xs[i-1]*ys[j-1],
                j*(j-1)*xs[i]*ys[j-2])
    T = [basis(i, j) for i, j in mons]
    n = len(T)
    def ev(coef):
        return [sum(a*b for a, b in zip(col, coef)) for col in zip(*T)]
    return T, ev(F[:n]), ev(F[n:])


def bb(d, mons, F, xy):
    """Gradient of tr(J)^2/det(J) including motion of the marked zero."""
    x, y = xy
    T, (f, a, b, u, v, w), (g, c, e, i, j, k) = at(d, mons, F, x, y)
    # One Newton step in Z/(p^2) at a simple root given modulo p.
    assert f % p == g % p == 0
    r = inv(a*e-b*c)
    x, y = (x+(b*g-e*f)*r) % q, (y+(c*f-a*g)*r) % q
    T, (f, a, b, u, v, w), (g, c, e, i, j, k) = at(d, mons, F, x, y)
    assert f % q == g % q == 0
    r = pow(a*e-b*c, -1, q)
    s = (a+e)*r % q
    A, B, C, E = 2*s-e*s*s, c*s*s, b*s*s, 2*s-a*s*s
    gx = A*u+B*v+C*i+E*j
    gy = A*v+B*w+C*j+E*k
    R = (gy*c-gx*e)*r
    S = (gx*b-gy*a)*r
    return ([A*tx+B*ty+R*t for t, tx, ty, *_ in T] +
            [C*tx+E*ty+S*t for t, tx, ty, *_ in T])


def matrix(d, mons, F, pts):
    groups = [[], [], []]
    for h, row in infinity(d, mons, F):
        groups[h].append([v % q for v in row])
    H = groups[0]+groups[1]+groups[2]
    A = [[v % q for v in bb(d, mons, F, pt)] + [0]*(6*d+6) for pt in pts[:-1]]
    return H+A


def contracted_derivative(M0, M1, lam):
    # M1 - M0 = p * dM(v) modulo p^2. No division in F_p here.
    row = []
    for a, b in zip(transpose(M0), transpose(M1)):
        delta = sum(l*(y-x) for l, x, y in zip(lam, a, b))
        assert delta % p == 0
        row.append((delta//p) % p)
    return row


def rank(A):
    return len(kernel(A)[1])


def audit_rows(d, mons, F, pts, H, A, K):
    """Check H against series division and A against differencing index values."""
    n, m = len(F), d+1
    z = [(149*i*i+197*i+53) % p for i in range(n+6*m)]
    G = [(f+p*u) % q for f, u in zip(F, z)]
    line = [0]*(9*m-6)
    def jets(U, t):
        num, den = [0]*3, [0]*3
        for k, (i, j) in enumerate(mons):
            b = d-i-j
            if b < 3:
                num[b] += U[k]*pow(t, j, q)
                den[b] += (t*U[k]-U[k+n//2])*pow(t, j, q)
        vals = []
        for j in range(3):
            rhs = num[j]-sum(den[h]*vals[j-h] for h in range(1, j+1))
            vals.append(rhs*pow(den[0], -1, q) % q)
        return den[0], vals

    def poly(B, t):
        return (sum(b*pow(t, i, p) for i, b in enumerate(B)) % p,
                sum(i*b*pow(t, i-1, p) for i, b in enumerate(B) if i) % p)
    for t in range(4*m-3):
        # These fixed witnesses avoid all sampling nodes as roots of D.
        D, abc = jets(F, t)
        _, new = jets(G, t)
        a, b, c = abc
        X = D*a % p
        Dp = sum(((j+1)*F[k]*pow(t, j, p) -
                  (j*F[k+n//2]*pow(t, j-1, p) if j else 0))
                 for k, (i, j) in enumerate(mons) if i+j == d)
        l, dl = poly(z[n:n+m+1], t)
        r, dr = poly(z[n+m+1:n+3*m+1], t)
        s, ds = poly(z[n+3*m+1:], t)
        rest = [l*Dp-D*dl, b*D*D*l+(2*Dp-X)*r-D*dr,
                2*c*D**3*l+(3*Dp-2*X)*s-D*ds]
        for j, base in enumerate([0, 2*m-1, 5*m-3]):
            if t < (j+2)*m-j-1:
                assert (new[j]-abc[j]) % p == 0
                line[base+t] = (((new[j]-abc[j])//p)*D**(j+2)+rest[j]) % p
    assert line == [dot(row, z) for row in H]

    def index(U, point, move):
        x, y = point
        def eval_field(x, y):
            out = []
            for co in [U[:n//2], U[n//2:]]:
                f = a = b = 0
                for coef, (i, j) in zip(co, mons):
                    f += coef*x**i*y**j
                    if i:
                        a += i*coef*x**(i-1)*y**j
                    if j:
                        b += j*coef*x**i*y**(j-1)
                out.extend((f % q, a % q, b % q))
            return out
        f, a, b, g, c, e = eval_field(x, y)
        if move:
            r = pow(a*e-b*c, -1, q)
            f, a, b, g, c, e = eval_field((x+r*(b*g-e*f)) % q,
                                           (y+r*(c*f-a*g)) % q)
            assert f == g == 0
        return (a+e)**2*pow(a*e-b*c, -1, q) % q
    changes, frozen = [], []
    for pt in pts:
        changes.append((index(G, pt, True)-index(F, pt, True)) % q)
        frozen.append((index(G, pt, False)-index(F, pt, False)) % q)
    assert changes[:-1] == [p*dot(row, z) for row in A]
    assert changes[:-1] != frozen[:-1]

    # Orbit test, directly from the coefficient action. For an affine Y the
    # tangent is (DY)F - (DF)Y, with field scaling as a seventh vector.
    tangents = [F]
    for comp in [0, 1]:
        for h, k in [(0, 0), (1, 0), (0, 1)]:
            vec = [0]*n
            if h+k:
                vec[comp*(n//2):(comp+1)*(n//2)] = F[k*(n//2):(k+1)*(n//2)]
            for off in [0, n//2]:
                for a, (i, j) in enumerate(mons):
                    power = [i, j][comp]
                    if power:
                        dest = mons.index((i+h-1+comp, j+k-comp))
                        vec[off+dest] -= power*F[off+a]
            tangents.append([x % p for x in vec])
    assert rank(tangents) == rank(tangents + [v[:n] for v in K]) == 7


def verify(d, seed=47):
    mons = [(i, k-i) for k in range(d+1) for i in range(k+1)]
    F, pts = sample(d, mons, seed)
    check_infinity(d, mons, F)
    n, m = len(F), d+1
    M0 = matrix(d, mons, F, pts)
    M = [[v % p for v in row] for row in M0]
    L, H, A = M[:2*m-1], M[:9*m-6], M[9*m-6:]
    W, pivH = kernel(H)
    K, piv = kernel(M)
    assert len(pivH) == len(H) == 9*m-6
    assert len(A) == d*d-1
    assert len(piv) == n+6*m-7 == len(M)-1
    assert all(dot(row, w) == 0 for w in W for row in H)
    assert all(dot(row, k) == 0 for k in K for row in M)
    lam, = kernel(transpose(M))[0]
    assert any(lam[len(H):]) and all(dot(lam, col) == 0 for col in transpose(M))

    audit_rows(d, mons, F, pts, H, A, K)
    # Fix seven coefficient coordinates complementary to the orbit.
    _, exclude = kernel([k[:n] for k in K])
    assert len(exclude) == 7
    R = [row[:n+m+1] for row in L+A]
    assert rank(R) == len(R) == 2*m-1+d*d-1
    E = [[int(i == j) for i in range(n+m+1)] for j in exclude]
    V, _ = kernel(R+E)
    assert len(V) == 2*d-3
    assert all(dot(row, v) == 0 for v in V for row in R+E)
    # Drop the single auxiliary freedom (adding a constant to L).
    _, sel = kernel(transpose([v[:n] for v in V]))
    assert len(sel) == 2*d-4
    T = []
    for j in sel:
        v = V[j]
        shifted = [x+p*dx for x, dx in zip(F, v)]
        row = contracted_derivative(M0, matrix(d, mons, shifted, pts), lam)
        assert all(dot(row, k) == 0 for k in K)
        T.append([dot(row, w) for w in W])
    assert rank(T) == 2*d-4
    print(f"{d:2} {len(pivH):3} {len(piv):3} {len(R):3} {len(exclude):3} {len(T):3}",
          flush=True)


def tests():
    assert p > 1 and all(p % k for k in range(2, 101))
    assert not coprime([1, 2, 1], [2, 2])
    print("negative: repeated root of (1+t)^2 rejected")
    d = 5
    try:
        sample(d, [(i, k-i) for k in range(d+1) for i in range(k+1)], 1)
    except ValueError as err:
        assert str(err) == "repeated affine intersection"
        print("negative: d=5 seed=1 repeated affine intersection rejected")
    else:
        raise AssertionError("degenerate witness accepted")
    assert rank([[1, 2, 3], [2, 4, 6]]) == 1
    print("negative: dependent rows fail full-row-rank test")
    print(f"Exact ranks modulo {p}, seed=47")
    print(" d   H   M   R orb   T")
    for d in range(3, 13):
        verify(d)
    print("All degrees: quotient series, moving indices and affine orbit checked")
    print("negative: freezing the affine zeros disagrees in every degree")
    print("PASS: finite-field rank certificates only, no official checker")


if __name__ == "__main__":
    tests()
