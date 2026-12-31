"""Small exact local checks for PC-11984. No black hole solver or external data."""

from itertools import combinations, product


def require(condition, label):
    if not condition:
        raise ValueError(label)


def dot(v, w):
    return sum(x * y for x, y in zip(v, w, strict=True))


def mv(matrix, v):
    return tuple(dot(row, v) for row in matrix)


def transpose(matrix):
    return tuple(zip(*matrix, strict=True))


def mul(a, b):
    return tuple(mv(transpose(b), row) for row in a)


def add(a, b, scale=1):
    return tuple(tuple(x + scale * y for x, y in zip(r, s, strict=True))
                 for r, s in zip(a, b, strict=True))


def identity(n, scale=1):
    return tuple(tuple(scale * int(i == j) for j in range(n)) for i in range(n))


def outer(c):
    return tuple(tuple(x * y for y in c) for x in c)


def gram(rows, inverse):
    return mul(mul(rows, inverse), transpose(rows))


def wedge(u, v):
    return tuple(tuple(a * d - b * c for c, d in zip(u, v, strict=True))
                 for a, b in zip(u, v, strict=True))


def times(z, w):
    x, y = z
    u, v = w
    return x * u - y * v, x * v + y * u


def power(z, n):
    value = (1, 0)
    for _ in range(n):
        value = times(value, z)
    return value


def deriv(z, m, k):
    if m < k:
        return 0, 0
    coeff = 1
    for j in range(k):
        coeff *= m - j
    return times((coeff, 0), power(z, m - k))


def rotation(z):
    x, y = z
    return ((x, -y), (y, x))


def det2(p):
    return p[0][0] * p[1][1] - p[0][1] * p[1][0]


def triple(b, f, differential=False):
    # Coordinates t, s, x, y, psi. The coframe ds + b dpsi varies with b.
    _, ds, dx, dy, dp = identity(5)
    lam = (0, int(not differential), 0, 0, b)
    return tuple(add(wedge(lam, a), wedge(c, d), f)
                 for a, c, d in ((dx, dy, dp), (dy, dp, dx), (dp, dx, dy)))


def closed(db, df):
    derivatives = [triple(0, 0, True)] * 5
    derivatives[2] = triple(db[0], df[0], True)
    derivatives[3] = triple(db[1], df[1], True)
    for i, j, k in combinations(range(5), 3):
        for h in range(3):
            if (derivatives[i][h][j][k] + derivatives[j][h][k][i]
                    + derivatives[k][h][i][j]):
                return False
    return True


def local_model(z, m):
    # P(z) = z^m for m > 0, P(z) = 1 for m = 0.
    b, f = deriv(z, m, 1)
    d, e = deriv(z, m, 2)
    n = b*b + f*f
    g = ((-f*f, 1, 0, 0, b), (1, 0, 0, 0, 0), (0, 0, 1, 0, 0),
         (0, 0, 0, 1, 0), (b, 0, 0, 0, 1))
    gi = ((0, 1, 0, 0, 0), (1, n, 0, 0, -b), (0, 0, 1, 0, 0),
          (0, 0, 0, 1, 0), (0, -b, 0, 0, 1))
    require(mul(g, gi) == identity(5), "inverse metric")
    forms = triple(b, f)
    require(closed((d, -e), (e, d)), "dX")
    require(all(not any(x[0]) for x in forms), "horizontal X")
    # Test the quadratic in Z on a polarization basis, not only Z = W.
    basis = identity(5)
    vectors = list(basis) + [tuple(a+b for a, b in zip(v, w, strict=True))
                             for v, w in combinations(basis, 2)]
    for vector in vectors:
        contractions = tuple(mv(transpose(x), vector) for x in forms)
        rhs = f*f * dot(vector, mv(g, vector)) + dot(g[0], vector)**2
        require(gram(contractions, gi) == identity(3, rhs), "bilinear Gram")
    beta = tuple(x[4] for x in forms)
    require(beta == ((0, 0, b, -f, 0), (0, 0, f, b, 0),
                     (0, -1, 0, 0, 0)), "moment gradients")
    p = tuple(row[2:4] for row in beta[:2])
    require(gram(beta, gi) == identity(3, n), "moment Gram")
    # The signed volume on (U,E1,E2) is -1 for the contracted volume.
    require(beta[2][1] * det2(p) == -n, "orientation")
    require((n == 0) == (p == identity(2, 0)), "rank-one locus")
    # Shear the plane coordinates by q times x3. Recompute A and c.
    q = (2, -3)
    dy = tuple(tuple(basis[i+2][j] + q[i]*beta[2][j] for j in range(5))
               for i in range(2))
    a = gram(dy, gi)
    c = tuple(-v for v in mv(p, q))
    require(gram(p, a) == add(identity(2, n), outer(c), n), "slice equation")
    return gram(p, a), n


def end_forms():
    a, b, c, d = identity(4)
    forms = (add(wedge(a, b), wedge(c, d), -1),
             add(wedge(a, c), wedge(d, b), -1),
             add(wedge(a, d), wedge(b, c), -1))
    return forms


def generator(z, other=False):
    t, x, y, w = z
    return (-x, t, w, -y) if other else (-x, t, -w, y)


def hopf(z, other=False):
    jz = generator(z, other)
    return tuple(dot(jz, mv(form, z)) for form in end_forms())


def preserves(other):
    j = transpose([generator(z, other) for z in identity(4)])
    return tuple(add(mul(transpose(j), form), mul(form, j)) == identity(4, 0)
                 for form in end_forms())


def main():
    # Upper bound 8 per variable for the local Gram identities, 4 for Hopf.
    points = list(product(range(-4, 5), repeat=2))
    for m in range(4):
        for z in points:
            local_model(z, m)
    print("PASS local models m=0,1,2,3 on 324 integer nodes, 15 polarizations each")
    for z in product(range(-2, 3), repeat=4):
        h = hopf(z)
        require(dot(h, h) == dot(z, z)**2, "Hopf radial law")
    require(preserves(False) == (True, True, True), "compatible generator")
    print("PASS Hopf radial identity on 625 integer nodes and invariance of all three forms")
    # Countermodels to tempting shortcuts, and mutations of valid identities.
    require(not closed((2, 0), (0, -2)), "conjugated power went undetected")
    lhs, n = local_model((1, 2), 2)
    require(lhs != identity(2, n), "omitted transverse derivative went undetected")
    require(det2(((1, 0), (0, -1))) < 0 and
            gram(((1, 0), (0, -1)), identity(2)) == identity(2),
            "orientation reversal went undetected")
    z = (1, 0, 1, 0)
    h = hopf(z, other=True)
    # The opposite generator passes the radial test but rotates two forms.
    require(dot(h, h) == dot(z, z)**2, "radial false positive")
    require(preserves(True) == (True, False, False), "wrong chirality went undetected")
    print("PASS negatives: conjugated derivative, omitted shear term, reflected sheet, wrong chirality")
    z1, z2 = (1, 2), (-1, -2)
    require(z1 != z2 and power(z1, 2) == power(z2, 2), "missing double fibre")
    require(all(det2(rotation(deriv(z, 2, 1))) > 0 for z in (z1, z2)),
            "two regular sheets must add")
    require(local_model((0, 0), 2)[1] == 0, "branch at the origin")
    require(all(deriv(z, 0, 1) == (0, 0) for z in points), "collapsed slice")
    print("PASS local obstructions: double positive sheet with a branch, collapsed slice")
    print("Scope: exact local algebra and examples only. Global proof requires expert review.")


if __name__ == "__main__":
    main()
