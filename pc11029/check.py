"""Exact local checks for PC-11029. Standard library only, no files or network."""
from fractions import Fraction as F
from itertools import permutations, product


def require(test, message):
    if not test:
        raise ValueError(message)


class Q:
    """x + y sqrt(13)."""
    def __init__(self, x=0, y=0):
        self.x, self.y = F(x), F(y)

    def __eq__(self, b):
        b = field(b)
        return self.x == b.x and self.y == b.y

    def __add__(self, b):
        if isinstance(b, Jet):
            return NotImplemented
        b = field(b)
        return Q(self.x + b.x, self.y + b.y)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.x, -self.y)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if isinstance(b, Jet):
            return NotImplemented
        b = field(b)
        x, y, u, v = self.x, self.y, b.x, b.y
        return Q(x*u + 13*y*v, x*v + y*u)

    __rmul__ = __mul__

    def inverse(self):
        scale = self.x*self.x - 13*self.y*self.y
        return Q(self.x/scale, -self.y/scale)

    def __truediv__(self, b):
        return self * field(b).inverse()

    def __rtruediv__(self, b):
        return b * self.inverse()

    def sign(self):
        if self.y == 0:
            return (self.x > 0) - (self.x < 0)
        if self.y < 0:
            return -(-self).sign()
        return 1 if self.x >= 0 or self.x*self.x < 13*self.y*self.y else -1


def field(x):
    return x if isinstance(x, Q) else Q(x)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def reflect(p, i):
    return tuple((-x if j == i else x+2*p[i])/(1+2*p[i])
                 for j, x in enumerate(p))


def cycle(error=0):
    d = Q(0, 1)
    u = (3+d)/2
    p = tuple(x/(1+u+u*u) for x in (-u, 1+u, u*(1+u)))
    rows, walls = [], []
    for j in range(9):
        require(sum(p) == dot(p, p) == 1 and p not in rows, "cycle")
        if j >= 3:
            old = rows[j-3]
            require(p == old[-1:] + old[:-1], "rotation")
        i, = [k for k in range(3) if p[k].sign() < 0]
        pos = [x for x in p if x.sign() > 0]
        if (pos[0]-pos[1]).sign() > 0:
            pos.reverse()
        require(pos[1]/pos[0] == u-(j % 3), "parameter")
        require((pos[0]+p[i]).sign() > 0 and (1+2*p[i]).sign() > 0, "gap")
        rows.append(p)
        walls.append(i)
        p = reflect(p, i)
    require(p == rows[0], "period")
    m = ((1+d)/3+error, -(1+d)/6-error, (5-d)/6)
    require(sum(m) == 1 and [x.sign() for x in m] == [1, -1, 1], "octant")
    forms = [tuple(1-x for x in p) for p in rows]
    require([dot(m, row) for row in forms] ==
            [Q(4)/3, 0, (7+d)/6, Q(-2)/3, 0, (2-d)/3, Q(4)/3, 2, (1+d)/6],
            "twist offsets")
    x, y = forms[1], forms[4]
    cross = tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))
    require(cross == m and sum(cross) == 1, "transversality")
    for j in (1, 4):
        i, h = walls[j], walls[j-1]
        k = 3-i-h
        p = rows[j]
        require((p[k]-p[h]).sign() > 0 and reflect(p, h) == rows[j-1],
                "incoming wall")
        l = reflect(p, i)
        coef = sum(l[t]*(1-l[t])*v for t, v in
                   [(i, l[h]+l[k]-2*l[i]), (h, l[i]-l[k]), (k, l[i]-l[h])])
        require(coef == l[i]*(1-l[i])*(2-3*l[i]) and coef != 0, "Codazzi")
    return rows[1][1], rows[1][0], rows[1][2]


def constraint_at(p, n, old=False):
    """Here n contains the signed structure variables."""
    r = tuple((n[i]**2 - (n[i-2]-n[i-1])**2)*F(1,2) for i in range(3))
    R = sum(r)
    dn = [(-2*p[i]-R)*n[i] for i in range(3)]
    dp = [r[i]-R*p[i] for i in range(3)]
    # Direct chain rule on the three squares and three differences defining r.
    dr = [n[i]*dn[i] - (n[i-2]-n[i-1])*(dn[i-2]-dn[i-1]) for i in range(3)]
    actual = sum(dr)
    candidate = (-4*dot(p,r) if old else -2*R+2*dot(p,r)) - 2*R*R
    require(actual == candidate, "scalar curvature derivative")
    C = dot(p,p)-1-R
    require(sum(dp) == 0 and 2*dot(p,dp)-actual == -2*R*C, "constraints")
    return C, actual


def constraints():
    # On p3=1-p1-p2 the residuals are polynomials of degree <=2 in each
    # independent p and <=4 in each signed n. A product grid certifies zero.
    for i, j in product(range(3), repeat=2):
        for n in product(range(-2,3), repeat=3):
            constraint_at((i,j,1-i-j), n)
    p, n = (F(5,6), F(1,6), F(0)), (F(1,3), F(-1,3), F(1,3))
    require(constraint_at(p,n) == (0,F(23,162)), "constrained type VIII example")
    print("PASS constraint propagation by polynomial grid (1125 nodes), R' = 23/162 on sample")
    negative(lambda: constraint_at(p,n,old=True), "scalar curvature derivative")


def kasner(y):
    return tuple(x/(1+y+y*y) for x in (-y, 1+y, y*(1+y)))


def era(digit):
    # The labelled permutation is cyclic after an odd-length era.
    for tail in (Q(3), Q(7)/2, Q(6)):
        p = kasner(digit + 1/tail)
        for _ in range(digit):
            i, = [j for j in range(3) if p[j].sign() < 0]
            p = reflect(p, i)
        q = kasner(tail)
        require(p == (q[2], q[0], q[1]), "era permutation")


def sheet_coordinates():
    # The derivative of the incoming parameter must not be tangent to either zero.
    d = Q(0, 1)
    y = (3+d)/2
    z = y-1
    den = 1+z+z*z
    p = kasner(z)
    derivative = tuple((u-(1+2*z)*x)/den for u,x in zip((-1,1,1+2*z),p))
    m = ((1+d)/3, -(1+d)/6, (5-d)/6)
    for seq in ((1,0,2), (2,1,0)):
        row = tuple(p[i] for i in seq)
        v = tuple(derivative[i] for i in seq)
        require(dot(row,m) == 1 and dot(v,m) != 0, "sheet Jacobian")
        require(dot(v,row) == sum(v) == 0, "circle tangent")


def finite_prefix(length):
    # A finite check of the residue scheduling rule, not a recurrence test.
    word = []
    for k in range(1, length + 1):
        for n in range(1, k + 1):
            for block in product((3,5), repeat=n):
                for residue in range(3):
                    word.extend([3] * ((residue - len(word)) % 3))
                    word.extend(block)
    for n in range(1, length + 1):
        for block in product((3,5), repeat=n):
            for residue in range(3):
                require(any(tuple(word[i:i+n]) == block
                            for i in range(residue,len(word),3)), "missing prefix")


class Jet:
    """Value, first and second derivatives in chart directions 0=t and 3=z."""
    def __init__(self, v, t=0, z=0, tt=0, tz=0, zz=0):
        self.v, self.t, self.z, self.tt, self.tz, self.zz = map(field, (v,t,z,tt,tz,zz))

    def __add__(self, b):
        b = jet(b)
        return Jet(self.v+b.v, self.t+b.t, self.z+b.z, self.tt+b.tt,
                   self.tz+b.tz, self.zz+b.zz)

    __radd__ = __add__

    def __mul__(self, b):
        a, b = self, jet(b)
        return Jet(a.v*b.v, a.t*b.v+a.v*b.t, a.z*b.v+a.v*b.z,
                   a.tt*b.v+2*a.t*b.t+a.v*b.tt,
                   a.tz*b.v+a.t*b.z+a.z*b.t+a.v*b.tz,
                   a.zz*b.v+2*a.z*b.z+a.v*b.zz)

    __rmul__ = __mul__

    def inverse(self):
        u = self.v.inverse()
        dv = self + (-self.v)
        return u*(jet(1) + (-u)*dv + u*u*dv*dv)

    def first(self, i):
        return {0:self.t, 3:self.z}.get(i, ZERO)

    def second(self, i, j):
        return {(0,0):self.tt, (0,3):self.tz, (3,0):self.tz,
                (3,3):self.zz}.get((i,j), ZERO)


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


ZERO = Q()


def power(p):
    # Jet of t**p at t=1.
    return Jet(1, p, tt=p*(p-1))


def pulse(p, z0, bad=False):
    # Unit translation components, exponents ordered as (negative, small, large).
    # Choose a constant fibre shear making B1 zero at the evaluation point.
    a, b, c = p
    s, nu = a+b, 2*(a-b)
    ta, tb = power(2*a), power(2*b)
    lam = ta + tb
    z = Jet(z0, z=1)
    fac = lam*lam + nu*nu*z*z
    # Integrate d eta using t lambda_t/lambda and dB0/dt.
    lograte = (2*a*ta + 2*b*tb)*lam.inverse()
    B = (nu/(2*s))*power(2*s) + (nu if bad else -nu)*z*z*lograte
    B = B + (-B.v)
    g = [[Jet(0) for _ in range(4)] for _ in range(4)]
    g[0][0] = (-1)*fac
    g[1][1] = lam*fac.inverse()
    g[1][2] = g[2][1] = g[1][1]*B
    g[2][2] = fac*power(2*s)*lam.inverse() + g[1][1]*B*B
    g[3][3] = fac*power(2*c)
    return g, nu, lam.v


def curvature(g, dims):
    # Lowered connection, then all-lowered Riemann in a coordinate frame.
    inv = {a:g[a][a].v.inverse() for a in dims}
    G = {(a,b,c):(g[a][c].first(b)+g[a][b].first(c)-g[b][c].first(a))/2
         for a,b,c in product(dims, repeat=3)}
    R = {}
    for a,b,c,d in product(dims, repeat=4):
        if a == b or c == d:
            R[a,b,c,d] = ZERO
            continue
        R[a,b,c,d] = (
            (g[a][d].second(b,c)+g[b][c].second(a,d)
             -g[a][c].second(b,d)-g[b][d].second(a,c))/2
            + sum(inv[e]*(G[e,a,d]*G[e,b,c]-G[e,a,c]*G[e,b,d]) for e in dims))
    Ric = {(b,d):sum(inv[a]*R[a,b,a,d] for a in dims)
           for b,d in product(dims, repeat=2)}
    return inv, Ric, R


def test_metric(p, z, bad=False):
    g, nu, lam = pulse(p, z, bad)
    dims = range(4)
    inv, ric, R = curvature(g, dims)
    require(all(x == 0 for x in ric.values()), "4D Ricci")
    # Test the dual contraction up to a nonzero volume and numerical factor.
    dual = ZERO
    for perm in permutations(dims):
        a,b,c,d = perm
        parity = sum(x > y for i,x in enumerate(perm) for y in perm[i+1:])
        dual += (-1)**parity * sum(inv[e]*inv[f]*R[a,b,e,f]*R[c,d,e,f]
                                  for e,f in product(dims, repeat=2) if e < f)
    require((dual == 0) == (z == 0), "dual invariant")
    if z == 0:
        h, r, _ = curvature(g, range(1,4))
        require(h[1]*r[1,1] == nu*nu/(lam*lam*lam*lam), "axis spatial Ricci")


def negative(case, expected):
    try:
        case()
    except ValueError as err:
        require(str(err) == expected, "wrong rejection")
        print("PASS rejected mutation at", expected)
        return
    raise RuntimeError("mutation was accepted")


if __name__ == "__main__":
    constraints()
    triple = cycle()
    print("PASS exact 9-cycle, rate gaps, transverse zeros at 1 and 4, Codazzi")
    for digit in (3, 5):
        era(digit)
    sheet_coordinates()
    finite_prefix(5)
    print("PASS odd-era samples, both transverse derivatives and prefix schedule to length 5")
    negative(lambda: era(4), "era permutation")
    for z in (0, 1, -1):
        test_metric(triple, z)
        print("PASS exact metric jet at t=1, z=" + str(z) + ", vacuum and dual test")
    print("PASS central spatial Ricci in fibre direction")
    negative(lambda: cycle(F(1,100)), "twist offsets")
    negative(lambda: test_metric(triple, 1, True), "4D Ricci")
    print("Local algebra only. Infinite-time existence requires the written proof.")
