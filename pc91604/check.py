"""Exact local cross-checks for PC-91604. Standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from random import Random


def require(ok, label):
    if not ok:
        raise ValueError(label)


def table(n, fn):
    return [[fn(i, j) for j in range(n)] for i in range(n)]


class Jet:
    """Value, two meridional derivatives, and their 2 by 2 Hessian."""

    def __init__(self, v, x=0, y=0, xx=0, xy=0, yy=0):
        self.v = Q(v)
        self.d = [Q(x), Q(y)]
        self.dd = [[Q(xx), Q(xy)], [Q(xy), Q(yy)]]

    @staticmethod
    def cast(a):
        return a if isinstance(a, Jet) else Jet(a)

    def __add__(self, other):
        a = Jet.cast(other)
        return Jet(self.v+a.v, *(self.d[i]+a.d[i] for i in (0, 1)),
                   *(self.dd[i][j]+a.dd[i][j] for i, j in ((0, 0), (0, 1), (1, 1))))

    __radd__ = __add__

    def __mul__(self, other):
        a = Jet.cast(other)
        return Jet(self.v*a.v, *(self.v*a.d[i]+self.d[i]*a.v for i in (0, 1)),
                   *(self.v*a.dd[i][j]+self.dd[i][j]*a.v
                     +self.d[i]*a.d[j]+self.d[j]*a.d[i]
                     for i, j in ((0, 0), (0, 1), (1, 1))))

    __rmul__ = __mul__

    def __neg__(self):
        return -1*self

    def inv(self):
        t = self + (-self.v)
        return Jet(1/self.v) + (-1/self.v**2)*t + t*t*(1/self.v**3)

    def d1(self, i):
        return self.d[i] if i < 2 else Q(0)

    def d2(self, i, j):
        return self.dd[i][j] if max(i, j) < 2 else Q(0)


def inverse(g):
    n = len(g)
    a = [[g[i][j].v for j in range(n)] + [Q(i == j) for j in range(n)]
         for i in range(n)]
    for i in range(n):
        pivot = next(j for j in range(i, n) if a[j][i])
        a[i], a[pivot] = a[pivot], a[i]
        a[i] = [v/a[i][i] for v in a[i]]
        for j in range(n):
            if j != i:
                a[j] = [v-a[j][i]*w for v, w in zip(a[j], a[i])]
    return [row[n:] for row in a]


def geometry(g):
    """Coordinate Ricci from differentiated Christoffel symbols."""
    n = len(g)
    I = range(n)
    inv = inverse(g)
    dinv = [table(n, lambda i, j: -sum(inv[i][k]*g[k][l].d1(b)*inv[l][j]
                                        for k, l in product(I, repeat=2))) for b in I]

    def lower(k, i, j):
        return (g[k][j].d1(i)+g[k][i].d1(j)-g[i][j].d1(k))/2

    def dlower(b, k, i, j):
        return (g[k][j].d2(i, b)+g[k][i].d2(j, b)-g[i][j].d2(k, b))/2

    conn = [table(n, lambda i, j: sum(inv[k][l]*lower(l, i, j) for l in I))
            for k in I]

    def dc(b, k, i, j):
        return sum(dinv[b][k][l]*lower(l, i, j) + inv[k][l]*dlower(b, l, i, j)
                   for l in I)

    def ric(i, j):
        return (sum(dc(k, k, i, j)-dc(j, k, i, k) for k in I)
                + sum(conn[k][k][l]*conn[l][i][j]-conn[k][j][l]*conn[l][i][k]
                      for k, l in product(I, repeat=2)))

    return inv, conn, table(n, ric)


def project(h, lapse2, omega):
    # Coordinates x, y, phi, t. The unnormalized normal is d_t + omega d_phi.
    g = table(4, lambda i, j: h[i][j] if max(i, j) < 3 else Jet(0))
    g[2][3] = g[3][2] = -h[2][2]*omega
    g[3][3] = h[2][2]*omega*omega + (-lapse2)
    inv, _, ric = geometry(g)
    rn = [ric[3][i]+omega.v*ric[2][i] for i in range(4)]
    rnn = (rn[3]+omega.v*rn[2])/lapse2.v
    scalar = sum(inv[i][j]*ric[i][j] for i, j in product(range(4), repeat=2))
    return table(3, lambda i, j: ric[i][j]+rnn*h[i][j].v), rn[:3], rnn+scalar/2


def arbitrary_jets():
    rng = Random(91604)

    def jet(v):
        return Jet(v, *(Q(rng.randrange(-8, 9), 7) for _ in range(5)))

    I = range(3)
    for case in range(8):
        h = table(3, lambda i, j: Jet(0))
        h[0][0], h[1][1], h[2][2] = jet(2+case), jet(3), jet(4)
        h[0][1] = h[1][0] = jet(Q(1, 3))
        lapse, omega = jet(Q(4, 5)), jet(Q(2, 7))
        projected, _, _ = project(h, lapse*lapse, omega)
        inv, conn, ric = geometry(h)
        hess = table(3, lambda i, j: lapse.d2(i, j)
                     - sum(conn[k][i][j]*lapse.d1(k) for k in I))
        lap = sum(inv[i][j]*hess[i][j] for i, j in product(I, repeat=2))
        qq = table(3, lambda i, j: h[2][2].v*omega.d1(i)*omega.d1(j)/(4*lapse.v**2))
        norm2 = sum(inv[i][j]*qq[i][j] for i, j in product(I, repeat=2))
        require(norm2 > 0, "nontrivial dragging test")
        for i, j in product(I, repeat=2):
            s = ric[i][j]+(lap*h[i][j].v-hess[i][j])/lapse.v
            c = 2*(norm2*h[i][j].v*(1+(i == j == 2))-qq[i][j])
            require(projected[i][j] == s-c, "Ricci projection")
            if i == j == 2:
                require(projected[i][j] != s+c, "wrong rotation sign escaped")
    print("PASS 8 exact meridional jet tests, 72 projected Ricci entries")
    print("PASS negative control: reversed rotation sign rejected in all 8 tests")


def local_variation():
    # h = ds^2 / N^2 + b^2 dy^2 + c^2 dphi^2. All jets vary with s and y.
    # The variation before surface integration has a lapse divergence term.
    rng = Random(139)
    for case in range(8):
        n, b, c = [Jet(i, *(Q(rng.randrange(-9, 10), 11) for _ in range(5)))
                   for i in (2, 3, 4)]
        h = table(3, lambda i, j: Jet(0))
        h[0][0], h[1][1], h[2][2] = (n*n).inv(), b*b, c*c
        projected, _, _ = project(h, n*n, Jet(0))
        trace = projected[1][1]/b.v**2 + projected[2][2]/c.v**2
        gauss = -(c.dd[1][1]/b.v - c.d[1]*b.d[1]/b.v**2)/(b.v*c.v)
        area = b*c
        # F density = area * N * N_s - N^2 * area_s / 2.
        derivative = (n.d[0]**2+n.v*n.dd[0][0]
                      - n.v**2*area.dd[0][0]/(2*area.v))
        lap = (n.dd[1][1]+n.d[1]*(c.d[1]/c.v-b.d[1]/b.v))/b.v**2
        inv = n.inv()
        lap_inv = (inv.dd[1][1]+inv.d[1]*(c.d[1]/c.v-b.d[1]/b.v))/b.v**2
        # The pointwise normal-flux variation includes -Delta(log N).
        # The symmetric Laplacians from H and the trace give |grad log N|^2.
        square = (n.d[1]/(b.v*n.v))**2
        div = lap/n.v-square
        rhs = trace/2 - gauss + (lap/n.v+n.v*lap_inv)/2
        require(derivative == rhs-div, "local first variation")
        require(rhs == trace/2 - gauss + square, "angular square")
        require(derivative != rhs, "missing divergence escaped")
    print("PASS 8 local flux variations with angular lapse and nonround leaf jets")
    print("PASS negative control: omission of the pointwise divergence rejected")


def shifted(a, j):
    # Ascending powers of 1/r in r^4 (T_* - 9 j^2/r^6).
    coeff = [Q(2, 5), -Q(11, 20), -9*j*j, Q(0), Q(0), Q(0)]
    for i, v in enumerate([1, -Q(109, 100), Q(1, 5), -Q(11, 100)]):
        coeff[i] -= (4+3*i)*a*v
        coeff[i+2] += 4*a*a*v
    return [90000*sum(comb(5-i, k)*v for i, v in enumerate(coeff) if 5-i >= k)
            for k in range(6)]


def sample(r, sin, cos, a, j):
    # Local time and azimuth coordinates set exp(psi)=1, omega=0 at this point.
    z = Jet(r, 1)
    u = z.inv()
    f = 1 + (-Q(109, 100))*u + Q(1, 5)*u*u + (-Q(11, 100))*u*u*u
    sp, spp = 2*a/r**3, -6*a/r**4
    e2 = Jet(1, 2*sp, 0, 2*spp+4*sp**2)
    w = Jet(0, -3*j/r**4, 0, -3*j*(sp-4/r)/r**4)
    sn = Jet(sin, 0, cos, 0, 0, -sin)
    h = table(3, lambda i, k: Jet(0))
    h[0][0], h[1][1], h[2][2] = f.inv(), z*z, z*z*sn*sn
    p, mom, density = project(h, e2*f, w)
    require(all(v == 0 for v in mom), "momentum")
    require(all(p[i][k] == 0 for i, k in product(range(3), repeat=2) if i != k),
            "off-diagonal entries")
    t = sum(v*(r-1)**k for k, v in enumerate(shifted(a, 0)))/(90000*r**9)
    q2 = 9*j*j*sin**2/(4*r**6)
    expected = [4*a*f.v/r**4, t-2*q2, t-4*q2]
    require([p[i][i]/h[i][i].v for i in range(3)] == expected, "NEC eigenvalues")
    require(density == 2*(Q(1, 10)/r**2-Q(11, 100)/r**3)/r**2-q2, "density")
    return min(expected), density


def examples():
    a, j = Q(1, 15), Q(1, 20)
    coeff = shifted(a, j)
    require(coeff == [2835, 21837, 67241, 92695, 56280, 12000], "coefficients")
    print("PASS shifted polynomial:", *coeff)
    for r in (Q(101, 100), Q(3, 2), Q(5), Q(15)):
        for sn, cs in [(Q(3, 5), Q(4, 5)), (Q(1), Q(0))]:
            least, density = sample(r, sn, cs, a, j)
            require(least > 0 and (r > Q(11, 10) or density < 0), "stress signs")
    print("PASS 8 exact rotating points, mixed Ricci, NEC eigenvalues and density")
    for aa, jj in [(Q(1, 30), Q(0)), (a, Q(1, 10))]:
        least, _ = sample(Q(101, 100), Q(1), Q(0), aa, jj)
        require(least < 0, "false NEC positive")
        print(f"PASS negative control: NEC fails at r=101/100, equator, a={aa}, j={jj}")


if __name__ == "__main__":
    arbitrary_jets()
    local_variation()
    examples()
    print("Local algebra checks only. The global argument requires expert review.")
