"""Finite exact checks for the accompanying proof. Python standard library only."""
from fractions import Fraction as F
from itertools import product


def require(ok, what):
    if not ok:
        raise AssertionError(what)


# A first jet has coordinates (value, d_tau, d_x). The second derivatives
# used to initialize the jets of P_tau and Q_tau come from the wave map.
class Jet:
    def __init__(self, value, dt=0, dx=0):
        self.v, self.t, self.x = map(F, (value, dt, dx))

    def __add__(self, other):
        b = jet(other)
        return Jet(self.v + b.v, self.t + b.t, self.x + b.x)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.t, -self.x)

    def __sub__(self, other):
        return self + (-jet(other))

    def __rsub__(self, other):
        return jet(other) + (-self)

    def __mul__(self, other):
        b = jet(other)
        return Jet(self.v*b.v, self.t*b.v+self.v*b.t, self.x*b.v+self.v*b.x)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = jet(other)
        return self * Jet(1/b.v, -b.t/b.v**2, -b.x/b.v**2)

    def __rtruediv__(self, other):
        return jet(other) / self

    def __eq__(self, other):
        b = jet(other)
        return (self.v, self.t, self.x) == (b.v, b.t, b.x)


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def mm(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)]
            for i in range(2)]


def current(r, q, u, qt):
    # Build M^{-1} and its directional factor dM separately, with r = exp P.
    inv = [[1/r+r*q*q, -r*q], [-r*q, r]]
    dm = [[r*u, r*(u*q+qt)],
          [r*(u*q+qt), -u/r+r*u*q*q+2*r*q*qt]]
    return mm(inv, dm)


def residual(w, t):
    u, v, x, y = w
    return (u.t-t.v*x.x-v.v**2+y.v**2,
            v.t-t.v*y.x+u.v*v.v-x.v*y.v,
            x.t-t.v*u.x+x.v,
            y.t-t.v*v.x-(u.v-1)*y.v+x.v*v.v)


def invert(w, r, q):
    u, v, x, y = w
    d = q*q+1/(r*r)
    # Differentiate the quotient in the target, without using the matrix.
    def pair(f, g):
        dq = g/r
        dd = 2*q*dq-2*f/(r*r)
        return f+dd/d, r*(dq-q*dd/d)
    return (*pair(u, v), *pair(x, y)), r*d, q/d


def ernst(w):
    u, v, x, y = w
    return (1-u, -y, -x, -v)


def audit_jet(k, r0, q0, t0, bad):
    p, px, qt, qx, ptx, qtx, pxx, qxx = [
        F((k*(2*i+3)+i*i+7) % 23-11, i+2) for i in range(8)]
    ptt = t0**2*pxx + r0**2*(qt**2-t0**2*qx**2)
    qtt = t0**2*qxx - 2*(p*qt-t0**2*px*qx)
    t, r, q = Jet(t0, -t0), Jet(r0, p*r0, px*r0), Jet(q0, qt, qx)
    u, v = Jet(p, ptt, ptx), r*Jet(qt, qtt, qtx)
    x, y = t*Jet(px, ptx, pxx), t*r*Jet(qx, qtx, qxx)
    w = (u, v, x, y)
    require(not any(residual(w, t)), 'wave-map reduction')
    for sign in (-1, 1):
        a, b = u+sign*x, v+sign*y
        require(a.t-sign*t0*a.x == -sign*x.v+v.v**2-y.v**2, 'u transport')
        require(b.t-sign*t0*b.x == -b.v/2+(F(1, 2)-a.v)*(v-sign*y).v,
                'w transport')
    j, h = current(r, q, u, v/r), current(r, q, x, y/r)
    hj, jh = mm(h, j), mm(j, h)
    require(j[1][0] == r*v and j[0][0] == u-q*r*v, 'momentum')
    require(j[0][1] == 2*q*u+v/r-q*q*r*v, 'upper current')
    require(j[0][0] == -j[1][1], 'traceless')
    require(mm(j, j)[0][0] == u*u+v*v, 'squared speed')
    for i, l in product(range(2), repeat=2):
        c = (hj[i][l]-jh[i][l]).v
        require(j[i][l].t == t0*h[i][l].x, 'divergence')
        left = h[i][l].t+h[i][l].v-t0*j[i][l].x
        require(left == c, 'commutator')
        bad['reversed commutator'] |= left != -c
    star, rs, qs = invert(w, r, q)
    require(invert(star, rs, qs) == (w, r, q), 'I squared')
    require(not any(residual(star, t)), 'inversion PDE')
    require(rs*star[1] == v/r-q*q*r*v+2*q*u, 'inverted B')
    require(sum(f*f for f in star) == sum(f*f for f in w), 'energy')
    g = ernst(w)
    require(ernst(g) == w and not any(residual(g, t)), 'Ernst PDE')
    require((-r*v).t == (-t*r*y).x, 'Ernst potential')
    require(g[1]/(t*r) == -Jet(qx, qtx, qxx), 'Ernst momentum')
    wrong = (1-u, -v, -x, -y)
    bad['missing Ernst exchange'] |= any(z != 0 for z in residual(wrong, t))
    energy = sum(f*f for f in w)
    require(energy.x == (2*(u*x+v*y)/t).t, 'constraint compatibility')
    # Expansion by direct metric differentiation in an unscaled orbit basis.
    orbit = [[t*r, t*r*q], [t*r*q, t*(1/r+r*q*q)]]
    change = [[1, -q0], [0, 1]]
    dt = [[-a.t for a in row] for row in orbit]
    m = mm(mm(list(zip(*change)), dt), change)
    require(m[0][0]/(t0*r0) == 1-u.v and m[1][1]*r0/t0 == 1+u.v,
            'orbit diagonals')
    require(m[0][1]/t0 == -v.v, 'orbit off diagonal')
    bad['opposite expansion sign'] |= m[0][1]/t0 != v.v


def spectrum(a):
    den = 3+a*a
    return tuple(z/den for z in (a*a-1, 2*(1-a), 2*(1+a)))


def main():
    bad = dict.fromkeys(['reversed commutator', 'missing Ernst exchange',
                         'opposite expansion sign', 'false spike counted',
                         'linear zero in cubic profile', 'dropping zero-endpoint term',
                         'nonzero nilpotent limit'], False)
    rows = list(product((F(1, 3), F(1), F(5)), (F(-2), F(0), F(1, 4)),
                        (F(1), F(2, 7), F(1, 101))))
    for k, row in enumerate(rows, 1):
        audit_jet(k, *row, bad)
    print('PASS wave map, transport, currents, I, G, constraints, orbit expansion:',
          len(rows), 'rational jets')
    for k in range(-40, 41):
        a = F(k, 4)
        p = spectrum(a)
        require(sum(p) == sum(x*x for x in p) == 1, 'Kasner relations')
        require(sorted(spectrum(-a)) == sorted(p), 'frame swap')
        bad['false spike counted'] |= a != 0 and sorted(spectrum(-a)) == sorted(p)
    require(min(spectrum(F(3, 2))) == F(-4, 21), 'centre')
    require(min(spectrum(F(1, 2))) == F(-3, 13), 'exterior')
    print('PASS 81 signed velocities, including 0 and both Taub signs')
    print('PASS cubic example: minimum exponents -4/21 and -3/13')
    for xi in map(F, (-3, -2, -1, 0, 1, 2, 3)):
        # Evaluate the limiting target transformation with exp(P) Q = xi^3.
        w = tuple(map(Jet, (F(1, 2), 0, 0, 0)))
        iw, _, _ = invert(w, Jet(7), Jet(xi**3/7))
        u, _, _, y = ernst(iw)
        require(u.v == 1-(xi**6-1)/(2*(xi**6+1)), 'profile U')
        require(y.v == -xi**3/(1+xi**6), 'profile Y')
        bad['linear zero in cubic profile'] |= y.v != -xi/(1+xi**2)
    # Exact geodesic tail at a pole, with a=1, b=2 and q=0.
    # Start at negative slope -1 with Q=-1, then invert.
    for n in (3, 10, 100):
        w = tuple(map(Jet, (-1, 0, 0, 0)))
        iw, r, q = invert(w, Jet(F(1, n)), Jet(-1))
        require(r*iw[1] == 2, 'tail momentum')
        require(r.v**2*q.v == -1-F(1, n*n), 'tail ratio')
        _, _, restored = invert(iw, r, q)
        require(restored.v == -1, 'pole limit')
        bad['dropping zero-endpoint term'] |= restored.v != 0
    print('PASS seven profile samples and three exact pole-tail samples')
    # A nonzero nilpotent matrix J with J12=1 cannot have C J symmetric
    # for positive definite C, as its off-diagonal difference is C11.
    for c in ([[1, 0], [0, 1]], [[2, 1], [1, 1]]):
        cj = mm(c, [[0, 1], [0, 0]])
        bad['nonzero nilpotent limit'] |= cj[0][1] != cj[1][0]
    eps, delta = F(1, 10000), F(1, 100)
    require(eps+2*eps/(1-4*delta) < delta and 1-7*delta > delta,
            'bootstrap margins')
    print('PASS strict matrix bootstrap margins')
    for name, rejected in bad.items():
        require(rejected, name)
        print('REJECT', name)
    print('Local algebra tests only. The analytic and measure arguments are in proof.md.')


if __name__ == '__main__':
    main()
