"""Independent, standard-library certificate for the worked example in proof.md.

Standalone interval endpoints use integers in units of 2**-80.
No sampled floating point values enter the checks.
"""
from fractions import Fraction as F
from math import isqrt

D = 1 << 80


class Reject(Exception):
    pass


def require(ok, what):
    if not ok:
        raise Reject(what)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        require(type(lo) is int and type(hi) is int and lo <= hi, "bad endpoints")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        if type(y) is int:
            return I(self.lo + y*D, self.hi + y*D)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        if type(y) is int:
            a, b = self.lo*y, self.hi*y
            return I(min(a, b), max(a, b))
        v = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return I(min(v)//D, -((-max(v))//D))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if type(y) is int:
            require(y > 0, "integer divisor")
            return I(self.lo//y, -((-self.hi)//y))
        require(y.lo > 0, "interval divisor")
        return self * I(D*D//y.hi, -((-D*D)//y.lo))

    def root(self):
        require(self.lo >= 0, "negative radicand")
        z = isqrt(self.hi*D)
        return I(isqrt(self.lo*D), z + int(z*z < self.hi*D))

    def report(self):
        scale = 10**7
        return f"[{self.lo*scale//D},{-((-self.hi*scale)//D)}]"


def num(x):
    t = F(x)*D
    return I(t.numerator//t.denominator, -((-t.numerator)//t.denominator))


def hull(a, b):
    return I(min(a.lo, b.lo), max(a.hi, b.hi))


ZERO, ONE = num(0), num(1)
A = F(17, 20)
B_LO = F(463, 200)
E_LO = F(9, 400)


# Arrays store coefficients f^(j)/j! at a point or over a real cell.
def conv(f, g, j):
    return sum((f[i]*g[j-i] for i in range(j+1)), ZERO)


def mul(f, g):
    return [conv(f, g, j) for j in range(len(f))]


def add(f, g):
    return [x+y for x, y in zip(f, g)]


def scale(f, a):
    return [x*a for x in f]


def inv(f):
    h = [ONE/f[0]]
    for j in range(1, len(f)):
        h.append(-sum((f[i]*h[j-i] for i in range(1, j+1)), ZERO)/f[0])
    return h


def root(f):
    h = [f[0].root()]
    for j in range(1, len(f)):
        cross = sum((h[i]*h[j-i] for i in range(1, j)), ZERO)
        h.append((f[j]-cross)/(2*h[0]))
    return h


def rates(w, e, c0, p0, order, a):
    """Jets of c', p', M', N', A'. The formula for p extends through e=0."""
    t = [w, ONE] + [ZERO]*(order-2)
    one = [ONE] + [ZERO]*(order-1)
    u = inv(add(one, mul(t, t)))
    h = add(scale(one, a+ONE/2), scale(u, -ONE/2))
    d = root(add(one, scale(mul(h, h), e)))
    di = inv(d)
    g = mul(mul(u, u), di)
    q = add(d, scale(mul(mul(h, u), di), e))
    c, p = [c0], [p0]
    dc, dp = [], []
    for j in range(order):
        dc.append(-e*conv(p, g, j))
        dp.append(conv(c, g, j))
        if j+1 < order:
            c.append(dc[-1]/(j+1))
            p.append(dp[-1]/(j+1))
    wd = mul(t, d)
    x = add(mul(wd, c), scale(mul(h, p), e))
    y = add(mul(wd, p), scale(mul(h, c), -1))
    weight = mul(mul(x, q), p)
    n = add(scale(mul(x, x), ONE/3), scale(mul(y, y), e))
    n[0] = n[0]-1
    return dc, dp, mul(weight, y), mul(weight, n), g


def arc_data(a, b, e, cells=24, order=6):
    """Validated forward Taylor integration, with a real Lagrange remainder."""
    require(type(b) in (int, F) and type(cells) is int and type(order) is int, "exact grid")
    b = F(b)
    require(b > 0 and e.lo >= 0 and cells >= 1 and order >= 3, "arc input")
    step = num(b/cells)
    c, p, m, n, angle_integral = ONE, ZERO, ZERO, ZERO, ZERO
    # |p'| <= 1 and |c'| <= sqrt(e), by the exact trigonometric solution.
    spread = I(-step.hi, step.hi)
    dc = spread*e.root()
    for i in range(cells):
        left = num(b*i/cells)
        small = rates(left, e, c, p, order-1, a)
        whole = rates(hull(left, left+step), e, c+dc, p+spread, order, a)

        def increment(f, box):
            value = box[-1]/order
            for j in range(order-2, -1, -1):
                value = value*step + f[j]/(j+1)
            return value*step

        previous = (c, p, m, n, angle_integral)
        c, p, m, n, angle_integral = [
            old+increment(f, box) for old, f, box in zip(previous, small, whole)
        ]
    h = a+num(b*b/(2*(1+b*b)))
    wd = num(b)*(1+e*h*h).root()
    return wd*c+e*h*p, wd*p-h*c, m, n, c, p, e*angle_integral*angle_integral


def arc(b, e, cells=24, order=6, a=None):
    if a is None:
        a = num(A)
    require((e.root()*num(b)).hi < D, "example requires angle below one radian")
    return arc_data(a, b, e, cells, order)[:4]


def centered(x, y, m, n, e, top):
    """Eliminate the height by the positive root of the centroid equation."""
    t = num(top)
    v = y*(x+t)/2
    u = (x+2*t)/6
    length = (-2*m)/(v+(v*v-4*u*m).root())
    residual = n + length*((x*x+t*t)*(x+t)/12
                           + (e*y*y-1)*(x+t)/2
                           + e*y*length*(x+2*t)/3
                           + e*length*length*(x+3*t)/12)
    return length, residual


def lower(b, e, p0, p1, verbose=False):
    require(e > 0 and 0 < p0 < p1, "finite positive lower input")
    x, y, m, n = arc(b, num(e))
    require(x.lo > num(p1).hi and y.lo > 0 and m.hi < 0, "lower geometry")
    l0, r0 = centered(x, y, m, n, num(e), p0)
    l1, r1 = centered(x, y, m, n, num(e), p1)
    require(r0.hi < 0 < r1.lo, "inertia sign change")
    if verbose:
        print("lower X,Y,M,N", *(v.report() for v in (x, y, m, n)))
        print("lower cap height and total N at", p0, l0.report(), r0.report())
        print("lower cap height and total N at", p1, l1.report(), r1.report())


A0, A1 = F(106, 125), F(213, 250)
B0, B1 = F(231, 100), F(233, 100)
EM = F(1, 10)
COST = F(5, 2)


def derivatives(a, e, cells):
    """Enclose partial derivatives w.r.t. e, for every b in [B0,B1]."""
    aa = bb = jj = ZERO
    dm = df = ZERO
    step = num(B0/cells)
    for i in range(cells+1):
        # Full cells through B0, then any prefix of the final interval.
        if i < cells:
            w = hull(num(B0*i/cells), num(B0*(i+1)/cells))
            length = step
        else:
            w = hull(num(B0), num(B1))
            length = hull(ZERO, num(B1-B0))
        u = ONE/(1+w*w)
        h = a+(1-u)/2
        d = (1+e*h*h).root()
        de = h*h/(2*d)
        g = u*u/d
        bg = g/(d*d)
        jg = bg*h*h
        part = hull(ZERO, length)
        ay, by, jy = aa+part*g, bb+part*bg, jj+part*jg
        aa, bb, jj = aa+length*g, bb+length*bg, jj+length*jg
        z2 = e*ay*ay
        require(0 <= z2.lo and z2.hi < D, "angle range")
        # Alternating series and monotonicity of sinc on [0,1].
        c = 1-z2/2+hull(ZERO, z2*z2/24)
        sinc = 1-z2/6+hull(ZERO, z2*z2/120)
        p = ay*sinc
        ce = -p*by/2
        integral = hull(sinc, ONE)/3
        pe = -(jy*sinc + ay*ay*by*integral)/2
        x, y = w*d*c+e*h*p, w*d*p-h*c
        xe = w*(de*c+d*ce)+h*(p+e*pe)
        ye = w*(de*p+d*pe)-h*ce
        q = d+e*h*u/d
        qe = de+h*u*(1-e*de/d)/d
        weight = x*q*p
        we = xe*q*p+x*qe*p+x*q*pe
        cost = num(COST)
        f = x*x/3+e*y*y-1-cost*y
        fe = 2*x*xe/3+y*y+(2*e*y-cost)*ye
        dm = dm+length*(we*y+weight*ye)
        df = df+length*(we*f+weight*fe)
    return dm, df, y


def derivative_cover(a, pieces=8, cells=128, verbose=False):
    bounds = []
    for i in range(pieces):
        e = hull(num(EM*i/pieces), num(EM*(i+1)/pieces))
        dm, df, y = derivatives(a, e, cells)
        bounds.append((dm.lo, df.lo, y.lo))
    m, f, y = map(min, zip(*bounds))
    if verbose:
        print("uniform lower bounds for M_e, (N-5M/2)_e, Y", *[t*10**7//D for t in (m, f, y)])
    require(m > 0 and f > 0 and y > num(F(9, 20)).hi, "derivative or height test")


def geometry(a0, a1, b0, b1, emax, cost):
    require(0 < a0 < a1 and 0 < b0 < b1 and emax > 0, "parameter order")
    h = a0+b0*b0/(2*(1+b0*b0))
    coef = (1+b0*b0)*h*h-4*a1*a1
    require(coef > 0 and b0*b0 + emax*coef > 6, "missing inverse inertias")
    require(emax*b1*b1 < 1, "angle bound")
    require(F(20, 9)+emax*2*a1 < cost, "cap comparison")


def signs(a, b, e, sm, sn=0, fine=False, verbose=False):
    _, _, m, n = arc(b, num(e), 36 if fine else 24, 8 if fine else 6, a)
    require(sm in (-1, 1) and sn in (-1, 0, 1), "sign input")
    require((sm*m).lo > 0 and (not sn or (sn*n).lo > 0), "chord signs")
    if verbose:
        print("b,e", b, e, "M", m.report(), "N", n.report())


def main():
    print("PC-91418. Interval reports and derivative/height bounds in units of 1e-7.")
    print("height range", A0, "to", A1)
    geometry(A0, A1, B0, B1, EM, COST)
    a = hull(num(A0), num(A1))
    derivative_cover(a, verbose=True)
    signs(a, B1, 0, -1, verbose=True)
    signs(a, B0, F(1, 20), 1, verbose=True)
    signs(a, B0, F(13, 500), -1, 1, verbose=True)
    signs(a, B1, F(77, 5000), 1, -1, verbose=True)
    print("at a = 17/20")
    signs(num(A), F(232043, 100000), F(205276, 10**7), -1, 1, True, True)
    signs(num(A), F(232044, 100000), F(20520, 10**6), 1, -1, True, True)
    lower(B_LO, E_LO, 1, 2, True)
    bad = [
        ("zero inverse inertia as a plate", lambda: lower(B_LO, F(0), 1, 2)),
        ("wrong cap geometry", lambda: lower(B_LO, E_LO, 1, 3)),
        ("no inertia sign change", lambda: lower(B_LO, E_LO, F(3, 2), 2)),
        ("incomplete cover", lambda: geometry(A0, A1, B0, B1, F(2, 25), COST)),
        ("insufficient cap multiplier", lambda: geometry(A0, A1, B0, B1, EM, 2)),
        ("reversed chord sign", lambda: signs(a, B0, F(13, 500), 1, 1)),
        ("nonpositive divisor", lambda: ONE/I(-D, D)),
        ("negative square root", lambda: (-ONE).root()),
    ]
    for name, test in bad:
        try:
            test()
        except Reject as err:
            print("rejected", name, "-", err)
            continue
        raise RuntimeError("accepted damaged test: " + name)
    print("PASS: chord tests over [0.848,0.852] and 2.32043 < b*(17/20) < 2.32044")


if __name__ == "__main__":
    main()
