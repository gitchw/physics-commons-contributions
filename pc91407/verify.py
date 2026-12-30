"""PC-91407 coefficient certificate. Python 3.9+, standard library, no input."""
from fractions import Fraction as Q
from math import comb, isqrt

# Coefficients of x^i r^j, outer index j. Zero padding is implicit.
P = [
    [0, 0, 0, -12, 44, -52, 22, -3],
    [0, -168, 752, -1288, 1088, -484, 104, -8],
    [-120, 588, -1100, 1132, -812, 418, -128, 16],
    [48, -160, 272, -292, 160, -32],
    [0, 8, -18, 9],
]


def require(test, msg):
    if not test:
        raise ValueError(msg)


def poly(table, x, r):
    v = 0
    for row in reversed(table):
        t = 0
        for a in reversed(row):
            t = t*x + a
        v = v*r + t
    return v


def algebra(table):
    # Polynomial identity after clearing denominators. Both sides
    # have bidegree at most (10, 6). Evaluate on a larger integer grid.
    for x in range(13):
        for r in range(9):
            b, m = 2-x, 1+x*r
            N, K = x*(1+r)**2, (1-x)*(2*r+x*(3-x))
            q = r*(x*x-2*x+2)+x
            a = -N-K-2*r*K
            d = -(N+K)*b + 2*(m+1)*K
            lhs = (1-x)*((9*N*N-14*N*K-3*K*K)*b
                         + 2*(3*K+N)*K*(m+1-b*r))
            lhs -= m*(a*d+4*q*m*K*b+2*q*(1-x)*(a*b+d))
            require(lhs == x*(r+1)*poly(table, x, r), "algebra")
            require((1-x)**2*q-m*K == -2*x*(r+1)**2*(1-x), "denominator")
            require((x+r)*q == r*K+x*N, "addition")


def shift(table, x0, r0, dx=1, dr=1):
    return [[sum(a*comb(i, u)*comb(j, v)*x0**(i-u)*r0**(j-v)
                 for j, row in enumerate(table) if j >= v
                 for i, a in enumerate(row) if i >= u)*dx**u*dr**v
             for u in range(8)] for v in range(5)]


def shallow():
    # Map the closed rectangle to a unit square and convert to Bernstein form.
    t = shift(P, 0, Q(4, 5), Q(3, 10), Q(1, 5))
    worst = max(sum(t[v][u]*Q(comb(i, u)*comb(j, v), comb(7, u)*comb(4, v))
                    for u in range(i+1) for v in range(j+1))
                for i in range(8) for j in range(5))
    require(worst < -8, "shallow polynomial")
    return worst


# Endpoints are integers in units of 10^-32.
S = 10**32


class I:
    __slots__ = ("l", "u")

    def __init__(self, l, u):
        require(type(l) is int and type(u) is int and l <= u, "interval")
        self.l, self.u = l, u

    def __neg__(self):
        return I(-self.u, -self.l)

    def __add__(self, other):
        y = point(other)
        return I(self.l + y.l, self.u + y.u)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        y = point(other)
        a = (self.l*y.l, self.l*y.u, self.u*y.l, self.u*y.u)
        return I(min(a)//S, -(-max(a)//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = point(other)
        require(y.l > 0, "nonpositive divisor")
        return self * I(S*S//y.u, -(-S*S//y.l))

    def __rtruediv__(self, other):
        return point(other) / self

    def sqrt(self):
        require(self.l >= 0, "negative radicand")
        return I(isqrt(S*self.l), isqrt(S*self.u)+1)


def point(y):
    if isinstance(y, I):
        return y
    require(isinstance(y, (int, Q)), "exact input")
    return I(y*S//1, -(-y*S//1))


def hull(a, b):
    return I(point(a).l, point(b).u)


def tanh(v):
    # exp(2v) via exp(v/8)^16. Bound the remaining series geometrically.
    w = v/8
    require(0 <= w.l <= w.u <= S, "exponential range")
    t = e = point(1)
    for j in range(1, 33):
        t = t*w/j
        e = e+t
    e = e+I(0, (2*t*w/33).u)
    for _ in range(4):
        e = e*e
    # increasing transform, avoid interval dependency
    return 1-2/(e+1)


def omega(h, k):
    t = tanh(h*k)
    y = (k*t).sqrt()
    v = k*(1-t*t)
    return y, k*v/(2*y), (t+h*v)/(2*y)


def gap(h, f):
    a, ah, af = omega(h, f)
    b, bh, bf = omega(h, f+2)
    c, ch, _ = omega(h, point(1))
    return a+b-2*c, ah+bh-2*ch, af+bf


def bracket(h, left, right):
    require(0 < left < right < S, "resonance endpoints")
    mid = (h.l+h.u)//2
    center = I(mid, mid)
    offset = h-center
    for k, sign in ((left, -1), (right, 1)):
        f = I(k, k)
        enc = gap(center, f)[0] + offset*gap(h, f)[1]
        require((sign*enc).l > 0, "resonance signs")
    return I(left, right)


def root(h):
    # Newton predictions are hints only. Each enclosure is separately proved.
    mid = (h.l+h.u)//2
    center = I(mid, mid)
    k = 3*S//10
    for _ in range(6):
        g, _, df = gap(center, I(k, k))
        k -= (g/df).l
    rad = max(10**7, (h.u-h.l)//4)
    for _ in range(6):
        try:
            return bracket(h, k-rad, k+rad)
        except ValueError as err:
            if str(err) != "resonance signs":
                raise
            rad *= 2
    raise ValueError("unbracketed resonance")


X0, R0 = Q(2, 5), Q(4, 5)
T = shift(P, X0, R0)
TX = [[i*a for i, a in enumerate(row) if i] for row in T]
TR = [[j*a for a in row] for j, row in enumerate(T) if j]


def bubble(h):
    f = root(h)
    _, gh, gf = gap(h, f)
    fp = -gh/gf
    c, cp, _ = omega(h, point(1))
    a, ah, af = omega(h, f)
    x = a/c
    xp = (ah+af*fp-x*cp)/c
    r = f/x
    rp = (fp-r*xp)/x
    u, v = x-X0, r-R0
    num = -poly(T, u, v)
    der = -poly(TX, u, v)*xp-poly(TR, u, v)*rp
    d = (1+r)*(1+r)*(1+r)*(1-x)*(x*(2-x)).sqrt()
    scale = h.sqrt()*c/(16*d)
    logder = 1/(2*h)+cp/c-3*rp/(1+r)+xp/(1-x)-(1-x)*xp/(x*(2-x))
    return scale*num, scale*(der+num*logder)


def sideband(h):
    t = tanh(h)
    v = 1-t*t
    vp = -2*t*v
    g = (9*t-10/t+9/(t*t*t))/8
    gp = (9+10/(t*t)-27/(t*t*t*t))*v/8
    n = 1+v/2+3*v*v*h/(4*t)
    np = vp/2+3*((2*v*vp*h+v*v)/t-v*v*v*h/(t*t))/4
    a, ap = t+h*v, 2*v+h*vp
    d = h-a*a/(4*t)
    dp = 1-a*ap/(2*t)+a*a*v/(4*t*t)
    scale = (h/t).sqrt()/2
    y = g-n/d
    return scale*y, scale*(gp-np/d+n*dp/(d*d)+y*(1/h-v/t)/2)


def direct_check(h, factor=1):
    # Independent endpoint check via the unsummed flat Fourier blocks of (3).
    # The two selected signs are + at index 0 and - at index 2.
    f = root(h)
    k = [f+i for i in range(3)]
    om = [(j*tanh(h*j)).sqrt() for j in k]
    c = tanh(h).sqrt()
    c2 = c*c
    c4 = c2*c2
    c8 = c4*c4
    p = [None, -2/c, -(3+c4)*c/(2*c8)]
    a = [None, -(c2+1/c2), (9*c8-14*c4-3)/(4*c8)]

    def element(i, alpha, j, delta):
        n = abs(i-j)
        first = k[i]*p[n]*delta*om[j]/2
        second = (a[n]*delta*om[j]+p[n]*k[j])/2
        return (alpha*first/om[i]+second)/2

    def coupling(i, alpha, j, delta):
        y = element(i, alpha, j, delta)
        for sign in (-1, 1):
            d = om[0]-c-sign*om[1]
            num = element(i, alpha, 1, sign)*element(1, sign, j, delta)
            y = y + (num/d if d.l > 0 else (-num)/(-d))
        return y

    up = coupling(2, -1, 0, 1)
    down = coupling(0, 1, 2, -1)
    require(up.u < 0 < down.l, "coupling signs")
    direct = (-h*up*down).sqrt()*factor
    e12 = c+(1-c4)*h/c
    ewb = ((9*c8-10*c4+9)/(8*c4*c2)
           - (1+(1-c4)/2+3*(1-c4)*(1-c4)*h/(4*c2))/(h-e12*e12/4))/c
    for diff in (direct-bubble(h)[0], h.sqrt()*ewb/2-sideband(h)[0]):
        require(diff.l <= 0 <= diff.u and diff.u-diff.l < S//10**18,
                "coefficient cross-check")


def derivative_cover(fn, sign, start, stop, count, margin):
    for j in range(count):
        left = start+(stop-start)*Q(j, count)
        right = start+(stop-start)*Q(j+1, count)
        derivative = fn(hull(left, right))[1]
        require((sign*derivative-margin).l > 0, "derivative bound")


def cross(a, b, low, high):
    require(Q(7, 5) < a < b < Q(29, 20), "crossing domain")
    for h, sign in ((point(a), 1), (point(b), -1)):
        f, g = bubble(h)[0], sideband(h)[0]
        require((sign*(f-g)).l > 0, "crossing signs")
        for y in (f, g):
            require((y-low).l > 0 and (high-y).l > 0, "constant bounds")


def reject(reason, fn, *args):
    try:
        fn(*args)
    except ValueError as err:
        require(str(err) == reason, "unexpected error")
        print("negative control rejected:", reason)
        return
    raise ValueError("negative control passed")


def main():
    algebra(P)
    print("cleared polynomial identities: PASS")
    t0 = tanh(point(Q(7, 8)))
    require((t0-Q(7, 10)).l > 0 and (t0-Q(71, 100)).u < 0, "small endpoint")
    require((tanh(point(2))-Q(24, 25)).l > 0, "large endpoint")
    print("endpoint bounds: PASS")
    print("largest Bernstein coefficient:", shallow())
    derivative_cover(bubble, -1, Q(7, 8), Q(29, 20), 32, Q(1, 100))
    print("B' < -1/100 on [7/8,29/20] (32 cells)")
    derivative_cover(sideband, 1, Q(7, 5), Q(2), 4, Q(1, 10))
    print("W' > 1/10 on [7/5,2] (4 cells)")
    a, b = "1.43080616746633", "1.43080616746634"
    low, high = "0.04849597716042", "0.04849597716045"
    cross(Q(a), Q(b), Q(low), Q(high))
    print(a, "< h0 <", b)
    print(low, "< C* <", high)

    for h in (Q(7, 8), Q(a), Q(b), Q(29, 20)):
        direct_check(point(h))
    print("direct two-way coupling and BMV comparisons: PASS (4 depths)")
    bad = [row[:] for row in P]
    bad[2][0] += 1
    reject("algebra", algebra, bad)
    reject("resonance signs", bracket, point(Q(7, 5)), S//10, S//5)
    reject("nonpositive divisor", lambda: 1/hull(-1, 1))
    reject("derivative bound", derivative_cover, bubble, 1,
           Q(7, 8), Q(89, 100), 1, 0)
    reject("crossing signs", cross, Q("1.41"), Q("1.42"), 0, 1)
    reject("constant bounds", cross, Q(a), Q(b), Q("0.0485"), 1)
    reject("coefficient cross-check", direct_check, point(Q(a)), 2)
    print("PASS: scalar certificate and seven negative controls")


if __name__ == "__main__":
    main()
