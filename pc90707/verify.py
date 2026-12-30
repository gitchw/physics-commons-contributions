"""PC-90707. Outward fixed-point intervals, integers only. Run with python -B verify.py."""
from math import isqrt
import sys

if __name__ == "__main__" and sys.argv[1:] not in ([], ["--refine"]):
    raise SystemExit("usage: python -B verify.py [--refine]")
REFINE = __name__ == "__main__" and sys.argv[1:] == ["--refine"]
D = 10**(50 if REFINE else 42)
ORDER = 39 if REFINE else 35
STEPS = 120
H = 16


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        require(lo <= hi, "inverted")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        if isinstance(b, int):
            return I(self.lo+b*D, self.hi+b*D)
        return I(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, int):
            return I(self.lo*b, self.hi*b) if b >= 0 else I(self.hi*b, self.lo*b)
        p, q = self.lo*b.lo, self.lo*b.hi
        r, s = self.hi*b.lo, self.hi*b.hi
        return I(min(p,q,r,s)//D, -(-max(p,q,r,s)//D))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int):
            require(b > 0, "division")
            return I(self.lo//b, -(-self.hi//b))
        require(b.lo > 0, "reciprocal")
        return self * I(D*D//b.hi, -(-D*D//b.lo))

    def sqrt(self):
        require(self.lo >= 0, "sqrt")
        return I(isqrt(self.lo*D), isqrt(self.hi*D)+1)

    def mag(self):
        return max(-self.lo, self.hi)

    def positive(self):
        return self.lo > 0

    def encloses_zero(self):
        return self.lo <= 0 <= self.hi

    def bounds(self, low, high, denom=1):
        return low*D < self.lo*denom and self.hi*denom < high*D

    def box(self, digits=9):
        scale = D//10**digits
        return f"[{self.lo//scale},{-(-self.hi//scale)}] / 10^{digits}"


Z, ONE = I(0,0), I(D,D)
DT = ONE/H
SPAN = I(0, DT.hi)
# Index 0 is y. Next two pairs are transverse and longitudinal fundamental columns.
# Then four triples of first, second and third order scalar coefficients.
DIR = [(1,0), (0,1), (1,1), (1,-1)]
WEIGHTS = [1,100,100,100,100] + [100,10000,1000000]*4


def start():
    q, p = [Z, ONE, Z, ONE, Z], [ONE/2, Z, ONE, Z, ONE]
    for x, v in DIR:
        q.extend([x*ONE,Z,Z])
        p.extend([v*ONE,-(x*x+v*v)*ONE,Z])
    return q, p


def coefficients(state):
    q, p = state
    for a in (q, p):
        require(all(z.mag() <= 2*D*w for z,w in zip(a,WEIGHTS)), "initial majorant")
    series = [[x,v] for x,v in zip(q,p)]
    for k in range(ORDER-1):
        def conv(i,j):
            a,b = series[i],series[j]
            return sum((a[h]*b[k-h] for h in range(k+1)), Z)
        for i,a in enumerate(series):
            if i == 0:
                rhs = -a[k]+conv(0,0)
            elif i in (3,4):
                rhs = -a[k]+2*conv(0,i)
            elif i < 3 or (i-5)%3 == 0:
                rhs = -a[k]-2*conv(0,i)
            elif (i-5)%3 == 1:
                rhs = -a[k]+2*conv(0,i)-conv(i-1,i-1)
            else:
                rhs = -a[k]-2*conv(0,i)-2*conv(i-2,i-1)
            a.append(rhs/((k+1)*(k+2)))
    return series


# For n >= ORDER+1 coefficients are bounded by 2*w*2^n.
def evaluate(series, h):
    require(h.lo >= 0 and h.hi <= DT.hi, "step")
    q, p = [], []
    for a,w in zip(series, WEIGHTS):
        s,t = a[-1], Z
        for b in reversed(a[:-1]):
            s,t = s*h+b, t*h+s
        # Common tail bound for position and velocity at |h| <= 1/16.
        tail = 64*(ORDER+2)*w*D//(8**(ORDER+1))+1
        err = I(-tail,tail)
        q.append(s+err)
        p.append(t+err)
    return q,p


def orbit():
    cells = []
    z = start()
    require((4*z[1][0]*z[1][0]-1).encloses_zero() and z[1][0].positive(), "energy")
    for step in range(STEPS+1):
        y,py = z[0][0],z[1][0]
        require((12*(py*py+y*y)-8*y*y*y-3).encloses_zero(), "axial first integral")
        a = coefficients(z)
        q,p = evaluate(a,SPAN)
        cells.append((q[:5],p[:5]))
        if step < STEPS:
            z = evaluate(a,DT)
    lo,hi = Z,DT
    for k in range(75):
        mid = (lo+hi)/2
        y = evaluate(a,mid)[0][0]
        if y.positive():
            hi = mid
        elif (-y).positive():
            lo = mid
        else:
            break
    require((-evaluate(a,lo)[0][0]).positive() and evaluate(a,hi)[0][0].positive(),
            "period bracket")
    h = I(lo.lo,hi.hi)
    T = h+STEPS*DT
    require(T.bounds(7543259,7543260,10**6), "period")
    print("period", T.box(14))
    endpoint = evaluate(a,h)
    y,py = endpoint[0][0],endpoint[1][0]
    require(y.encloses_zero() and (2*py-1).encloses_zero(), "return on axis")
    return cells,endpoint


def row(x,y):
    return (x*x+y*y).sqrt()


def kernel(cells, offset, derivative):
    # Bound the integrated absolute Green kernel by cells, including the diagonal.
    peak = 0
    for i,c in enumerate(cells):
        a,b = c[derivative][offset:offset+2]
        acc = 0
        for q,p in cells[:i+1]:
            u,v = q[offset:offset+2]
            acc += (b*u-a*v).mag()
        peak = max(peak,acc)
    return (peak*100+H*D-1)//(H*D)


def geometry(cells, S):
    u,v,w = S
    for d in (0,1):
        projected = 0
        longitudinal = 0
        for c in cells:
            a,b = c[d][1:3]
            projected = max(projected, row(a*u+b*v,b*w).mag())
            longitudinal = max(longitudinal,c[d][4].mag())
        bounds = ((100*projected+D-1)//D, (100*longitudinal+D-1)//D,
                  kernel(cells,1,d),kernel(cells,3,d))
        print("propagator",d,bounds,"units 1/100")
        limits = [(140,610,870,1610),(180,750,400,1930)][d]
        require(all(x <= y for x,y in zip(bounds,limits)), "propagator")
    crossings(cells)


def crossings(cells):
    require(len(cells) == 121, "cell count")
    for i,(q,p) in enumerate(cells):
        if i < 2 or i >= 119:
            require(p[0].lo*100 > 49*D, "upward")
        elif 76 <= i <= 79:
            require(p[0].hi*100 < -49*D, "downward")
        elif i < 76:
            require(q[0].lo*20 > D, "above")
        else:
            require(q[0].hi*20 < -D, "below")
    print("first upward return cells OK")


def cmul(a,b):
    x,y = a
    u,v = b
    return (x*u-y*v, x*v+y*u)


def cpow(a,k):
    if k == 0:
        return (ONE,Z)
    t = cpow(a,k//2)
    sq = cmul(t,t)
    return cmul(sq,a) if k%2 else sq


def poly_mul(a,b):
    c = [(Z,Z)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            s,t = cmul(x,y)
            u,v = c[i+j]
            c[i+j] = (s+u,t+v)
    return c


def twist(state, hit=2, verbose=True):
    emit = print if verbose else lambda *args: None
    q,p = state
    a,b,c,d = q[1],q[2],p[1],p[2]
    require((a*d-b*c-1).encloses_zero(), "Wronskian")
    co = (a+d)/2
    si = (1-co*co).sqrt()
    u = (b/si).sqrt()
    v = (co-a)*u/b
    w = ONE/u
    emit("trace", (2*co).box(), "S",u.box(),v.box(),w.box())
    require((2*co).bounds(-1087,-1086,1000) and u.bounds(136,137,100)
            and v.bounds(4,6,100) and w.bounds(73,74,100), "linear data")
    # Pull back the cubic in (x,p_x) into the complex eigenbasis.
    x,p0 = [(u/2,Z),(u/2,Z)],[(v/2,w/2),(v/2,-w/2)]
    direct = []
    for i in range(5,17,3):
        require((q[i]-a*DIR[(i-5)//3][0]-b*DIR[(i-5)//3][1]).encloses_zero(),
                "direction")
        dx = q[i+2]-hit*q[i+1]*p[i]
        dp = p[i+2]+hit*q[i+1]*q[i]
        direct.append((w*dx,u*dp-v*dx))
    coeff = [(Z,Z)]*4
    for j in (0,1):
        A,B,E,F = [s[j] for s in direct]
        for k,val in enumerate((A,(E-F)/2-B,(E+F)/2-A,B)):
            pol = [(val,Z) if j == 0 else (Z,val)]
            for m in range(3):
                pol = poly_mul(pol,p0 if m<k else x)
            coeff = [(l+s,t+y) for (l,t),(s,y) in zip(coeff,pol)]
    radial, beta = cmul(coeff[2],(co,si))
    require(radial.encloses_zero() and beta.bounds(75,76), "twist")
    size = sum(row(l,t).hi for l,t in coeff)
    emit("twist",beta.box(),"cubic norm <=", (size+D-1)//D)
    require(size < 180*D, "cubic norm")
    gap = min(row(x-1,y).lo for x,y in (cpow((co,-si),k) for k in range(2,304,2)))
    emit("even divisor lower",gap*10**6//D, "/ 10^6")
    require(gap*1000 > 9*D, "finite divisors")
    return u,v,w


def scalars():
    from fractions import Fraction as F
    R,t,r = F(1,100),F(15,100000),F(1,100000)
    a = 4+110**2*R**2
    require(F("1.4")+F("8.7")*440*R**2 < 2 and F("1.8")+4*440*R**2 < 2, "transverse")
    require(F("6.1")*F("2.5")+F("16.1")*a < 110, "longitudinal")
    require(F("7.5")*F("2.5")+F("19.3")*a < 120, "longitudinal speed")
    # The sum over odd n >= 5 of (n+1)*v^(n-1).
    def tail(v):
        return v**4*(6-4*v**2)/(1-v**2)**2
    b,g = F("0.001"),F("0.000006")
    nonlin = 180*t*t*(1+b)**3+5*(1+b)*tail(t*(1+b)/R)
    require(nonlin < g and g+b*((1+g)**301-1) < F("0.009")*b, "normal form")
    require(400*t*(2*r/t)**303 < r*F("1e-260"), "defect")
    x = (r/t)**2
    require(F("0.0000061")*2*x*x*F("2.25") < F("1e-9"), "frequency derivative")
    require(180*(F("2.2")*r)**2+5*tail(F("2.2")*r/R) < F("1e-7"), "polar input")
    # Real angular derivative and torsion. Here y is a squared radius ratio.
    y = F("2.01")*(r/R)**2
    rem = 5*y**2*(6-4*y)/(1-y)**2
    dr = 5*(r/R)**2*(4/(1-y)**3-4)
    require(rem < F("1.4e-10") and dr < F("2e-10"), "angular tail")
    require(75*r*r-720*r*r*F(".001")-F("1e-9")-F(".021")*F("1.9e-8")
            > F("5e-9"), "torsion margin")
    require(F(22,7)*F("1e-14")*4/F("6e-9") < F(".00003"), "deleted length")
    require(2*3*120*(10**14+10**20) < 10**24, "Fourier bound")
    # Worst scale q=1 and step n=0 after the powers are extracted.
    require(F("1e142")*100**24*F("1e-240")*2**40 < 1, "Newton step")
    require(2*10**70*100**14*F("1e-240") < F("1e-130"), "Newton sum")
    require(F("0.00032")+F("0.00003")+F("0.00061")/(1-F("0.00061")) < F("0.001"),
            "area")
    require(3*F("7.5")*F("1.978")*r*r/(2*F(22,7)*F("0.68")**2) > F("1.5e-9"),
            "volume")
    require(F(".68")**2/2-F(".68")**3/3 > F(1,8), "outer radius")
    require(F(".042")**2+F(".042")**3/3 < F(1,8), "tube separation")
    print("selected scalar inequalities OK")


def rejects(f, label):
    try:
        f()
    except ArithmeticError as err:
        require(str(err) == label, "unexpected failure")
        print("negative test rejected:", label)
        return
    raise ArithmeticError("negative test accepted")


if __name__ == "__main__":
    print("Taylor order",ORDER,"decimal places",len(str(D))-1)
    cells, endpoint = orbit()
    geometry(cells,twist(endpoint))
    scalars()
    rejects(lambda: twist(endpoint,hit=0,verbose=False), "twist")
    rejects(lambda: ONE/I(-1,1), "reciprocal")
    damaged = list(cells)
    damaged[76] = cells[0]
    rejects(lambda: crossings(damaged), "downward")
    print("PASS: local certificate checks only")
