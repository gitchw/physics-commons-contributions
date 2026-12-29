"""Enclose the real-variable inequalities for PC-91309. No optimizer is used."""

from math import comb
from fractions import Fraction as Q
from functools import lru_cache


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


# All quantities carried by I are intervals on a fixed grid.
S = 10**20


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        require(self.lo <= self.hi, "reversed enclosure")

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        if isinstance(y, int):
            y = I(y*S)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if isinstance(y, int):
            a, b = self.lo*y, self.hi*y
            return I(min(a, b), max(a, b))
        t = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return I(min(t)//S, -((-max(t))//S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if isinstance(y, int):
            y = I(y*S)
        require(y.lo > 0, "denominator must be positive")
        a = y.hi if self.lo >= 0 else y.lo
        b = y.lo if self.hi >= 0 else y.hi
        return I(self.lo*S//a, -((-self.hi*S)//b))

    def __pow__(self, n):
        require(n >= 1 and self.lo >= 0, "power domain")
        u = S**(n-1)
        return I(self.lo**n//u, -((-self.hi**n)//u))


def atan_pair(n):
    # Alternating series at 1/n, truncated after an even number of terms.
    a = sum(Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(20))
    return a, a + Q(1, 41*n**41)


a0, a1 = atan_pair(5)
b0, b1 = atan_pair(239)
PI = I((16*a0-4*b1)*S//1, -((4*b0-16*a1)*S//1))
require(31415*S < 10000*PI.lo <= 10000*PI.hi < 31416*S, "pi")


@lru_cache(None)
def root(x):
    # x is an integer in units of 10^-6, v^3+3v=6 pi x_real.
    require(x >= 0, "negative abscissa")
    a, b = 0, 32*S
    lo, hi = (6*p*x*S*S for p in (PI.lo, PI.hi))

    def f(v):
        return 10**6*v*(v*v+3*S*S)

    require(f(a) <= lo and f(b) >= hi, "cubic bracket")
    while b-a > 1:
        m = (a+b)//2
        if f(m) <= lo:
            a = m
        else:
            b = m
    while f(b) < hi:
        b += 1
    return a, b


def kernel(x, y):
    v = I(root(x)[0], root(y)[1])
    w = v*v
    p = (((2*w+5)*w-7)*w-49)*w-63
    r = (((((14*w+45)*w-91)*w-854)*w-2016)*w-1575)*w+189
    k = -3*(((w+2)*w-1)*w-6)/(2*(1+w)**3*(3+w)**2)
    g = 6*PI*v*p/((1+w)**5*(3+w)**3)
    h = -12*PI*PI*r/((1+w)**7*(3+w)**4)
    return k, g, h


@lru_cache(None)
def val(t):
    return kernel(t*1000, t*1000)


def cover(lo, hi, pred, label):
    # Endpoints of the input interval are in thousandths.
    todo = [(lo*1000, hi*1000)]
    cells = 0
    while todo:
        x, y = todo.pop()
        if pred(x, y, *kernel(x, y)):
            cells += 1
            continue
        require(y-x > 1, f"{label} unresolved at [{x},{y}] millionths of a scaled unit")
        z = (x+y)//2
        todo.extend([(x, z), (z, y)])
    return cells


# Polynomial arithmetic in ascending powers, used for the two tail ratios.
def mul(a, b):
    p = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            p[i+j] += x*y
    return p


def sub(a, b):
    return [(a[i] if i < len(a) else 0)-(b[i] if i < len(b) else 0)
            for i in range(max(len(a), len(b)))]


def scaled(a, c):
    return [x*c for x in a]


def positive_from(a, u):
    # Coefficients of a(w+u).
    return all(sum(a[j]*comb(j, i)*u**(j-i) for j in range(i, len(a))) > 0
               for i in range(len(a)))


def tails():
    # v(8)>5. The polynomial numerators bound z g/(-k), -z h/g by 4.
    p = [-63, -49, -7, 5, 2]
    r = [189, -1575, -2016, -854, -91, 45, 14]
    a = [-6, -1, 2, 1]
    b = [1, 2, 1]
    require(root(8000000)[0] > 5*S, "tail origin")
    for poly in [a, p, r, sub(scaled(mul(a, b), 12), scaled([0]+p, 2)),
                 sub(scaled(mul(p, b), 12), r)]:
        require(positive_from(poly, 25), "tail polynomial")
    require(160*8541**4 < 310*8000**4, "shift comparison")
    require(4*8300**4 < 8*8000**4, "exterior comparison")


def shape():
    # Descartes bounds are one and two. Check the changes in z.
    for t, sg in [(533, -1), (534, 1)]:
        require((val(t)[1]*sg).lo > 0, "force sign")
    for t, sg in [(53, -1), (54, 1), (777, 1), (779, -1)]:
        require((val(t)[2]*sg).lo > 0, "curvature sign")
    require(val(300)[0].hi < 0, "exterior sign")
    tails()


def compact():
    n = 0
    n += cover(0, 520, lambda x,y,k,g,h: (h+160*g).hi < 0, "B positive")
    n += cover(541, 779, lambda x,y,k,g,h: (h-160*g).hi < 0, "E negative")

    def shift(x, y, k, g, h):
        return all((h+160*g-310*kernel(x+s, y+s)[1]).hi < 0
                   for s in (292000, 541000))
    n += cover(520, 8000, shift, "shift")
    for x, y, b in [(0, 170, 270), (170, 200, 178), (200, 225, 123)]:
        n += cover(x, y, lambda u,v,k,g,h: (h+160*g+b).hi < 0, "B floor")
    for x, q, e in [(316, 235, 41), (486, 15, 3), (516, 5, 2)]:
        n += cover(x, 541, lambda u,v,k,g,h:
                   (1000*g+q).lo > 0 and (h-160*g-e).hi < 0, "Q and E")
    n += cover(0, 255, lambda x,y,k,g,h: (h+500*g+266).hi < 0, "edge curvature")
    n += cover(520, 8000, lambda x,y,k,g,h:
               (max((h+500*g).hi, (500*g).hi)
                + 530*kernel(x+300000, y+300000)[0].hi) < 0, "weight")
    return n


ROWS = [
    (534, 534, 534, 534, 534, 534),
    (441, 398, 379, 367, 360, 355),
    (410, 365, 344, 333, 326, 321),
    (402, 357, 337, 326, 320, 316),
    (401, 355, 336, 325, 319, 316),
    (400, 355, 335, 325, 319, 316),
]


def adjacent(t):
    # Strictly exclude every offset up to b=t-90, outside the near set.
    b = t-90
    require(b >= 225 and 2*t-90 >= 541, "adjacent parameters")
    cost = val(t)[2] - 470*val(t)[1]
    # Bound E(z)+310q(z) for all z from t up to 0.541.
    count = cover(t, 541, lambda x,y,k,g,h:
                  (h-160*g).hi + 310*max(0, -g.lo) < cost.hi + S//100,
                  "adjacent cost")
    count += cover(0, b, lambda x,y,k,g,h:
                   (h+160*g).hi + cost.hi + S//100 < 0, "adjacent exclusion")
    return count


def stage(old, new, length=240):
    require(len(old) == len(new) == 6, "width")
    require(all(x >= y for x,y in zip(new, new[1:])), "rank ordering")
    require(all(316 <= y <= x for x,y in zip(old, new)), "stage parameters")
    lower = []
    for r, t in enumerate(new, 1):
        total = val(t)[1].lo
        for i in range(r):
            dist = sum(old[r-i-1:r])
            for j in range(length):
                if j:
                    dist += old[min(5, r+j-1)]
                if i+j:
                    floor = t + (t-90)*((i>0)+(j>0))
                    require(dist >= floor, "distance enclosure")
                    total += min(val(floor)[1].lo, val(dist)[1].lo)
        require(total > 0, f"nonpositive cut margin at rank {r}")
        lower.append(total*10**6//S)
    return lower


def location():
    n = cover(170, 249, lambda x,y,k,g,h: (h+160*g+85).hi < 0, "wider B")
    for x, q, e in [(292, 327, 57), (462, 26, 5)]:
        n += cover(x, 541, lambda a,b,k,g,h:
                   (1000*g+q).lo > 0 and (h-160*g-e).hi < 0, "wider Q and E")
    require((-1000*val(242)[1]).lo > 663*S, "narrow B")
    n += cover(533, 8000, lambda x,y,k,g,h:
               (100*g-194*kernel(x+534000,y+534000)[1]).hi < 0, "single column")
    n += cover(533, 8000, lambda x,y,k,g,h:
               (10*g-9*(kernel(x+316000,y+316000)[1]
                        +kernel(x+716000,y+716000)[1])).hi < 0, "two columns")
    require(100*8534**4 < 194*8000**4, "single-column tail")
    require(10*8716**4 < 18*8000**4, "two-column tail")
    n += cover(777, 779, lambda x,y,k,g,h: 100000*g.hi < 1635*S, "force peak")
    require(100000*val(641)[1].hi < 1329*S, "second predecessor")
    # Row starts are upper bounds on distance to the first point at >= .660.
    def row(start, step, count):
        return sum(min(val(660)[1].lo, val(start+j*step)[1].lo)
                   for j in range(count))
    u = row(1015, 355, 240)
    v = row(976, 316, 600)
    starts = [max(976, sum(ROWS[-1][::-1][:i])+316) for i in range(7)]
    # For i>0 take the i outward gaps of depths at least 6,5,...,7-i.
    total = sum(row(z, 316, 600) for z in starts)
    require(100000*u > 3*1635*S, "shallow rows")
    require(100000*v > (1329+3*1635)*S, "sixth row")
    require(1000*total > 327*S, "seven rows")
    print("Location: PASS,", n, "intervals, starts / 1000", starts)
    print("Row bounds >= / 10^6", [x*10**6//S for x in (u,v,total)])


def edge(t=292):
    v = I(*root(2616000))
    W = 3*v*(v*v+2)/(4*PI*(1+v*v)*(3+v*v))
    gap = (53*(-val(300)[0]-val(t+300)[0]+1000*W/316) / 50
           - val(t)[1] + 1000*val(2000)[0]/316 - I(S//2)*53/50)
    require(gap.lo > 0, "edge surplus")
    return gap.lo*10**6//S


def main():
    shape()
    print("Cubic, signs and two tail ratios: PASS")
    n = compact()
    print("Compact inequalities: PASS,", n, "intervals")
    m = sum(adjacent(t) for t in sorted({t for row in ROWS[1:] for t in row}))
    print("Adjacent exclusions: PASS,", m, "intervals")
    for old, new in zip(ROWS, ROWS[1:]):
        print("Caps / 1000", new, "cut margins >= / 10^6", stage(old, new))
    print("Edge surplus >= / 10^6", edge())
    location()
    print("Numerical lemmas only: PASS")


if __name__ == "__main__":
    main()
