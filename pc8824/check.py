"""Self-contained directed integer interval checks for PC-8824."""
from math import isqrt, factorial, prod

S = 10**80


class I:
    # Closed interval with endpoints in units of 1/S.
    def __init__(self, lo, hi=None):
        self.l = lo
        self.h = lo if hi is None else hi
        assert isinstance(lo, int) and isinstance(self.h, int) and lo <= self.h

    def __neg__(x):
        return I(-x.h, -x.l)

    def __add__(x, y):
        y = as_i(y)
        return I(x.l + y.l, x.h + y.h)

    __radd__ = __add__

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return -x + y

    def __mul__(x, y):
        y = as_i(y)
        p = (x.l*y.l, x.l*y.h, x.h*y.l, x.h*y.h)
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(x, y):
        y = as_i(y)
        assert y.l*y.h > 0, "interval divisor contains zero"
        return x * I(S*S//y.h, -(-S*S//y.l))

    def __rtruediv__(x, y):
        return as_i(y)/x

    def sqrt(x):
        assert x.l >= 0
        return I(isqrt(x.l*S), isqrt(x.h*S)+1)

    def mag(x):
        return max(abs(x.l), abs(x.h))

    def absolute(x):
        return I(0 if x.l*x.h <= 0 else min(abs(x.l), abs(x.h)), x.mag())


def as_i(x):
    return x if isinstance(x, I) else I(x*S)


def rat(n, d):
    return as_i(n)/d


def pm(r):
    return I(-r, r)


def trig(q):
    # Degree 95 at the midpoint, with second-order enclosure off centre.
    assert q.mag() <= 4*S and 4**96*S < factorial(96)
    m = (q.l + q.h)//2
    u = I(m)
    h = q-u
    c, s = as_i(1), u
    term = u
    for j in range(2, 96):
        term = term*u/j
        if j % 2:
            s = s + (-term if j % 4 == 3 else term)
        else:
            c = c + (-term if j % 4 == 2 else term)
    s, c = s + pm(1), c + pm(1)
    err = pm((h*h/2).mag())
    return c-s*h+err, s+c*h+err


a = rat(46, 100)


def point(q):
    c, s = trig(q)
    c2, s2 = c*c-s*s, 2*c*s
    return ((c*(1+a*c), s*(1+a*c)),
            (-s-a*s2, c+a*c2), (-c-2*a*c2, -s-2*a*s2))


def dot(x, y):
    return x[0]*y[0] + x[1]*y[1]


def chord(left, right):
    x, u, v = left
    y, w, z = right
    d = (x[0]-y[0], x[1]-y[1])
    l = dot(d, d).sqrt()
    f, g = dot(d, u)/l, -dot(d, w)/l
    A = (dot(u, u) + dot(d, v) - f*f)/l
    B = (-dot(u, w) - f*g)/l
    C = (dot(w, w) - dot(d, z) - g*g)/l
    assert B.l > 0
    return l, f, g, A, B, C


def action(q):
    pts = [point(x) for x in q]
    length, g, d, b = as_i(0), [I(0)], [I(0)], []
    for x, y in zip(pts, pts[1:]):
        l, f, h, A, B, C = chord(x, y)
        length += l
        g[-1] += f
        g.append(h)
        d[-1] += A
        d.append(C)
        b.append(B)
    return length, g, d, b


def minors(d, b):
    m = [as_i(1), d[0]]
    for x, y in zip(d[1:], b):
        m.append(x*m[-1] - y*y*m[-2])
    return m


B = """0 314120462490942 12953966059 -314064322084068 -44649745229
313870817730357 140941115257 -313260017450509 -441019851143
311349197754301 1375268111156 -305403799453468 -4182069158334
287681229255753 10001482899409 -249543521827909 1757670508520
255750712849920 -8207875572553 -287515221439168 2386182014879
297531471605851"""
C = """0 314106941606250 17467772751 -314031239106875 -60207779177
313770309480575 190046816100 -312946716229663 -594534189701
310371299967210 1849646351795 -302391088055345 -5498129701595
279454619290351 10591842944291 -240690749772150 10213447083223
277935944108839 -5431998120172 -300479694227071 1302992277007
306079814918786"""
D = """0 314161001131726 -579471570 314155018248764 1997329762
314172168578141 -6304948976 314119037496836 19734634878
-314033510777133 -61716284428 313766043575627 192979112498
-312929743905149 -603119302272 310317173334696 1875890000848
-302224763562001 -5567966663191 279018808562307 10577799352175
-240377420095455"""
X = """0 314087794018060 23859978147 -313984388788432 -82239960561
313627977206310 259579411646 -312503101713198 -811682225500
308988452066359 2513865669672 -298183179567819 -7154467454142
269082262853349 8948237871408 -237417389521871 15617587287171
296243246715004 -10612522940144 286565164038746 16416962125391
-227537124341165 20696693191150 304902025613504 -17749478750378
251322737238234 7561580851557 -226459138981830 31099628672982
-279122978301479 -36022424612722 169016328968133 -104333886983635
118000000000000"""


R = S//5000
W = S//10**10


def block(name, seed, verbose=True):
    zero = [I(int(t)*(S//10**14)) for t in seed.split()]
    link = name == 'X'
    if not link:
        zero += zero[-2::-1]
    n = len(zero)-1
    assert n == (33 if link else 42)
    radii = [R]
    for j in range(1, n):
        k = j-1 if link else min(j-1, n-j-1)
        radii.append(3*R*64**k//100**k + (S//125000 if link else S//500000))
    radii.append(W if link else R)
    q = [x+pm(r) for x, r in zip(zero, radii)]
    L, grad, d0, b0 = action(zero)
    _, _, d, b = action(q)
    D, E = d0[1:-1], b0[1:-1]
    left = minors(D, E)
    right = minors(D[::-1], E[::-1])[::-1]
    den = left[-1]
    assert den.l*den.h > 0
    k = n-1
    inv = [[None]*k for _ in range(k)]
    for i in range(k):
        v = left[i]/den
        for j in range(i, k):
            inv[i][j] = inv[j][i] = v*right[j+1]
            if j < k-1:
                v = -v*E[j]
    delta = [[(d[i+1]-d0[i+1]).mag() for i in range(k)],
             [(b[i+1]-b0[i+1]).mag() for i in range(k-1)]]

    def row_bound(row, vec):
        return sum(I(x.mag())*y for x,y in zip(row, vec)).h
    diag, off = delta
    # Entrywise majorant for H0^{-1} (H-H0).
    F = []
    for row in inv:
        v = [I(x.mag()) for x in row]
        w = [x*I(z) for x,z in zip(v, diag)]
        for j, u in enumerate(off):
            w[j] += v[j+1]*I(u)
            w[j+1] += v[j]*I(u)
        F.append([x.h for x in w])
    norm = max(map(sum,F))
    assert norm < S
    # Trace series bound for the log determinant ratio.
    logdev = I(sum(F[i][i] for i in range(k))) + I(sum(map(sum,F)))*I(norm)/(2*(1-I(norm)))
    assert logdev.h < S
    err = [I(x.mag()) for x in grad[1:-1]]
    rhs = err.copy()
    rhs[0] += I(b[0].mag())*I(R)
    rhs[-1] += I(b[-1].mag())*I(radii[-1])
    # Componentwise enclosure of the preconditioned fixed point map.
    cover = [row_bound(row,rhs)+sum((I(x)*I(y)).h for x,y in zip(f,radii[1:-1]))
             for row,f in zip(inv,F)]

    def i_diag(j):
        m = max(row[j].mag() for row in inv)
        return inv[j][j] + pm((I(sum(F[j]))*I(m)/(1-I(norm))).h)
    l = d[0]-b[0]*b[0]*i_diag(0)
    r = d[-1]-b[-1]*b[-1]*i_diag(-1)
    h0 = (prod(b)/den).absolute()
    h = I((h0*(1-logdev)).l, (h0/(1-logdev)).h)
    corr = (I(max(row_bound(row,err) for row in inv))/(1-I(norm))).h
    g = grad[0]+b[0]*pm(corr)
    assert 10*norm < S
    assert 100*logdev.h < S
    assert all(10*u < 7*r for u, r in zip(cover, radii[1:-1])), "box overflow"
    assert 10**11*corr < S
    for x in ([l] if link else [l, r]):
        assert x.l*10000 > -16576*S and x.h*10000 < -16572*S, "diagonal"
    assert g.mag()*10**6 < (282 if link else 207)*S, "centre gradient"
    if not link:
        assert (grad[-1]+b[-1]*pm(corr)).mag()*10**6 < 207*S
    assert zero[0].mag() == 0 and (link or zero[-1].mag() == 0)
    if link:
        assert zero[-1].l*100 == 118*S
        assert 1179*S < 1000*q[-1].l and 1000*q[-1].h < 1181*S, "opening"
    def outside(x):
        assert x.mag() <= 4*S
        assert x.h <= 0 or x.h*5 < 4*S or x.l*5 > 8*S, "hole clearance"

    for x in q[:-1] if link else q:
        outside(x)
        if not link:
            outside(-x)
    # Centre action error: displace all interior vertices by at most corr.
    # The speed of the parameterization is at most 1.46, hence 3 per vertex suffices.
    # Reduced length changes by < 1e-6 across the endpoint box (see proof).
    roof = L + pm(3*k*corr + S//10**6)
    a0, a1, t0, t1 = table[name]
    assert a0*S < h.l*10**14 and h.h*10**14 < a1*S, "mixed derivative"
    assert t0*S < roof.l*10**5 and roof.h*10**5 < t1*S, "roof"
    if verbose:
        print(f"{name}: {n} flights, |mixed| in ({a0},{a1})e-14,"
              f" length in ({t0},{t1})e-5")
    return q


# Integer outward bounds. The solver checks these against the boxes.
table = {
    "A": (13263, 13267, 8399999, 8400001),
    "B": (7168473, 7198856, 8407167, 8407169),
    "C": (2406885, 2416617, 8406968, 8406970),
    "D": (158588, 158773, 8403503, 8403505),
    "X": (253967094, 257901691, 6641854, 6641856),
}


def exp_pos(x):
    assert 0 < x.l and x.h < 18*S
    t = y = as_i(1)
    for i in range(1, 101):
        t = t*x/i
        y = y+t
    return y + I(0, (t/4).h)  # remaining ratio <= 18/101


def pressure(rate, upper):
    total = I(0)
    for name, count in zip("ABCD", (1, 2, 2, 2)):
        a0, a1, t0, t1 = table[name]
        c, t, p = (a1, t1, 3314) if upper else (a0, t0, 3316)
        total += count*rat(c, 10**14)*exp_pos(rat(rate*t, 10**10))/rat(p, 1000)
    if upper:
        assert total.h < S, "upper sum"
    else:
        assert total.l > S, "lower sum"


def separation(paths):
    # Vertex 19 separates the seven symbols, including the mirrors.
    pts = [point(q[19])[0] for q in paths]
    for i, p in enumerate(pts):
        for u in pts[:i]:
            assert any((x-y).l > 0 or (x-y).h < 0 for x, y in zip(p,u)), "overlap"


def negative(label, test):
    try:
        test()
    except AssertionError:
        print("rejected:", label)
        return
    raise AssertionError("negative test accepted: " + label)


def placement(x):
    # P is the half perimeter, not pi or the full perimeter.
    # Use v >= 1+a*cos(q), Cauchy-Schwarz and 3.141 < pi < 3.142.
    p_lo = rat(3141, 1000)
    p_hi = rat(3142, 1000)*(1+a*a).sqrt()
    lo, hi = rat(45, 100), rat(55, 100)

    def lower_arc(z):
        return z+a*(z-z*z*z/6)

    assert (rat(8, 10)*(1+a)).h < (lo*p_lo).l
    assert lower_arc(rat(16, 10)).l > (hi*p_hi).h
    assert lower_arc(x).l > (lo*p_hi).h, "below opening"
    assert (x*(1+a)).h < (hi*p_lo).l, "above opening"


def main():
    placement(I(1179*S//1000, 1181*S//1000))
    print("arclength: terminal box inside H, possible hits confined to [0.8,1.6] rad")
    axial = "0 314159265358979 "*11
    paths = [block("A", axial)]
    for key, seed in zip("BCD", (B, C, D)):
        q = block(key, seed)
        paths += [q, [-x for x in q]]
    block("X", X)
    separation(paths)
    print("7 distinct loop symbols, 2 directions of the connector")
    pressure(19798, True)
    pressure(19806, False)
    print("upper sum < 1 at 0.19798 and lower sum > 1 at 0.19806")
    negative("using s=0.5 as a polar angle", lambda: placement(rat(1, 2)))
    negative("duplicate symbol", lambda: separation([paths[1], paths[1]]))
    negative("displaced vertex", lambda: block("B", B.replace(
        "297531471605851", "297541471605851"), False))
    negative("wrong upper pressure test", lambda: pressure(19810, True))
    negative("wrong lower pressure test", lambda: pressure(19790, False))
    print("PASS: local interval certificate only")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
