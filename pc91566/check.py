"""Finite inequalities for PC-91566. Python standard library only."""
from fractions import Fraction as Q

S = 10**22  # endpoints are integers in units of 1/S


def up(a, b):
    return -((-a) // b)


class I:
    def __init__(self, lo, hi=None):
        a, b = Q(lo)*S, Q(lo if hi is None else hi)*S
        self.l, self.h = a.__floor__(), b.__ceil__()
        if self.l > self.h:
            raise ValueError("empty interval")

    @staticmethod
    def pair(l, h):
        v = object.__new__(I)
        v.l, v.h = l, h
        return v

    def __neg__(self):
        return I.pair(-self.h, -self.l)

    def __add__(self, other):
        v = box(other)
        return I.pair(self.l+v.l, self.h+v.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.l*other, self.h*other
            return I.pair(min(a, b), max(a, b))
        v = box(other)
        p = (self.l*v.l, self.l*v.h, self.h*v.l, self.h*v.h)
        return I.pair(min(p)//S, up(max(p), S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int) and other > 0:
            return I.pair(self.l//other, up(self.h, other))
        v = box(other)
        if v.l <= 0:
            raise ValueError("denominator not certified positive")
        return self * I.pair(S*S//v.h, up(S*S, v.l))

    def __repr__(self):
        def fmt(i):
            return ("-" if i < 0 else "") + str(abs(i)//S) + "." + f"{abs(i)%S:022d}"
        return "[" + fmt(self.l) + ", " + fmt(self.h) + "]"


def box(x):
    return x if isinstance(x, I) else I(x)


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def below(x, bound):
    require(x.h < Q(bound)*S, (x, bound))


def poly(*coeffs):
    return [I(x) for x in coeffs]


def add(*polys):
    p = [0]*max(map(len, polys))
    for q in polys:
        for j, x in enumerate(q):
            p[j] += x
    return p


def mul(*polys):
    p = [1]
    for q in polys:
        v = [0]*(len(p)+len(q)-1)
        for j, x in enumerate(p):
            for k, y in enumerate(q):
                v[j+k] += x*y
        p = v
    return p


def scale(a, p, shift=0):
    return [0]*shift + [a*x for x in p]


def integral(p, shift=0):
    return sum(box(x)/(j+1+shift) for j, x in enumerate(p))


def radial(p, v):
    return [(v+2*j)*x for j, x in enumerate(p)]


def series(m, b, lam):
    a = [I(1)]
    for j in range(24):
        a.append(((b*b/4*a[j-1] if j else 0) - (lam+m*b)*a[j])
                 / (4*(j+1)*(j+1+m)))
    return a


err = I("-1e-19", "1e-19")


def bc(m, b, lam):
    return sum(radial(series(m, I(b), I(lam)), m)) + err


def trials(n):
    if n == 3:
        return (poly("2.05", "-2.42", ".86"), poly(0, ".70", "-.47"))
    if n == 4:
        return (poly("1.1", "-.8"), poly(".27", "-.09"))
    return (poly(0), poly(0))


def coefficient(n, b, lam, omit=False):
    k = n-1
    # Equations (13) and (14), coefficients in ascending powers of t.
    p = series(1, b, lam)
    normalization = sum(p)+err
    f = [c/normalization for c in p]
    a = [1, -b/2]
    d = [-k, k+2]
    e = [-1, 1]
    w = add(scale(b, a), scale(-b, a, k), [lam], scale(-n*lam, [1], k),
            scale(b*b/(8*n), add(mul(d, d), scale(k*k, mul(e, e))), k-1))
    base = integral(mul(f, f, w), 1)
    dh = I(0)
    h2 = I(0)
    total = base
    hp, hm = trials(n)
    for sig, h in zip((1, -1), (hp, hm)):
        if omit:
            continue
        j = 1+sig*k
        v = abs(j)
        y = radial(h, v)
        z = mul([j, -b/2], h)
        energy = integral(add(mul(y, y), mul(z, z)), v-1)
        mass = integral(mul(h, h), v)
        dh += energy/n
        h2 += mass/n
        r = add(scale(sig*k*b/2, mul(e, radial(f, 1))),
                scale(-b/2, mul(a, d, f)), scale(-n*lam, f, 1))
        mix = integral(mul(h, r), (k-1+v)//2)
        total += (energy - lam*mass + 2*mix)/n
    return total + I("-1e-12", "1e-12"), dh, h2


def constants():
    from math import comb, factorial

    def exp_bound(x, N=18):
        p = sum(x**i/factorial(i) for i in range(N))
        return p, p + x**N/factorial(N)/(1-x/(N+1))

    q = Q
    require(exp_bound(q(2))[0] > q("7.38"), "disk means")
    require(exp_bound(q(".89"))[1] < 1+q(".89")*5/3, "radial weight")
    require(q(2*51, factorial(25)) < q("1e-19"), "series tail")
    b = q("3.848")
    x = q(".924")
    require(-q(".9237")**2 + b*x/6 + q("3.56")/56 + b*b/336
            < -q(".124"), "angular tail")
    require(b*b*(q(3, 80)+q(4, 90)) < q("1.11")**2, "mixed modes")
    c, d, e, f, g = map(q, ("1.34", "1.37", ".79", "1.11", "1.78"))
    require(c*f+3*f+(e/2+q("1.5")/2)+g*q("2.23") < 10, "low low high")
    require(c*d+f+3*d+q(".25")+g < q("9.2"), "low high high")
    require(c*e+3*(e+1)+q("6.25")+g*q("1.42") < 16, "higher terms")
    h = q(".0095")
    # Bernstein coefficients after the affine substitutions t+z/2.
    a = [q(".040")-16*h*h, -10*h, q(".081")-q("9.2")*h,
         q("8.6")*h, q("4.6")*h]
    bern = []
    for t in (q(0), q(1, 2)):
        v = [sum(a[j]*comb(j, i)*t**(j-i)/2**i for j in range(i, 5))
             for i in range(5)]
        bern.extend(sum(v[j]*comb(i, j)/comb(4, j) for j in range(i+1))
                    for i in range(5))
    print("Minimum Bernstein coefficient", min(bern))
    require(min(bern) > 0, "cubic absorption")
    gap = q(".00004536")
    for start, slope in ((h, q(".32")), (q(".02"), q(".20")),
                         (q(".15"), q(".15")**2/8)):
        require(q("1.74")*slope-gap/start**2 > q(".002"), "far comparison")
    print("Scalar bounds and three far ranges passed")


def negative_tests():
    # No sign rejection should depend on Python's optional assertions.
    for n in (3, 4):
        val = coefficient(n, I("3.8476"), I("1.77712806"), omit=True)[0]
        below(-val, 0)
        try:
            below(val, "-.043")
        except ArithmeticError:
            print("Negative test: uncorrected trial rejected at n =", n)
        else:
            raise ArithmeticError("missing correction accepted")
    try:
        below(bc(1, "3.8476", "1.77712805"), 0)
    except ArithmeticError:
        print("Negative test: reversed endpoint sign rejected")
    else:
        raise ArithmeticError("wrong sign accepted")


def main():
    for b, lam, sign in (("3.8475387", "1.777119171", 1),
                         ("3.8475388", "1.77711922", -1)):
        for m in (0, 1):
            v = bc(m, b, lam)
            below(v*sign*(1-2*m), 0)
            print("Neumann residual", b, lam, m, v)
    below(-bc(1, "3.8475387", "1.777119"), 0)
    below(bc(0, "3.8476", "1.77717341"), 0)
    below(-bc(1, "3.8476", "1.77712805"), 0)
    below(bc(1, "3.8476", "1.777129"), 0)
    print("Disk endpoint gap < 0.00004536")
    b, lam = I("3.8475387", "3.8476"), I("1.777119", "1.777129")

    def cells(a, k):
        d = a.h-a.l
        return [I.pair(a.l+d*j//k, a.l+d*(j+1)//k) for j in range(k)]

    for n in (3, 4, 5):
        count = {3: 48, 4: 4, 5: 16}[n]
        checks = [coefficient(n, u, v) for u in cells(b, count)
                  for v in cells(lam, 8)]
        val, dh, h2 = (I.pair(min(x.l for x in col), max(x.h for x in col))
                       for col in zip(*checks))
        print("n", n, "excess", val, "kinetic", dh, "mass", h2)
        below(val, "-.043" if n < 5 else "-.124")
        below(dh, ".49")
        below(h2, ".0529")
    constants()
    negative_tests()
    print("PASS")


if __name__ == "__main__":
    main()
