"""PC-91636. Exact checks of the scalar inequalities in proof.md, Python 3.9+."""
from fractions import Fraction as F


def require(ok, label):
    if not ok:
        raise ValueError(label)


class I:
    """Closed interval with rational endpoints."""
    def __init__(self, a, b=None):
        self.lo = F(a)
        self.hi = F(b) if b is not None else self.lo
        require(self.lo <= self.hi, "inverted interval")

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        v = box(other)
        return I(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        v = box(other)
        a = [s * t for s in (self.lo, self.hi) for t in (v.lo, v.hi)]
        return I(min(a), max(a))

    __rmul__ = __mul__

    def __truediv__(self, other):
        v = box(other)
        require(v.lo * v.hi > 0, "divisor contains zero")
        return self * I(1 / v.hi, 1 / v.lo)

    def inside(self, a, b):
        return F(a) < self.lo and self.hi < F(b)


def box(x):
    return x if isinstance(x, I) else I(x)


def series(n, x, sign, terms=24):
    # Normalized J (sign -1) or I (+1), with a geometric absolute tail.
    z = x * x / 4
    term = total = I(1)
    for k in range(1, terms + 1):
        term = term * (sign * z) / (k * (n + k))
        total = total + term
    q = z.hi / ((terms + 1) * (n + terms + 1))
    require(0 <= q < 1, "unbounded tail")
    err = max(abs(term.lo), abs(term.hi)) * q / (1 - q)
    return total + I(-err, err)


def J(n, x):
    return series(n, x, -1)


def H(n, x):
    return series(n, x, 1)


def P(n, x):
    return J(n, x) * H(n + 1, x) + H(n, x) * J(n + 1, x)


def K(n, x):
    return n + x * x * H(n + 1, x) / (2 * (n + 1) * H(n, x))


def D(n, x):
    return 4 * (n + 1) * J(n, x) * H(n, x) / P(n, x)


def bracket(n, x):
    require(P(n, I(x.lo)).lo > 0 and P(n, I(x.hi)).hi < 0,
            "wrong determinant signs")


def beam(odd):
    # p = x^2 (1-x)^2, optionally multiplied by 2x-1, ascending powers
    c = [0, 0, -1, 4, -5, 2] if odd else [0, 0, 1, -2, 1]
    vals = []
    for _ in range(3):
        vals.append(sum(F(a*b, j+k+1) for j, a in enumerate(c)
                        for k, b in enumerate(c)))
        c = [(i+1)*v for i, v in enumerate(c[1:])]
    return vals[1]/vals[0], vals[2]/vals[0]


def reject(title, operation, expected):
    try:
        operation()
    except ValueError as exc:
        require(str(exc) == expected, "unexpected rejection")
        print("PASS negative:", title, "->", exc)
        return
    raise ValueError("accepted negative case " + title)


def run():
    a = I("3.19622061658", "3.19622061659")
    b = I("4.61089987904", "4.61089987905")
    end = I("4.62")
    for j in range(256):
        cell = I(end.lo * j/256, end.hi * (j+1)/256)
        require(J(2, cell).lo > 0, "J2 positivity")
    require(J(1, I("3.2")).lo > 0 and J(1, end).hi < 0, "J1 signs")
    require(J(0, end).hi < 0, "J0 sign")
    bracket(0, a)
    bracket(1, b)
    print("PASS normalized J2 > 0 on [0,4.62] (256 cells), J1 and J0 signs")
    print("PASS determinant brackets a in (3.19622061658,3.19622061659)")
    print("                          b in (4.61089987904,4.61089987905)")
    freq = (b/a) * (b/a)
    ratio = freq * freq
    require(freq.inside("2.08112366", "2.08112367"), "frequency bracket")
    require(ratio.inside("4.33107569", "4.33107570"), "eigenvalue bracket")
    print("PASS disk frequency ratio (2.08112366,2.08112367)")
    print("PASS disk eigenvalue ratio (4.33107569,4.33107570)")
    k0, k1 = K(0, a), K(1, b)
    gap = k1 - k0
    c2 = (k1 + 3 + D(3, b))/2 - D(2, a) - gap
    require((4*gap).inside("6.3471321", "6.3471323"), "sharp constant")
    require(c2.inside("-0.05627", "-0.05626"), "mode two")
    require(ratio.lo/2 > 1/(1-1/ratio.lo), "all higher modes")
    print("PASS 4G in (6.3471321,6.3471323), C2 in (-0.05627,-0.05626)")
    print("PASS R_disk/2 > 1/(1-1/R_disk) for the infinite tail")
    # Translation consistency check. The proof removes this mode by centering.
    c1 = (D(0, b) + D(2, b))/2 - D(1, a) - gap
    require(c1.lo <= 0 <= c1.hi and c1.inside("-0.000001","0.000001"),
            "translation consistency")
    print("PASS mode one interval contains zero and lies in (-1e-6,1e-6)")
    v0, w0 = beam(False)
    v1, w1 = beam(True)
    require((v0, w0, v1, w1) == (12, 504, 44, 3960), "polynomial tests")
    def thin(aspect):
        h = F(7, 9)
        length = (1-h)*aspect
        bound = (w1/length**4 + 2*v1*v0/(length*h)**2 + w0/h**4)/F("4.7")**4
        require(bound < F("4.224") < ratio.lo, "insufficient trial bound")
        return bound
    require(thin(9) > F("4.2239"), "aspect calculation")
    print("PASS beam tests (12,504), (44,3960), bound at 9 in (4.2239,4.224)")
    require(5*F("4.7")**4 > 16*a.hi**4, "ellipse slicing")
    require(5*F(1,5)**2 + 2*F(1,5)+1 == 8*F(1,5), "ellipse junction")
    print("PASS ellipse junction u=1/5 and transverse beam comparison")
    c = F(379,50)
    tail = sum(n*n/(n**4+2*n*n-c) for n in range(3,32,2)) + F(1,62)
    require((c-3)*tail < 1, "sine coefficient control")
    require(2*(c-1)*F("3.14")**4 > 1279 and F("4.7")**4 > 487,
            "square and beam")
    r = F("4.32")
    require(r*(1279-487) < 3960 and r*1279 > 3960+1056+504
            and r < ratio.lo, "rectangle comparison")
    print("PASS odd sine sum with tail, square > 1279, rectangle R < 4.32")
    reject("reuse the sine estimate at c=8",
           lambda: require((F(8)-3)*tail < 1, "insufficient sum bound"),
           "insufficient sum bound")
    reject("shifted root bracket", lambda: bracket(0, I("3.1","3.15")),
           "wrong determinant signs")
    reject("resonant unregularized D", lambda: D(1,b), "divisor contains zero")
    reject("use frequency for eigenvalue ratio",
           lambda: require(freq.lo > 4, "wrong ratio"), "wrong ratio")
    reject("same rectangle estimate at aspect 8", lambda: thin(8),
           "insufficient trial bound")
    print("Scalar checks only. The analytic estimates require expert review.")


if __name__ == "__main__":
    run()
