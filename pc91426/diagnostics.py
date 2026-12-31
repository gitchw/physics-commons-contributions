"""Independent high-precision spot checks. These do not certify any bound."""
from decimal import Decimal as D, getcontext

getcontext().prec = 90
ONE = D(1)
ZERO = D(0)
EPS = D("1e-24")


def radius(d, u):
    lo, hi = ONE, D(4)
    for _ in range(280):
        r = (lo+hi)/2
        t = (r*(r*r-d)).sqrt()
        if r*r*(r-3)+d*(r+1) < 2*u*t:
            lo = r
        else:
            hi = r
    return (lo+hi)/2


def h(d, u):
    r = radius(d, u)
    return r*(r*r+d)/(r*(r*r-d)).sqrt()


def profile(d, t):
    u = t.sqrt()
    return (h(d, u)+h(d, -u))/(2*h(d, ZERO))


def chart(d, t):
    u = t.sqrt()
    m, n, r = radius(d, -u), radius(d, u), radius(d, ZERO)
    v = d/(m*n)
    y = ((m-d/m)*(n-d/n)).sqrt()/(m+n)
    N = v*y+2*v+3*y
    den = 2*v*v+(v-1)*y*y+(1+v)*y
    F = 2*v-4*v*v-2*v**3+(3-2*v-v*v)*y*y
    J = -F+(2*v*v+8*v-2)*y+8*y*y
    L = 1-v+2*y
    A = 1-v*L*J/(y*(1+v)*N*den)
    B = L*N*F*J/(2*(1+v)*den**3)
    return B, A-B/((r-1)*(r*r+d))


def check_derivatives():
    # The central differences are taken strictly inside the physical range.
    for d, frac in [("0.01", "0.0001"), ("0.4", "0.8"), ("0.5", "0.999999"),
                    ("0.464101615", "0.99999999"), ("0.9999", "0.99")]:
        d = D(d)
        t = (1-d)*D(frac)
        b, hval = chart(d, t)
        wt = (profile(d, t+EPS)-profile(d, t-EPS))/(2*EPS)
        wd = (profile(d+EPS, t)-profile(d-EPS, t))/(2*EPS)
        if max(abs(b+profile(d, t)/wt), abs(hval-wd/wt)) > D("1e-25"):
            raise ArithmeticError("response mismatch")
    print("5 central-difference comparisons of B and H within 1e-25 absolute")


def samples(d, p, direction):
    # direction gives cos(2 psi), sin(2 psi).
    if not (ZERO <= d and ZERO < p < 1-d):
        raise ValueError("domain")
    a, b = direction
    c = (D(5).sqrt()-1)/4
    s = (1-c*c).sqrt()
    w = []
    x, y = ONE, ZERO
    for _ in range(5):
        t = p*max(ZERO, min(ONE, (1+x*a+y*b)/2))
        u = t.sqrt()
        w.append(h(d, u)+h(d, -u))
        x, y = c*x-s*y, s*x+c*y
    return [5*z/sum(w) for z in w]


def coefficient(d):
    r = radius(d, ZERO)
    return (r+1)/(2*r*(r-1)*(r*r-3))


def rms(v):
    return (sum(x*x for x in v)/5).sqrt()


def compare(label, left, right):
    a, b = samples(*left), samples(*right)
    d, p, u = left
    e, q, v = right
    if d < e:
        raise ValueError("order")
    norm = rms([x-y for x, y in zip(a, b)])
    h, l = coefficient(d)*p, coefficient(e)*q
    dist = lambda h, l: sum((h*x-l*y)**2 for x, y in zip(u, v)).sqrt()
    if dist(h, l) > 37*norm or dist(p, q) > 666*norm+D("2.5")*p*(d-e):
        raise ArithmeticError(label)
    if dist(ONE, ONE)*(p*q).sqrt() > 666*norm:
        raise ArithmeticError(label)
    if 13122*D(2).sqrt()*norm < 7*p*p*(d-e)*(1+p/24):
        raise ArithmeticError(label)
    for w, f in ((a, p), (b, q)):
        s = rms([x-1 for x in w])
        if not f/(36*D(2).sqrt()) <= s <= f/(4*D(3).sqrt()):
            raise ArithmeticError(label)
    weighted = dist(h, l)/norm
    ratio = f"{weighted:.9E}" if weighted else "0"
    print(f"{label}  E {norm:.9E}  weighted gap/E {ratio}")
    return norm


if __name__ == "__main__":
    check_derivatives()
    axis, rotated = (ONE, ZERO), (D(3)/5, D(4)/5)
    junction = 2*D(3).sqrt()-3
    compare("near junction", (junction, 1-junction-EPS, axis),
            (ZERO, 1-EPS, rotated))
    compare("near pole", (1-EPS, EPS/2, rotated), (D("0.5"), EPS/4, axis))
    compare("unequal scales", (D("0.2"), D("0.7"), axis),
            (D("0.1"), D("0.01"), rotated))
    compare("opposite scale order", (D("0.2"), D("0.01"), axis),
            (D("0.1"), D("0.8"), rotated))
    d, e = D("0.5"), D("0.125")
    for p in (D("1e-5"), D("1e-10"), D("1e-20")):
        q = p*coefficient(d)/coefficient(e)
        m = compare("matched", (d, p, rotated), (e, q, rotated))
        n = compare("rotated", (d, p, rotated), (d, p, axis))
        print(f"p {p:.0E}  matched E/p^2 {m/p**2:.9E}  rotated E/p {n/p:.9E}")
