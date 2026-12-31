"""Exact coefficient certificate for the inverse-width comparison in proof.md."""
from functools import lru_cache
from math import comb

import sympy as sp
from sympy.polys.domains import ZZ
from sympy.polys.rings import ring


def need(test, label):
    if not test:
        raise ArithmeticError(label)


@lru_cache(None)
def matrix(n, a, b):
    """Column i gives (a+bX)^i (1000(1+X))^(n-i), constant term first."""
    return [[1000**(n-i) * sum(comb(i, k) * a**(i-k) * b**k * comb(n-i, j-k)
                              for k in range(max(0, j+i-n), min(i, j)+1))
             for i in range(n+1)] for j in range(n+1)]


def multiply(rows, mat):
    return [[sum(x*z for x, z in zip(t, row, strict=True)) for row in rows]
            for t in mat]


def transform(poly, box):
    a, b, c, d = box
    n, m = poly.degrees()
    table = [[poly.get((i, j), 0) for j in range(m+1)] for i in range(n+1)]
    mul_v = multiply(list(zip(*table)), matrix(n, a, b))
    return multiply(mul_v, matrix(m, c, d))  # [power of Y][power of X]


def positive(poly, box, strict=True):
    low = min(map(min, transform(poly, box)))
    return low > 0 if strict else low >= 0


# Rational chart. A subscript n or d denotes the numerator or denominator.
ring2, v, y = ring("v,y", ZZ)
N = v*y + 2*v + 3*y
D = 2*v**2 + (v-1)*y**2 + (1+v)*y
F = 2*v - 4*v**2 - 2*v**3 + (3-2*v-v**2)*y**2
J = -F + (2*v**2+8*v-2)*y + 8*y**2
L = 1-v+2*y
Q = (1-v)*y - 2*v
W = (4*v**6 + 8*v**5*y**2 + v**4*y**4 + 24*v**4 - 12*v**3*y**4
     + 72*v**3*y**2 + 30*v**2*y**4 + 48*v**2*y**2 - 12*v**2
     + 36*v*y**4 + 9*y**4)
dn, dd = v*(v+y**2)*N**2, D**2
tn, td = (1-v-2*y)*N*F**2, 4*(v+1)*D**3
Ad = y*(v+1)*N*D
An = Ad - v*L*J
Bn, Bd = L*N*F*J, 2*(v+1)*D**3
G = F*J*W


def chart_checks():
    S, P = (1+v)*N, (v+y**2)*N**2  # denominators D, D^2
    need(P-S*D+D**2 == y*L*J, "radius product")
    need((dd-dn)*td-tn*dd == Q*L*J**2*D**2, "physical edge")
    need(S-(3+v)*D == F, "support slope")
    need(2*y*S*(1+v)*D*An == Ad*F*((1-y)*S-(1+v)*D), "A")
    need(Bn == 2*F*((1+v)*P-(1-y)*S*D)-tn, "B")


def dr(a, b, var):
    return a.diff(var)*b - b.diff(var)*a


def jac(a, b):
    return dr(dn, dd, v)*dr(a, b, y) - dr(dn, dd, y)*dr(a, b, v)


def dt(a, b, c):
    """Return c times the fixed-d t derivative of a/b. Division must be exact."""
    return (-jac(a, b)*4*(1+v)**2*D**2).exquo((N**2*G*b**2).exquo(c))


def tests():
    need(jac(tn, td) == -4*N**2*G*D**4, "Jacobian")
    B1 = dt(Bn, Bd, G)
    A1 = dt(An, Ad, y*N**2*G)
    B2 = dt(B1, G, N*G**3)
    A2 = dt(A1, y*N**2*G, N**3*G**3)
    B3 = dt(B2, N*G**3, N**2*G**5)
    A3 = dt(A2, N**3*G**3, N**4*G**5)
    TB = -B3
    TH = (18*(18*dd-7*dn)*A3-7*dn*B3*N**2).exquo(v)
    return B1, B2, TB, TH
junction = (128, 130, 296, 298)
outside = ((0, 128, 296, 298), (130, 200, 296, 298), (0, 200, 298, 500))
phi = v**4 - 6*v**2 + 24*v - 3


def junction_checks():
    def scaled(a):
        return a**4 - 6*a**2*10000**2 + 24*a*10000**3 - 3*10000**4
    need(scaled(1291) < 0 < scaled(1292), "junction bracket")
    need(296*(10000-1291) < 2000*1291 and
         2000*1292 < 298*(10000-1292), "junction ordinate")
    for expr in (J.diff(y), 5*J.diff(v)-3*J.diff(y)):
        need(positive(expr, junction), "junction cone")


def zero_test(name, poly):
    n = poly.degree(y)
    at_edge = sum(c*v**i*(2*v)**j*(1-v)**(n-j) for (i, j), c in poly.items())
    need(not at_edge.rem(phi), name+" at junction")


def rays(poly):
    py, pv = poly.diff(y), poly.diff(v)
    return 3*py-5*pv, 2*py+pv


def certify(name, poly, strict=False):
    zero_test(name, poly)
    for expr in rays(poly):
        if strict:
            need(positive(expr, junction), name+" slope")
        else:
            zero_test(name, expr)
            for deriv in rays(expr):
                need(positive(deriv, junction), name+" Hessian")

    def cover(box, depth):
        if positive(-J, box, False) or positive(-Q, box, False):
            return (0, 1)
        if positive(poly, box, strict):
            return (1, 0)
        a, b, c, d = box
        need(depth > 0 and max(b-a, d-c) > 1, (name, box))
        if b-a >= d-c:
            h = (a+b)//2
            halves = ((a, h, c, d), (h, b, c, d))
        else:
            h = (c+d)//2
            halves = ((a, b, c, h), (a, b, h, d))
        return tuple(map(sum, zip(*(cover(z, depth-1) for z in halves))))

    good, empty = map(sum, zip(*(cover(z, 16) for z in outside)))
    print(f"{name} degrees {poly.degrees()}, junction OK, {good} boxes certified, {empty} excluded")


x = sp.symbols("x")


def line(expr, a=2414, b=3000):
    """Positive numerator and denominator after orienting the fraction."""
    num, den = sp.cancel(expr).as_numer_denom()
    if den.subs(x, sp.Rational(a, 1000)) < 0:
        num, den = -num, -den
    for part in (num, den):
        poly = sp.Poly(part, x, domain="ZZ")
        coefs = list(reversed([int(c) for c in poly.all_coeffs()]))
        for j in range(4):
            u = a*4+(b-a)*j
            # Scale the variable by 4, allowing quarter-thousandth endpoints.
            n = len(coefs)-1
            r = [c*4**(n-i) for i, c in enumerate(coefs)]
            t = multiply([r], matrix(n, u, u+b-a))
            need(all(z[0] > 0 for z in t), "univariate sign")


def one_variable(B1, B2):
    d0 = x**2*(3-x)/(x+1)
    lamb = (x+1)/(4*x**2*(x-1))
    B0 = 2*x*(x-1)*(x**2-3)/(x+1)
    ell = -B0.diff(x)/(B0*d0.diff(x))
    K = -(11*x**6-28*x**5+5*x**4+40*x**3-15*x**2-12*x-9)/(2*(x**2-3)**3)
    de = x**2*(x+2)**2
    Ae = -(x+1)*(x**3+3*x**2+x-3)/(2*x*(x+2)**2)
    Be = 2*(x+1)*(x**4+6*x**3+12*x**2+6*x-3)

    rx, _ = ring("z", ZZ)

    def convert(f):
        return rx.from_dict({i: int(k) for i, k in sp.Poly(f, x).terms()})

    def identity(num, den, data, target):
        # Homogenize both sides to the same total degree before substituting.
        a, b, c = (convert(w) for w in data)
        n = max(i+j for poly in (num, den) for i, j in poly)
        def restrict(poly):
            return sum(k*a**i*b**j*c**(n-i-j) for (i, j), k in poly.items())
        u, w = map(convert, sp.cancel(target).as_numer_denom())
        need(restrict(num)*w == restrict(den)*u, "specialization")

    base, edge = (3-x, x-1, x+1), (x, x*(x+2), x+2)
    identity(Bn, Bd, base, B0)
    identity(B1, G, base, 2*K-1)
    for a, b, value in ((dn, dd, de), (An, Ad, Ae), (Bn, Bd, Be)):
        identity(a, b, edge, value)
    n = B2.degree(y)
    base_sign = -sum(k*v**i*(1-v)**j*2**(n-j) for (i,j), k in B2.items())
    need(positive(base_sign, (0, 172, 0, 1)), "B'' at zero")
    for expr in ((lamb-1/(18-7*d0))/(3-x), sp.Rational(1, 9)-lamb.diff(x)/d0.diff(x),
                 (18-B0)/(3-x), -K, ell, 13+B0.diff(x)/d0.diff(x),
                 -K.diff(x)/d0.diff(x)):
        line(expr)
    line(2+de**4/4-(Ae-(x/4-7*(1-de)/100)*Be)/(1-de), 300, 415)
    print("Base and outer edge OK, 5 identities and 9 univariate signs")


def self_test():
    # Asymmetric bidegrees, non-square coefficient table, non-unit endpoints.
    p = 5*v**2-2*v*y+3*y+1
    box = (50, 175, 310, 485)
    c = transform(p, box)
    for a in (0, 1, 5):
        for b in (0, 3):
            u, w = 50+175*a, 310+485*b
            h, k = 1000*(1+a), 1000*(1+b)
            val = 5*u*u*k-2*u*w*h+3*w*h*h+h*h*k
            need(sum(z*a**i*b**j for j, row in enumerate(c)
                     for i, z in enumerate(row)) == val, "box transform")
    need(not positive(-W, box), "reversed sign")
    try:
        certify("damaged", W+1, True)
    except ArithmeticError as error:
        need(str(error) == "damaged at junction", "unexpected failure")
    else:
        raise ArithmeticError("damaged junction accepted")
    print("Transform cross-check OK, 2 negative controls rejected")


if __name__ == "__main__":
    chart_checks()
    junction_checks()
    first, second, curvature, mixed = tests()
    print("Chart and fixed-d Jacobian identities OK")
    self_test()
    one_variable(first, second)
    certify("W", W, True)
    certify("negative B3", curvature)
    certify("mixed third", mixed)
    print("All polynomial certificates passed.")
