"""Exact checks supporting proof.md. Run with Python 3 and SymPy 1.14."""
from functools import lru_cache

import sympy as sp


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def identical(expression):
    return sp.cancel(expression) == 0


def reject(condition, name):
    check(not condition, "missed mutation: " + name)
    print("REJECT", name)


def drift_and_quarter():
    # Direct derivatives of squared length, with sin(2u) and sin(2d)
    # represented by independent symbols until their squares are eliminated.
    A, B, c, U, S, j, k = sp.symbols("A B c U S j k")
    L2 = 4 * S * (U + c*S)
    du = -2*B*j*L2.diff(U)
    dd = k*L2.diff(S)
    px2 = (du-dd)**2 / (16*L2)
    py2 = (du+dd)**2 / (16*L2)
    mid = A + (U-A)*(1-2*S)
    hx, hy = mid+B*j*k, mid-B*j*k
    z0 = A*A-B*B

    def defect(weight):
        delta = (z0+weight*hx)*(px2-hx) - (z0+weight*hy)*(py2-hy)
        poly = sp.cancel(delta / (hx-hy))
        return sp.cancel(poly.subs({j**2: 1-((U-A)/B)**2, k**2: 4*S*(1-S)}))

    value = defect(c)
    expected = 4*c**2*S*(1-S)
    check(identical(value-expected), "drift")
    reject(identical(value+expected), "opposite drift sign")
    reject(identical(defect(-c)-expected), "wrong momentum weight")

    V, H, h = sp.symbols("V H h")
    eq = (V+h*(1-S))*(1-S) - (H-V+h*S)*S
    check(identical(eq.subs(S, (V+h)/(H+2*h))), "quarter-turn equality")
    reject(identical(eq.subs(S, (V+h)/(H+h))), "quarter-turn denominator H+h")
    check(identical(U*(2*A-U)-(B**2-(U-A)**2)-z0), "graph margin")
    bound = sp.Rational(1, 100)
    check(bound*(sp.Rational(6,4)+sp.Rational(27,8)+sp.Rational(1,2)
                 +1+bound/4+2)/2 < sp.Rational(1,4), "twist margin")
    print("PASS exact drift, quarter-turn equality, graph and twist margins")


def triangle():
    # a=2, b=1. The symmetric triangle at 0 has cos(y)=b0 in (-1,0).
    b0, t = sp.symbols("b0 t")
    eq = 3*b0**2 + 8*b0 + 1
    check(identical((1-b0**2)*(5+3*b0)-4*(1-b0)-(1-b0)*eq), "triangle")
    polynomial = 9*t**2 + 10*t - 3
    check(identical(sp.resultant(eq, 4*t-1+b0**2, b0)-16*polynomial),
          "caustic polynomial")
    check(polynomial.subs(t, 0) < 0 < polynomial.subs(t, sp.Rational(1, 4)),
          "rotational root")
    # X,Y,Z are squared complex vertices. Direct cyclic sum of the drift.
    X, Y, Z = sp.symbols("X Y Z")

    def term(x, y):
        return (x+1/x-y-1/y)*(2-x/y-y/x)

    total = term(X,Y)+term(Y,Z)+term(Z,X)
    product = ((X-Y)*(X-Z)*(Y-Z)/(X*Y*Z)
               * (X+Y+Z-1/X-1/Y-1/Z))
    check(identical(total-product), "cyclic factorization")
    # At x=pi/4 compute Y+Z and YZ by Vieta from the chord equation.
    X = sp.I
    prod_w = (X+3*t)/(1+3*t*X)
    plus = 4*(1-5*t)**2*X/(1+3*t*X)**2-2*prod_w
    times = prod_w**2
    factors = (X**2-X*plus+times, plus**2-4*times, X+plus-1/X-plus/times)

    def nonzero_at_roots(expr):
        num, den = sp.fraction(sp.cancel(expr))
        return all(sp.degree(sp.gcd(a, polynomial, t, extension=sp.I), t) == 0
                   for a in (num, den))

    check(all(nonzero_at_roots(e) for e in factors), "real triangle drift")
    reject(nonzero_at_roots(factors[1]*polynomial), "zero triangle factor")
    print("PASS rotation 1/3 at x=pi/4, nonzero cyclic drift for axes 2,1")


def fourier():
    # Independent extraction. Use the original Laurent divided differences.
    # Reduce root powers in the quadratic algebra by repeated multiplication.
    # The test uses exact tau values with a=2, b=1. General m is proved in text.
    z, w = sp.symbols("z w")
    theta = (sp.Rational(1, 11), sp.Rational(1, 6), sp.Rational(1, 5))
    count = 0
    for t in theta:
        C, A = 3, 5

        @lru_cache(None)
        def moment(power):
            if power == 0:
                return sp.Integer(2)
            direct = power > 0
            den = 1+t*C*z**2 if direct else z**2+t*C
            num = z**2+t*C if direct else 1+t*C*z**2
            s = 2*(1-t*A)*z/den
            a, b = 0, 1
            for _ in range(abs(power)):
                a, b = sp.cancel(a*s+b), sp.cancel(-a*num/den)
            return sp.cancel(a*s+2*b)

        def extract(j, k, r):
            raw = sp.cancel(-z*w*(w**j-z**j)*(w**k-z**k)/(w-z)**2)
            val = 0
            for term in sp.Add.make_args(sp.expand(raw)):
                coeff, powers = term.as_coeff_Mul()
                exps = powers.as_powers_dict()
                alpha, beta = int(exps.get(z, 0)), int(exps.get(w, 0))
                if alpha >= r:
                    val += coeff*z**alpha*moment(beta)
            n, d = sp.fraction(sp.cancel(val))
            return sp.div(n, d, z)[0].expand().coeff(z, r)

        for m in range(2, 9):
            val = extract(m, m, 2*m-2)
            check(identical(val-2*(1/t+A)/C), "positive pair")
            count += 1
            if m == 2:
                check(extract(m, -m, 2) == 0, "no second-order detection")
                continue
            s = m//2
            if m % 2:
                r, expected = 2*s, 4*(-t*C)**s
            else:
                r = 2*s-2
                expected = 4*(-t*C)**(s-1)*((m+1)-(m-1)*t*A)
            mixed = 2*extract(m, -m, r)
            check(identical(mixed-expected), "circular pair")
            count += 1
            if m == 4 and t == theta[0]:
                reject(identical(mixed-4*(-t*C)*(m-1)*(1-t*A)),
                       "omit subleading mixed terms")
    print("PASS", count, "Laurent coefficient checks, frequencies 2 through 8")


if __name__ == "__main__":
    print("SymPy", sp.__version__)
    drift_and_quarter()
    triangle()
    fourier()
    print("PASS all supplemental checks")
