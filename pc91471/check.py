"""PC-91471. Conditional arithmetic given the six published end bounds.
Standard library only. Run with python -B check.py.
"""

from fractions import Fraction as Q
from math import factorial as fac, sin, cos, pi, fsum

# Units are 10^-10 throughout the integer interval calculations.
D = 10**10
K0, K1 = 25132679715, 25132679716
C0, C1 = 1925710119, 1925710121


def dec(s):
    q = Q(s) * D
    if q.denominator != 1:
        raise ValueError("decimal off grid")
    return int(q)


# Xie, pinned check_output.txt, read in the order main, probe 1, probe 2
# within each sign. Each phase has radius 10^-8. Costs round outwards.
UP = [(dec(x), dec(y)) for x, y in (
    ("1.80561956", ".59125572"), ("1.84540608", ".59179556"),
    ("1.76582842", ".59165674"))]
LOW = [(dec(x), dec(y)) for x, y in (
    (".55727698", ".78326395"), (".59707123", ".78237182"),
    (".51749356", ".78274537"))]
ROWS = [(".596", "1.749", "1.852", "3.010", ".0001"),
        (".60", "1.74", "1.86", "3.00", ".005"),
        (".65", "1.71", "1.90", "2.96", ".035"),
        (".75", "1.61", "2.00", "2.86", ".084"),
        (".85", "1.51", "2.10", "2.76", ".119"),
        ("1.00", "1.36", "2.25", "2.61", ".168")]


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def constants():
    a, b = Q(K0, D), Q(K1, D)

    def poly(x):
        return x**4 + 2*x**3 - 3*x**2 - 15*x - 15

    def der(x):
        return 4*x**3 + 6*x**2 - 6*x - 15

    def exp_partial(x, n):
        return sum((-x)**j / fac(j) for j in range(n + 1))

    need(2 < a < b < 3 and poly(a) < 0 < poly(b), "root")
    # der is positive increasing here. Exp(-x) is decreasing.
    need(0 < Q(C0, D) < der(a)*exp_partial(b, 27)/30, "c lower")
    need(der(b)*exp_partial(a, 28)/30 < Q(C1, D), "c upper")
    need(K1*C1 < D**2, "force positive")
    need(Q(16, 5)**23 / fac(23) < Q(1, D), "sine remainder")


def ceildiv(n, d):
    return -((-n)//d)


# Common denominator for D times the 21st degree sine polynomial at n/D.
DEN = fac(21)*D**20
COEF = [(-1)**j * (fac(21)//fac(2*j+1))*D**(20-2*j) for j in range(11)]


def sine_upper(l, h, p):
    # x = (k/2)(s-phase). Bound |sin x| using a center and Lipschitz 1.
    mid2 = l+h-2*p
    n = K0*mid2//(4*D)
    need(5*abs(n) <= 16*D, "Taylor range")
    q = 0
    for b in reversed(COEF):
        q = q*n*n+b
    val = ceildiv(abs(q*n), DEN)
    rad = ceildiv(K1*(h-l+2*100)+(K1-K0)*abs(mid2), 4*D)
    return min(D, val+rad+2)  # floor of center and Taylor remainder


def bound(l, h, rate):
    us = [(sine_upper(l, h, p), u) for p, u in UP]
    vs = [(sine_upper(l, h, p), v) for p, v in LOW]
    lo = max(v-ceildiv(C1*y, D) for y, v in vs)
    hi = min(u+ceildiv(C1*x, D) for x, u in us)
    need(lo <= hi, "inconsistent inputs")
    for x, u in us:
        for y, v in vs:
            if u < lo <= hi < v:
                q = min((lo-u)*(v-lo), (hi-u)*(v-hi))
                if K0*q*D > rate*C1*x*y:
                    return True
    return False


def cover(l, h, rate):
    if bound(l, h, rate):
        return 1
    need(h-l > 1, "unproved cell")
    m = (l+h)//2
    return cover(l, m, rate) + cover(m, h, rate)


def sharpness():
    # Xie data.json and probe.json, exact decimal coordinates.
    z = [(Q(x), Q(y)) for x, y in (
        ("-.6428449637908878", "-.765996313639101"),
        ("-.6803233086504458", "-.7329121336742286"),
        ("-.6037554034363068", "-.797169626115711"))]
    dual = [(Q(y), -Q(x)) for x, y in (
        (".7646532783680695", "-.6444419010748477"),
        (".7314843443155675", "-.6818582360001413"),
        (".7959022067983286", "-.6054252036325796"))]

    def unit(t):
        return ((1-t*t)/(1+t*t), -2*t/(1+t*t))

    def dot(x, y):
        return x[0]*y[0]+x[1]*y[1]

    def det(x, y):
        return x[0]*y[1]-x[1]*y[0]

    a, b = unit(Q("2.0222")), unit(Q("2.2868"))
    d = dual[0]
    need(all(dot(x, x) < 1 for x in z+dual), "six amplitudes")
    need(dot(a, a) == dot(b, b) == 1 and 0 < dot(a, b) < 1, "sector")
    alpha = det(d, b)/det(a, b)
    beta = det(a, d)/det(a, b)
    need(alpha > 0 and beta > 0 and alpha+beta > 1, "main normal")
    # Each exact unrounded bound differs from its tabulated value by
    # less than 10^-8 in the inward direction. Use the adverse endpoints.
    eps = Q(1, 10**8)
    u = [Q(v, D)-eps for _, v in UP]  # lower bounds on U_i
    v = [Q(v, D)+eps for _, v in LOW]  # upper bounds on V_i
    Uhi, Vlo = Q(UP[0][1], D), Q(LOW[0][1], D)
    c0, c1 = Q(C0, D), Q(C1, D)
    for i in range(3):
        m = min(dot(z[i], h) for h in (a, b, d))
        need(m > 0 and v[0]-c0*m < u[i], "primal plane")
        if i:
            need(Uhi < u[i], "constant floor")
            need(Vlo > v[i] and any(
                c1**2*sum((x-y)**2 for x, y in zip(dual[i], h)) < (Vlo-v[i])**2
                for h in (a, b)), "dual plane")
    qlo, qhi = (Vlo-Uhi)/c1, (v[0]-u[0])/c0
    need(0 < qlo < qhi < 1 and qhi**2 < (1+dot(a, b))/2, "two plateaus")

    def cosine(x, n):
        return sum((-1)**j*x**(2*j)/fac(2*j) for j in range(n+1))

    x, y = Q(K1, D)*Q(".12170")/4, Q(K0, D)*Q(".12171")/4
    need(0 < x < y < 1 and cosine(x, 3) > qhi and cosine(y, 4) < qlo,
         "width sum")
    # A spurious positive horizontal normal makes the main upper test fail.
    need(Vlo-c0*z[0][0] > Uhi, "altered plane")
    print("Two-plateau convex example passed all six amplitude tests.")
    print("Altered plane rejected by main primal test.")
    print("Sharp abstract width sum strictly between 0.12170 and 0.12171.")


def flux_test():
    # Independent floating check of both cut signs by direct quadrature.
    # z=1, w=3/5+4i/5. Integrate on the positive half and use parity.
    k, c = K0/D, C0/D
    n = 16000
    gap, force = [], []
    for j in range(n):
        x = (j+.5)*40/n
        v = 128/(5*pi)*x*x/(1+x*x)**5
        dv = 256/(5*pi)*x*(1-4*x*x)/(1+x*x)**6
        gap.append(x*v*.8*sin(k*x))
        force.append(-x*dv*(2+.6*cos(k*x)))
    g, b = fsum(gap)*40/n, fsum(force)*40/n
    need(abs(g-c*.8) < 1e-8 and abs(b-(1-k*c*.6)) < 1e-8, "flux test")
    need(abs(g+c*.8) > .1 and abs(b-(1+k*c*.6)) > .1, "sign controls")
    print("Floating cross-cut test passed. Both reversed signs rejected.")


def controls():
    # A local convex cost can have two intervals. The endpoint rank test
    # must reject their full Cartesian product for the brake.
    r, s, t, u = Q(1, 3), Q(2, 3), -Q(1, 2), -Q(1, 4)
    b = Q(K0*C0, D**2)

    def det(r, s, t, u):
        return (1-b*r*t)*(1-b*s*u)-(1-b*r*u)*(1-b*s*t)

    need(det(r, s, t, u) == -b*(r-s)*(t-u) != 0, "rank obstruction")
    need(det(r, r, t, u) == det(r, s, t, t) == 0, "singleton")
    # This is a rejection by the sufficient test, not a counterexample
    # to the actual slope of the physical cost.
    need(not bound(dec(".60"), dec(".60"), dec(".05")), "inflated rate")
    need(not bound(UP[0][0], UP[0][0], 1), "near extremum")
    print("Rank obstruction and singleton controls passed.")
    print("Inflated rate at 0.60 and a positive rate at the main upper probe uncertified as expected.")


def main():
    constants()
    print("Rational k, c and Taylor bounds passed.")
    print("Inputs: six rounded phase and half-cost bounds from Xie #15374.")
    for a, b, d, e, q in ROWS:
        counts = [cover(dec(l), dec(h), dec(q)) for l, h in [(a, b), (d, e)]]
        print(f"[{a},{b}] decreasing, [{d},{e}] increasing, |slope| > {q}, cells {counts}")
    sharpness()
    flux_test()
    controls()
    print("Local checks passed. No official checker.")


if __name__ == "__main__":
    main()
