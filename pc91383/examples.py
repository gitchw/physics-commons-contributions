"""Floating-point examples and cross-checks. No proof depends on this file."""
from functools import lru_cache
from math import acos, cos, pi, sin, sqrt
from sys import argv

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def integral(f, a=0, b=1):
    return quad(f, a, b, epsabs=2e-12, epsrel=2e-12)[0]


@lru_cache(maxsize=4096)
def arc(t):
    """Return X, F and h for the branch slope t in the certified search window."""
    if abs(t) > .5:
        raise ValueError("outside the search window")

    def halves(h, moment):
        def pos(u):
            z = 1-u*u
            return 2*(z if moment else 1)/sqrt((1+z)*(h+z))

        def neg(u):
            z = h*(1-u*u)
            return 2*sqrt(h)*(-z if moment else 1)/sqrt(1-z*z)

        value = integral(pos) + integral(neg, max(t, 0), 1)
        if t < 0:
            value += integral(neg, 0, -t)
        return value

    h = brentq(lambda h: halves(h, True), .1, .90/(1-max(t, 0)**2), xtol=1e-14)
    x = 2*acos(-h*(1-t*t))
    # Cost equals length at the unscaled speed q.
    return x, 2*sqrt(h)*halves(h, False), h


def branches(r):
    if r < 3 or r % 2 != 1:
        raise ValueError("expected an odd r >= 3")
    for d in range(1, r+1, 2):
        k, l = (r+d)//2, (r-d)//2

        def total(t):
            return k*arc(t)[0] - l*arc(-t)[0]

        nearest_below = int(d*arc(0)[0]/(2*pi))
        for n in (nearest_below, nearest_below+1):
            target = 2*pi*n
            if not total(-.5) < target < total(.5):
                continue
            t = brentq(lambda t: total(t)-target, -.5, .5, xtol=1e-14)
            c = k*arc(t)[1] + l*arc(-t)[1]
            yield c, d, n, t


def check_curve(r, result):
    """Independently integrate curvature, tangent, position and energy via (13)."""
    c, d, n, t = result
    length = turn = energy = 0.
    for sign, count in ((1, (r+d)//2), (-1, (r-d)//2)):
        if not count:
            continue
        x, f, h = arc(sign*t)

        def rhs(s, state):
            a, kappa = state[:2]
            return kappa, -sin(a)/(2*h), cos(a), sin(a), kappa*kappa

        sol = solve_ivp(rhs, (0, f), [-sign*x/2, t, 0, 0, 0],
                        method="DOP853", rtol=2e-12, atol=1e-13)
        if not sol.success:
            raise ArithmeticError("ODE integration failed")
        a, kappa, dx, dy, e = sol.y[:, -1]
        err = max(abs(a-sign*x/2), abs(kappa-t), abs(dx), abs(dy), abs(e-f))
        if not err < 2e-9:
            raise ArithmeticError("arc endpoint or energy discrepancy")
        length += count*f/c
        turn += count*(a+sign*x/2)
        energy += count*e*c
    if not max(abs(length-1), abs(turn-2*pi*n)/r, abs(energy/c**2-1)) < 2e-9:
        raise ArithmeticError("cycle discrepancy")


def main(values):
    f0 = arc(0)[1]
    print("Illustrative floating point only. ODE checks use tolerance 2e-9.")
    print("x0 = %.9f, b = %.9f" % (arc(0)[0], f0*f0))
    print("r   d   n        t          energy        gap    ODE")
    for r in values:
        result = min(branches(r))
        c, d, n, t = result
        check_curve(r, result)
        print("%3d %3d %3d  % .7f  %13.6f  %.7f  PASS" %
              (r, d, n, t, c*c, (c-r*f0)*(c+r*f0)))
        if r == 3:
            for cost, diff, _, _ in sorted(branches(3)):
                print("    d=%d estimated root excess %.6f" % (diff, cost-3*f0))


if __name__ == "__main__":
    main([int(s) for s in argv[1:]] or [3, 5, 7, 9, 11, 13, 21, 33, 55, 101])
