"""Exact, finite checks for PC-10307. No external packages or file writes."""

from fractions import Fraction as F
from itertools import product


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def algebra():
    # Direct expansion of (4) including the determinant, before taking limits.
    vals = (F(-2), F(-1, 3), F(0), F(2, 5), F(1))
    bad = False
    for x, y, z, b, sig in product(vals, vals, vals, vals, (-1, 1)):
        norm = x*x + y*y + 2*z*z + b*b
        det = x*y - z*z
        excess = norm - 2*det - 2*sig*b*(x-y)
        require(excess == (x-y-sig*b)**2 + 4*z*z, "square")
        bad |= excess != (x-y-sig*b)**2 + 2*z*z
        f, d = F(3, 7), F(-2, 3)
        remainder = y*y + 2*z*z + (x-sig*f*b)**2 + (1-f*f)*b*b
        flux = sig*(2*f*b*x + d*b*z)
        require(remainder == norm - flux + sig*d*b*z, "odd-test residual")
    require(bad, "failed to reject a wrong shear coefficient")
    # Antipodal: the transverse alternative also saturates (4).
    require((0 - (-1) - 1)**2 == 0 and (-1)**2 > 0, "second axis")
    print("PASS 1250 rational square tests, residual, second axis, wrong shear rejected")


def chord():
    # f=q is a local polynomial model for (5) on the disk.
    # A=2*r*q*(1-q^2-r^2/3). The correction G' cancels on both arcs.
    def aq(r, q):
        return 2*r*(1-3*q*q-r*r/3)

    def gp(r):
        return -2*r*(1-3*(1-r*r)-r*r/3)

    def a1(r, q):
        return 2*r*q*(1-q*q-r*r/3)

    values = [F(i, 7) for i in range(-7, 8)]
    for r, q in product(values, repeat=2):
        require(aq(r, q)+gp(r) == 6*r*(1-r*r-q*q), "division in (5)")
    for k in range(-25, 26):
        z = F(k, 26)
        c, a = 2*z/(1+z*z), (1-z*z)/(1+z*z)
        require(aq(a, c)+gp(a) == aq(a, -c)+gp(a) == 0, "both arcs")
        mass = 2*(2*a**3-2*a**3/3)
        require(mass == 8*a**3/3, "law normalization")
        require(a1(a, c)-a1(-a, c) == mass*c, "odd chord moment")
        second = 4*(a**5/3-a**5/5)
        require(second == mass*a*a/5, "second moment")
    # If f=1, A_q=-4rq has opposite values on the two arcs.
    r, q = F(3, 5), F(4, 5)
    require(-4*r*q != -4*r*(-q), "even test incorrectly allowed")
    print("PASS odd flux on 225 points, 51 chords, even-test cancellation rejected")


def geometry():
    # Rational parametrization of the taper slopes.
    for i in range(1, 51):
        z = F(1, 21*i)
        alpha = 2*z/(1+z*z)
        gamma = (1-z*z)/(1+z*z)
        b = 1-gamma
        w = alpha**4
        s = b*w/16
        h = s/alpha
        require(0 < alpha < F(1, 10) and gamma*gamma+alpha*alpha == 1, "slope")
        require(alpha**2/2 <= b <= alpha**2, "tilt")
        require(5*s + alpha*h/2 - b*w/2 < -s/4, "old wins at side")
        require(-w/2+s < -s/4, "old wins at ends")
        require(4*s-b*w/16 > 2*s+s/2, "taper off near crease")
        require(w/2+2*s+s/2 < 3*w, "planes off in central strip")
        require((w*w+w*alpha**4+s*alpha**2)/s <= 65*alpha**2, "join scaling")
        require(w*alpha**3/h <= 32*alpha**2, "taper cost")
        # A taper without the reduction in normal slope loses the switch.
        require(not (5*s+alpha*h/2 < -s/4), "untilted switch")
        # Integral of (d^2/4+x^2)^(-3/2) is 2/(d/2)^2 on the line.
        require(s**3*2/(3*(s/2)**2) == 8*s/3, "bisector")
        require(s**3/(3*(s/2)**2) != 8*s/3, "lost half-line")
    print("PASS 50 taper scales, join bounds, untilted taper and half-line rejected")



def joins():
    # An independent C^2 model of (11), eta=1. Each jet stores value,
    # gradient, symmetric Hessian (xx,xy,yy), and the weighted leaf energy.
    def energy(g, h):
        return h[0]**2 + 2*h[1]**2 + h[2]**2 + (1-g[0]**2-g[1]**2)**2

    def leaf(value, g, h):
        return value, g, h, energy(g, h)

    def combine(u, v, sign):
        x = sign*(u[0]-v[0])
        if abs(x) >= 1:
            return u if x > 0 else v
        plus = F(3, 16)+x/2+3*x*x/8-x**4/16
        weight = F(1, 2)+3*x/4-x**3/4
        curvature = sign*F(3, 4)*(1-x*x)
        dx, dy = [a-b for a, b in zip(u[1], v[1])]
        mix = lambda a, b: weight*a+(1-weight)*b
        g = tuple(map(mix, u[1], v[1]))
        h = tuple(a+curvature*z for a, z in zip(
            map(mix, u[2], v[2]), (dx*dx, dx*dy, dy*dy)))
        return v[0]+sign*plus, g, h, mix(u[3], v[3])

    # At equality of two affine leaves the weighted leaf cost is zero,
    # while their smoothed join has positive bending and potential.
    zero = (F(0),)*3
    wall = combine(leaf(F(0), (1, 0), zero), leaf(F(0), (-1, 0), zero), 1)
    require(wall[3] == 0 and energy(*wall[1:3]) == 10, "missing join error")
    for i in range(100):
        leaves = []
        for j in range(5):
            val = F(((i+17)*(j+3)) % 23 - 11, 4)
            grad = (F((3*i+5*j) % 11-5, 4), F((i+3*j) % 7-3, 3))
            hess = (F(i % 5-2), F(j-2), F((i+j) % 3-1))
            leaves.append(leaf(val, grad, hess))
        jet = leaves[0]
        for other in leaves[1:4]:
            jet = combine(jet, other, -1)
        jet = combine(jet, leaves[4], 1)
        fourth = sum(sum((x-y)**2 for x, y in zip(a[1], b[1]))**2
                     for k, a in enumerate(leaves) for b in leaves[:k]
                     if abs(a[0]-b[0]) <= 8)
        tau = F(1, 10)
        require(energy(*jet[1:3]) <= (1+tau)*jet[3]+200*fourth/tau, "join")
    print("PASS 100 five-leaf jet tests, dropping the join error rejected")


def cantor():
    length = F(1)
    for k in range(1, 101):
        count = 2**(k-1)
        gap = F(1, 4*k*(k+1)*count)
        require(0 < gap < length/count, "gap does not fit")
        length -= count*gap
        require(length == F(3, 4)+F(1, 4*(k+1)), "tail")
        require(1/gap >= 2**(k-1), "log bound")
    require(F(8, 3)*F(3, 4) == 2, "antipodal mass")
    require(F(4, 3)*F(3, 4) != 2, "wrong normalization")
    print("PASS 100 Cantor stages, antipodal mass 2, half normalization rejected")


if __name__ == "__main__":
    algebra()
    chord()
    geometry()
    cantor()
    joins()
    print("Scope: finite algebra checks only. The analytic proof needs expert review.")
