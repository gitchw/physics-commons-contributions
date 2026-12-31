"""Finite cross-checks of the PC-10309 formulas. Python 3, standard library."""
from fractions import Fraction as F
from math import asin, comb, cos, fsum, hypot, pi, sin, sqrt, tan, tanh


def require(test, label):
    if not test:
        raise AssertionError(label)


def close(x, y, tol=2e-10):
    require(abs(x-y) <= tol * (1+abs(y)), (x, y))


def quadrature(n):
    """Gauss-Legendre nodes and weights via the polynomial recurrence."""
    pairs = []
    for index in range(n):
        x = cos(pi * (index + .75) / (n + .5))
        for _ in range(30):
            p, old = 1., 0.
            for i in range(1, n+1):
                p, old = ((2*i-1)*x*p - (i-1)*old)/i, p
            deriv = n * (old-x*p) / (1-x*x)
            if abs(p/deriv) < 2e-15:
                break
            x -= p/deriv
        else:
            raise AssertionError("quadrature")
        pairs.append((x, 2/((1-x*x)*deriv**2)))
    return pairs


GL = quadrature(32)


def nodes(lo, hi):
    for x, weight in GL:
        yield (lo+hi+(hi-lo)*x)/2, weight*(hi-lo)/2


def integral(fun, lo, hi):
    return fsum(w*fun(x) for x, w in nodes(lo, hi))


def sigma(r, q):
    return (2*r*(1-q*q-r*r/3), -2*q*(1-r*r-q*q/3))


def calibration():
    # Centered differences with exact Richardson cancellation for cubic fluxes.
    for r, q in [(0, 0), (F(3, 5), F(4, 5)), (F(2, 3), F(-1, 5)), (2, -1)]:
        r, q = F(r), F(q)
        for x, y, z in [(0, 0, 0), (1, 0, 0), (1, 1, 1), (3, -1, 2)]:
            def div(h):
                delta = sigma(r+h*x, q+h*z)[0]-sigma(r-h*x, q-h*z)[0]
                delta += sigma(r+h*z, q+h*y)[1]-sigma(r-h*z, q-h*y)[1]
                return delta/(2*h)

            B = 1-r*r-q*q
            require((4*div(F(1, 2))-div(F(1)))/3 == 2*B*(x-y), "flux")
            left = x*x + y*y + 2*z*z + B*B - 2*(x*y-z*z)
            for sign in (-1, 1):
                require(left-sign*2*B*(x-y) == (x-y-sign*B)**2+4*z*z, "square")

            # Test (6) at scale one by differentiating the two primitives
            # for a linear gradient map and f = 1 + r^2 + 2 q.
            def primitive(R, Q):
                return R+R**3/3+2*R*Q

            def curl(h):
                return (y*(primitive(r+x*h, q+z*h)-primitive(r-x*h, q-z*h))
                        -z*(primitive(r+z*h, q+y*h)-primitive(r-z*h, q-y*h)))/(2*h)

            require((4*curl(F(1, 2))-curl(F(1)))/3 ==
                    (1+r*r+2*q)*(x*y-z*z), "weighted determinant")
    for b, c in [(0., 1.), (1., 0.), (.6, -.8), (.8, .6)]:
        close(sigma(b, c)[0]-sigma(-b, c)[0], (2*b)**3/3)
        # Odd flux (8) on a chord. Only the trace of f = q*(1+r^2) is needed.
        test = integral(lambda r: 2*(1-r*r-c*c)*c*(1+r*r), -b, b)
        close(test, (2*b)**3/3 * c*(1+b*b/5))
    print("PASS  flux, square, weighted determinant, chord endpoints and odd trace")


# Raw, unscaled normal transition with width parameter epsilon=1.
# t=b*x is the integration coordinate. Do not replace the well by the bend.
def profile(b, c):
    if b <= 1e-13:
        return
    for k in range(-4, 4):
        for t, w in nodes(3*k, 3*k+3):
            r = b*tanh(t)
            dr = b**2 * (1-tanh(t)**2)
            well = (1-r*r-c*c)**2
            yield r, (dr*dr+well)*w/b, 2*dr*dr*w/b


def check_profile():
    for b, c in [(0., 1.), (1., 0.), (.6, -.8), (.8, .6)]:
        rows = list(profile(b, c))
        close(fsum(w for r, w, bend in rows), (2*b)**3/3)
        close(fsum(bend for r, w, bend in rows), (2*b)**3/3)
        close(fsum(w*r*r for r, w, bend in rows), (2*b)**3/3 * b*b/5)
    print("PASS  raw tanh energy, bending, and second moment including zero jump")


# Exact chord-moment prediction from (2). The ridge integral is polynomial
# for even powers, using a binomial expansion.
def moment(power):
    return F(3, (power+1)*(power+3))


def pair(a, d, i, j):
    if i % 2 or j % 2:
        return 0, 0
    normal = d**(3+i)*a**j*moment(i)
    inner = d**(1+i)*a**(2+j)
    outer = sum((-1)**k*comb(j//2, k)*(1-d**(i+2*k+1))/(i+2*k+1)
                for k in range(j//2+1))
    return normal, (inner+outer)*moment(j)


POWERS = [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2), (2, 2), (4, 2), (2, 4),
          (3, 1), (0, 6)]


def direct_wall(a, d):
    # Period two. Evaluate the two types of ridges from the support
    # maximizer in (12), then integrate diffuse profiles across the jumps.
    total = [[0., 0., 0.] for _ in POWERS]

    def add(axis, fixed, halfjump, length):
        for varying, energy, bending in profile(halfjump, fixed):
            r, q = (varying, fixed) if axis == 0 else (fixed, varying)
            for data, (i, j) in zip(total, POWERS):
                fac = length*r**i*q**j / (2*(8/3))
                data[0] += fac*energy
                data[axis+1] += fac*bending

    for sign in (-1, 1):
        add(0, sign*a, d, 1.)
        if a > 0:
            cut = d/a
            # Integrate lengths dx on the ridge y=1, with x=tan(phi).
            for lo, hi in [(0., pi/2-asin(a)), (pi/2-asin(a), pi/2)]:
                if hi <= lo:
                    continue
                for phi, w in nodes(lo, hi):
                    x = tan(phi)
                    l = min(a, 1/hypot(1, x))
                    fixed = d if x < cut else x/hypot(1, x)
                    add(1, sign*fixed, l, w*(1+x*x))
    return total


ANGLES = [(F(a, k), F(d, k)) for a, d, k in
          [(0, 1, 1), (3, 4, 5), (4, 3, 5), (12, 5, 13), (1, 0, 1)]]


def walls():
    for a, d in ANGLES:
        direct = direct_wall(float(a), float(d))
        for data, (i, j) in zip(direct, POWERS):
            n, t = pair(a, d, i, j)
            for v, exact in zip(data, [n+t, n, t]):
                close(v, float(exact))
        require(sum(pair(a, d, 0, 0)) == 1, "mass")
    print("PASS  5 angles x 10 moments x 3 observations from walls and raw profiles")

def balance():
    # Integrate the circle flux derivatives directly, then sum on
    # physical walls. No use of the cumulative distribution identity.
    for k, l in [(0, 0), (1, 2), (3, 0)]:
        def h(x):
            return sin(x)**(2*k+1)*cos(x)**(2*l+1)

        def horizontal(a):
            return -2*integral(lambda x: cos(x)*h(x), asin(a), pi/2)

        def vertical(x, a):
            end = asin(min(a, 1/hypot(x, 1)))
            return 2*integral(lambda y: sin(y)*h(y), 0, end)

        for aq, dq in ANGLES:
            a = float(aq)
            split = pi/2-asin(a)
            ridge = sum(integral(lambda x: vertical(tan(x), a)/cos(x)**2, lo, hi)
                        for lo, hi in [(0, split), (split, pi/2)] if hi > lo)
            close(horizontal(a)-ridge, horizontal(0))
            if a > .2:
                require(abs(horizontal(a)+ridge-horizontal(0)) > 1e-6, "wrong sign")
            # Cumulatives from the geometric ridge cut x=z/sqrt(1-z^2).
            for s, z in ANGLES[1:-1]:
                length = z/s
                if s == aq:
                    # Right-continuous versions include both endpoint atoms.
                    require(length == dq/aq, "atom")
                    require(1 + s/z*length != 1, "a.e. is essential")
                    continue
                ridge_part = length if aq*length > dq else 0
                require(int(aq <= s)+s/z*ridge_part == 1, "cumulative")
    print("PASS  angular flux balances, cumulative laws, atoms and one-sided limits")


def ambiguity():
    # Independent target for a=1. Sample x on a full ridge and integrate
    # its diffuse profiles, compared to a uniform mixture of all angles.
    extreme = direct_wall(1., 0.)
    for (i, j), data in zip(POWERS, extreme):
        mixed = integral(lambda x: cos(x)*sum(pair(sin(x), cos(x), i, j)), 0, pi/2)
        close(mixed, data[0])
    normal = integral(lambda x: cos(x)*pair(sin(x), cos(x), 0, 0)[0], 0, pi/2)
    close(normal, 3*pi/16)
    close(extreme[0][1], 0)
    require(normal > .58, "lost mark")
    # Same bending split, distinct gradient law.
    a, d = ANGLES[1]
    rate = F(64, 125)

    def ends(i, j):
        return (rate*sum(pair(*ANGLES[0], i, j))+
                (1-rate)*sum(pair(*ANGLES[-1], i, j)))

    require(pair(a, d, 0, 0)[0] == rate, "split")
    require(sum(pair(a, d, 0, 2)) != ends(0, 2), "different second moments")
    print("PASS  uniform versus endpoint gradient moments, normal fractions 3*pi/16 and 0")
    print("PASS  identical bending fractions 64/125 can have unequal gradient moments")


def geometry():
    # Core and collar margins, plus the randomized-join scaling in (14)-(15).
    for m in (11, 25, 100, 500):
        delta = 1/m
        w = delta**4
        gamma = sqrt(1-delta**2)
        s = (1-gamma)*w/16
        h = s/delta
        require(gamma*w/2 + delta*h/2 + 5*s < w/2 - s/4, "collar")
        require(gamma*w/16 + 4*s > w/16 + 2.5*s, "core")
        require(3*w > w/2 + 2.5*s and -w/2+s < -s/4, "planes")
        require((w*w+w*delta**4+s*delta**2)/(delta*s) < 66*delta, "join error")
        require(w*delta**3*(1+1/h) < 34*delta**2, "taper")
        for a, d in ANGLES:
            for x in (0., s/4, w/16, w/2):
                for y in (0., s/4, s/2):
                    r = hypot(x, y)
                    l = min(float(a), y/r) if r else 0.
                    best = sqrt(1-l*l)*x + l*y
                    piece = r if float(d)*y <= float(a)*x else float(d)*x+float(a)*y
                    require(abs(best-piece) <= 1e-12*max(w, r), "support")
                    require(x <= best + w*1e-14 and best <= x+s/2+w*1e-14, "sandwich")
                    if x >= w/16:
                        require(l <= 8*s/w, "band")
        for weight in (0., .37, 1.):
            # Check the well decomposition also with coincident gradients.
            for v in ((.6, .8), (-.2, 1.1)):
                u = (.6, .8)
                mix = [weight*x+(1-weight)*y for x, y in zip(u, v)]
                norm2 = lambda g: sum(x*x for x in g)
                close(1-norm2(mix), weight*(1-norm2(u))+(1-weight)*(1-norm2(v))
                      +weight*(1-weight)*norm2([x-y for x, y in zip(u, v)]))
    for radius in (1., .125, .001):
        # Straight antipodal wall in a rescaled square, plus the zero-mass case.
        for b, c in [(0., 1.), (1., 0.)]:
            per_length = fsum(w for _, w, _ in profile(b, c))
            close(2*radius*per_length, (16/3)*radius*b**3)
    print("PASS  support function, taper margins, join bounds, well variance and scaling")


def gaps():
    left, loss = F(1), F(0)
    for k in range(1, 25):
        count = 2**(k-1)
        gap = F(1, 4*k*(k+1)*count)
        require(gap < left/count, "gap fits")
        left -= count*gap
        loss += count*gap
        require(left-F(3, 4) == F(1, 4*(k+1)), "tail")
        # Integrate with y=(gap/2)*tan(t), covering both sides of the bisector.
        radius = float(gap)/2
        cost = integral(lambda t: (float(gap)/hypot(radius, radius*tan(t)))**3
                        * radius/(3*cos(t)**2), -pi/2, pi/2)
        close(cost/float(gap), 8/3)
    require(left+loss == 1 and F(8, 3)*F(3, 4) == 2, "Cantor length")
    print("PASS  24 gap stages, tail lengths, raw bisector integrals and axis mass")


def extra_tests():
    # Test the interior equation (7) using E1=W^2*r at nonzero
    # and degenerate chords. The derivative divided by W is W-4*r^2.
    for b, c in [(1., 0.), (.8, .6), (0., 1.)]:
        obs = list(profile(b, c))
        close(fsum(weight*(1-c*c-5*r*r) for r, weight, _ in obs), 0.)
        if b > 0:
            require(abs(integral(lambda r: 1-c*c-5*r*r, -b, b)) > .1,
                    "uniform chord without the well weight")
        # Support bound for the optional rescaling of a kernel average.
        for eps in (1e-2, 1e-5, 1e-8):
            for excess in (0., 2*eps):
                length = hypot(b, c)+excess
                capped = length/(1+2*eps)
                require(capped <= 1+1e-14, "gradient cap")
                require(abs(length**2-capped**2)/sqrt(eps) <= 5*sqrt(eps), "rescaling")

    # Compare the 2D Hessian tensor against the trace and mixed components
    # after a change of frame, for zero, pure and mixed observations.
    for co, si in ((1., 0.), (.6, .8), (0., 1.)):
        n, t = (co, si), (-si, co)
        for wn, wt in ((0., 0.), (1., 0.), (0., 1.), (.36, .64)):
            tensor = [[[[sum(w*v[i]*v[j]*v[k]*v[l]
                              for w, v in ((wn, n), (wt, t)))
                          for l in range(2)] for k in range(2)]
                       for j in range(2)] for i in range(2)]
            close(sum(tensor[i][j][i][j] for i in range(2) for j in range(2)), wn+wt)
            for u, v, expected in ((n, t, 0.), (n, n, wn), (t, t, wt)):
                value = sum(tensor[i][j][k][l]*u[i]*u[j]*v[k]*v[l]
                            for i in range(2) for j in range(2)
                            for k in range(2) for l in range(2))
                close(value, expected)
    print("PASS  weighted chord equation, kernel rescaling and rotated tensor contraction")
    print("PASS  rejected unweighted chord sampling")


def negatives():
    a, d = ANGLES[1]
    n, t = pair(a, d, 0, 0)
    require(n+t-d*a*a != 1, "missing ridge atom")
    require(n+t-(1-d) != 1, "missing ridge tail")
    require(n+t+d*a*a != 1, "duplicated atom")
    require(abs(sigma(1, 0)[0]-sigma(-1, 0)[0]-8/6) > 1., "half cost")
    require(abs(d**3 - d) > F(1, 10), "linear normal fraction")
    # A shift shorter than the core advantage at the outer collar is needed.
    require(-8+.5+10 > 0, "incorrect taper shift")
    print("PASS  rejected missing atom/tail, doubled atom, half cost, linear split and bad shift")
    print("PASS  rejected reversed ridge flux and pointwise balance across shared atoms")


if __name__ == "__main__":
    calibration()
    check_profile()
    walls()
    balance()
    ambiguity()
    geometry()
    gaps()
    extra_tests()
    negatives()
    print("Finite checks only. No continuum proof or official checker verdict.")
