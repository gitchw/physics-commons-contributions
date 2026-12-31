"""Deterministic checks of selected identities in proof.md. Standard library only."""
from fractions import Fraction as F
from math import cos, fsum, isclose, pi, sqrt
from itertools import combinations


def require(truth, message):
    if not truth:
        raise AssertionError(message)


def reject(test, label):
    try:
        test()
    except AssertionError:
        print("REJECT", label)
        return
    raise AssertionError("negative control accepted: " + label)


def profile(lengths, roots, widths, charge, cost):
    # p=2*pi*b.  Each short boundary segment has constant p here.
    flux = sum(l * s**2 * w for l, s, w in zip(lengths, roots, widths))
    energies = sum(l * s**4 * w**3 / 6 for l, s, w in zip(lengths, roots, widths))
    require(flux == charge, "wrong total 2*pi*Q")
    require(energies == cost, "wrong total 2*pi*J")
    require(len({s*w for s, w in zip(roots, widths)}) == 1, "unequal plateau heights")


def check_profiles():
    lengths = [2, 3, 5, 7]
    roots = [F(1, 3), F(5, 2), F(3), F(7, 4)]
    q = F(47)
    a = q / sum(l*s for l, s in zip(lengths, roots))
    widths = [a/s for s in roots]
    j = q*a*a/6
    profile(lengths, roots, widths, q, j)
    for r in [7, 31, 105]:
        b = 1/pi
        I = 2*pi*r*sqrt(b)
        require(isclose(pi*float(q)**3/(3*I**2), float(q)**3/(12*r**2)),
                "constant density normalization")
    for n in (12, 30, 101):
        e = F(1, n)
        require((1-e)*(1+3*e) >= 1+e, "inner smoothing misses target")
    # Independent polynomial integrals on 0<u<1.
    integral = lambda coefs: sum(F(c, k+1) for k, c in enumerate(coefs))
    outside = integral([1, -2, 1])/2
    gradient = integral([1, -2, 1])/2
    require(outside == gradient == F(1, 6) and F(1, 2)-outside == 2*gradient,
            "gap in exponential upper bound")
    print("PASS sector flux, energy, smoothing margin and uniform normalization")
    flat = q / sum(l*s*s for l, s in zip(lengths, roots))
    reject(lambda: profile(lengths, roots, [flat]*len(roots), q, j),
           "constant width at varying density, same flux")
    reject(lambda: profile(lengths, roots, widths, q, 2*j), "doubled Dirichlet cost")


def check_circle():
    # Ideal exterior profile on b(r,theta) = 1 + 0.4*(r/R)*cos(theta).
    # Integrate along each normal exactly, using midpoint angular quadrature.
    # E_rad below includes polar curvature. Angular energy is excluded.
    angles = 1440
    dt = 2*pi/angles
    ts = [dt*(i+0.5) for i in range(angles)]
    p = [2*pi*(1+0.4*cos(t)) for t in ts]
    for R in [64, 1024, 16384]:
        Q = R**1.5
        I = dt*R*fsum(sqrt(k/(2*pi)) for k in p)
        a = sqrt(2*pi)*Q/I
        J = pi*Q**3/(3*I**2)
        flat = curvature = outer = 0
        for t, k in zip(ts, p):
            width = a/sqrt(k)
            flat += dt*R*a**4/(4*pi*width*3)
            curvature += dt*a**4/(4*pi*12)
            outer += dt*R*width*a*a/2*(
                (1+0.4*cos(t))/3 + (1+0.8*cos(t))*width/R/12
                + 0.4*cos(t)*(width/R)**2/30)
        flux = dt*R*fsum(a*sqrt(k) for k in p)/(2*pi)
        require(abs(flux/Q-1) < 1.e-12 and abs(flat/J-1) < 1.e-12, "normalization")
        require(abs((flat+curvature)/J-1) < a/R and abs(outer/J-1) < a/R, "curvature")
        print(f"PASS nonuniform circle R={R} E_rad/J={(flat+curvature)/J:.9f} outer/J={outer/J:.9f}")


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def hess(r, v, w):
    r2 = dot(r, r)
    return 2*dot(r, v)*dot(r, w)/r2**2 - dot(v, w)/r2


def trace(second):
    for i, j in combinations(range(1, 8), 2):
        r = (F(i), F(-j, 3))
        s = F(i+j+1, i) - F(i+j+1, j)
        t = F(i-j, i+j)
        value = hess(r, (s, 0), (t, 0)) + second*hess(r, (0, s), (0, t))
        require(value == 0, "mixed trace does not cancel")


def check_flow():
    trace(1)
    print("PASS mixed Hessian trace for 21 unequal-weight pairs")
    reject(lambda: trace(-1), "opposite sign in one coordinate")
    # Independent centered differences of the pair kernel in (12) and (22).
    x, y = (1.1, -0.4), (-0.8, 1.3)
    v, u = (0.7, 0.5), (0.3, -1.1)
    w = lambda z: (z[0]*z[1], z[0]**2 + z[1])
    dw = lambda z, h: (z[1]*h[0] + z[0]*h[1], 2*z[0]*h[0]+h[1])
    r = sub(x, y)
    g = tuple(-a/dot(r, r) for a in r)
    def kernel(p, q):
        d = sub(p, q)
        return -dot(d, sub(w(p), w(q)))/dot(d, d)
    def path(z, h, t):
        return tuple(a+t*b for a, b in zip(z, h))
    for delta, other in [(v, u), ((1., 0.), (0., 0.)), ((0., 1.), (0., 0.))]:
        value = lambda t: kernel(path(x, delta, t), path(y, other, t))
        step = 1.e-5
        num = (value(step)-value(-step))/(2*step)
        term = hess(r, sub(delta, other), sub(w(x), w(y)))
        predicted = term + dot(g, sub(dw(x, delta), dw(y, other)))
        require(abs(num-predicted) < 1.e-8, "pair derivative mismatch")
        require(abs(num-term) > 1.e-4, "dropped derivative should be detectable")
    print("PASS simultaneous and one-particle derivatives, tolerance 1e-8")
    print("REJECT omission of the velocity derivative in all three tests")


def check_variance():
    # Small finite site test for the induction of Section 6, beta=1.
    sites = [-3, -1, 0, 2, 6]
    weights = [1, 3, 7, 9, 2]
    values = [4, -2, 7, 1, -5]
    for n in range(2, len(sites)+1):
        mass = one = two = diag = 0
        for state in combinations(range(len(sites)), n):
            weight = 1
            for i in state:
                weight *= weights[i]
            for i, k in combinations(state, 2):
                weight *= abs(sites[i]-sites[k])
            s = sum(values[i] for i in state)
            mass += weight
            one += weight*s
            two += weight*s*s
            diag += weight*sum(values[i]**2 for i in state)
        require(n*(two*mass-one**2) <= n*diag*mass-one**2, "variance check")
    print("PASS finite weighted variance inequality at beta=1, N=2 through 5")
    def negative_type(beta):
        z, c = (-1, 0, 1), (1, -2, 1)
        total = sum(a*b*abs(i-j)**beta for a, i in zip(c, z) for b, j in zip(c, z))
        require(total <= 0, "distance kernel fails negative type")
    negative_type(1)
    reject(lambda: negative_type(3), "extension of the distance argument to beta=3")


if __name__ == "__main__":
    check_profiles()
    check_circle()
    check_flow()
    check_variance()
    print("DONE selected identities only. The asymptotic proof requires expert review.")
