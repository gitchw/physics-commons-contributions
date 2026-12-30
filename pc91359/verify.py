"""Supplementary checks for the planar arc theorem. Standard library only."""
from fractions import Fraction as F
from math import asin, cos, hypot, pi, sin, sqrt


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def atan_bounds(q):
    # Alternating series for atan(1/q). The first omitted term is positive.
    s = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(12))
    return s, s + F(1, 25*q**25)


def exact(z=F(1, 10000), eps=F(3, 4000), nine=True):
    a0, a1 = atan_bounds(5)
    b0, b1 = atan_bounds(239)
    # Machin's identity
    r0, r1 = 4*a0-b1, 4*a1-b0
    lo, hi = F("1.4142135"), F("1.4142136")
    require(F("3.1415926") < 4*r0 < 4*r1 < F("3.1415927"), "pi")
    require(lo**2 < 2 < hi**2, "sqrt")
    t0, t1 = r0/hi-r1/2, r1/lo-r0/2
    a_min = (t0-3*(1-r0)/4+3*eps/16)/6
    a_max = (t1-3*(1-r1)/4+3*eps/16)/6
    if not nine:
        a_min = a_max = F(0)
    b_min = (1-r1)/4+2*a_min-eps
    b_max = (1-r0)/4+2*a_max-eps
    require(t0 > 3*(1-r0)/4, "peak obstruction")
    require(a_min > 0 and b_min > 0 and 3*b_max+F(45, 16)*eps >= t0,
            "peak and positive weights")
    require(r0**3/2 > 729*a_max+15*eps, "concavity")
    require(F(".000308") < a_min < a_max < F(".000309"), "nine range")
    require(F(".053") < b_min < b_max < F(".054"), "three range")
    k0, k1 = 1-60*z*z, 1+60*z*z
    require(12*r1/(1-r1) < 60, "k")
    require(F(40, 27)+F(3, 16) < F(15, 8), "transport coefficient")
    require(25*z/2 < F(15, 8)*k0*eps, "correction capacity")
    require(0 < k0 <= k1 and k1*(a_max+b_max+eps) < 1, "total mass")
    require(3*a_max < b_min+eps, "edge sign")
    require(r0*r0/2-F("2.8")*z-81*k1*a_max > F(".27")
            > F(15, 2)*k1*eps, "inner margin")
    # Verify elementary remainder budgets in the proof for 0 <= d <= 2z.
    D = 2*z
    require((1-D)**7 > F(15, 16)**2 and 4*(1-D)**3 > 1, "Taylor bounds")
    require((1+D*D)**2 < (1+3*D*D)**2*(1-D*D)**3, "paired edge")
    require((r0/2*(1-D*D))**2*(1-D) > F(".39")**2*(1+D)**3, "edge")
    require(8+3*z+4*(1+3*z+8*z*z) < 20, "A remainder")
    require(20+2+z+F("3.01")*F("1.01") < 40, "edge remainder")
    p, q, t = F("3.01"), F("2.01"), F("1.01")
    require(20+5+8+p*q+p*t+q*t+p*q*t*z < 60, "product")
    require(r1*r1/lo*(5+60*z) < F("2.8"), "global variation")
    require(r1*r1/lo*(2+120*z) < 1, "outer variation")
    require(21*r1/lo+20*r1+60*t1 < 60, "center remainder")
    require((3-2*lo)*r1/lo+60*z < F(1, 4), "center")


def jumps(flip=False):
    # Compare direct switch counting against the two outer tails and inner step.
    for parts in [(1, 2, 3, 4, 5, 7), (9, 1, 1, 1, 3, 1), (1,)*6]:
        p = [F(2*w, sum(parts)) for w in parts[::2]]
        l = [F(2*w, sum(parts)) for w in parts[1::2]]
        q = [p[i]+l[i] for i in range(3)]
        a = {0: F(0)}
        for i in range(6):
            a[i+1] = a[i]+2-q[i % 3]
        for i in range(-1, -7, -1):
            a[i] = a[i+1]-2+q[i % 3]
        b = {i: v-1-p[i % 3] for i, v in a.items()}
        for i in range(3):
            require(a[i+3]-a[i] == b[i+3]-b[i] == 4, "period")
            for j in range(-23, 70):
                u = F(j, 23)
                v = a[i]-u
                if v in b.values():
                    continue
                prev = max(n for n in b if b[n] < v)
                obs = 1 if (prev-i) % 2 else -1
                if u >= 1:
                    predicted = 1 if p[i] < u-1 < 2-l[i-1] else -1
                else:
                    predicted = 1 if u < -1+q[i]+p[(i+1) % 3] else -1
                require(obs == (-predicted if flip else predicted), "jump orientation")


def numerical():
    # Finite diagnostics using direct vectors rather than the derivative formula.
    r = pi/4
    for z in (0, 1/20000, 1/10000):
        norm = hypot(1+z, 1-z)
        c, s = (1+z)/norm, (1-z)/norm

        def length(t):
            return hypot(c*cos(r*t), s*sin(r*t))

        def bob(v):
            t = v-1
            x, y = cos(r*t), sin(r*t)
            return length(t)*x-length(t+2)*y, length(t)*y+length(t+2)*x

        def h(t, v):
            bx, by = bob(v)
            a = c*cos(r*t)/length(t)
            b = s*sin(r*t)/length(t)
            return r*c*s/length(t)**2*(c*b*bx-s*a*by)

        def edge(t):
            return h(t, t-1)

        def integral(func, start, stop, n=96):
            dx = (stop-start)/n
            return dx/3*sum((1 if j in (0, n) else 2 if j % 2 == 0 else 4)
                            * func(start+j*dx) for j in range(n+1))

        k = (1-integral(edge, 0, 4)/2)/(1-r)
        require(abs(k-1) <= 60*z*z+2e-13, "mass sample")
        for v in (-2.4, 0, .237, 1.5, 3.984):
            angle = r*v-asin((c*c-s*s)*sin(2*r*v))/2
            bx, by = bob(v)
            require(hypot(bx-cos(angle), by-sin(angle)) < 1e-13, "Bob angle")

            def phi(x):
                t = v+1+x
                return h(t, v)-edge(t)-k*r*(sin(r*(1+x))/sqrt(2)-.5)

            require(abs(integral(phi, 0, 2)) < 1e-10, "zero integral sample")
            require(abs(phi(1)) <= z/4+1e-13, "midpoint sample")
            m = integral(phi, 0, 1)
            for i in range(1, 8):
                x = i/8
                y = (8-i)/9
                hx, hy = 20*x*(1-x)**3, 20*y*(1-y)**3
                flow = phi(x)*hy-hx*phi(2-y)-m*hx*hy
                eta = flow/(1.5*k*(3/4000)*5*(x+y)*(2-x-y)**3/8)
                require(abs(2*x/(x+y)-1+eta) <= 1, "response sample")


def rejected(test, reason):
    try:
        test()
    except AssertionError as err:
        require(str(err) == reason, "unexpected rejection")
        print("PASS negative control -", reason)
    else:
        raise AssertionError("accepted a broken certificate")


if __name__ == "__main__":
    exact()
    print("PASS rational bounds at z <= 1/10000, epsilon = 3/4000")
    jumps()
    print("PASS exact switch-count samples")
    numerical()
    print("PASS floating-point angle, integral and response samples")
    rejected(lambda: exact(nine=False), "peak and positive weights")
    rejected(lambda: exact(eps=F(1, 500)), "concavity")
    rejected(lambda: exact(z=F(1, 5000)), "correction capacity")
    rejected(lambda: jumps(True), "jump orientation")
    print("Supplementary checks only. See proof.md for the analytic argument.")
