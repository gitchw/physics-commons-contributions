"""Finite diagnostics for the inverse-cube estimate. Python 3 standard library.
No file, network, or random inputs. No claim of a verified PDE solution.
"""
from itertools import product
from cmath import cos as ccos, exp as cexp
from math import atan, atanh, copysign, cosh, isclose, pi, sin, cos, sqrt, tanh


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def wave(k, b):
    # Flat harmonic extension in the strip with a Neumann bed.
    return copysign(sqrt((1.0 + b*k*k)*k*tanh(k)), k)


def sig(k, b):
    return 1.0 if k == 0 else wave(k, b)/tanh(k)


def K(k):
    return -1j*tanh(k)


def flat_trace():
    # Sample actual holomorphic test fields F(z) = cos(k(z+i))/cosh(k).
    # Top z = a + i*t*cos(l*a). Arc length differs at second order.
    # Compare the variation g' - K f' with the symbol at k+l and k-l.
    n = 128
    for k, l, m in product((1, 4, 9), (2, 3), (1, 2)):
        def trace(t, out):
            fg = 0j
            for j in range(n):
                a = 2*pi*j/n
                y = t*cos(l*a)
                theta = atan(-t*l*sin(l*a))
                z = a + 1j*y
                field = cexp(1j*m*theta)*ccos(k*(z+1j))/cosh(k)
                fg += (-field.imag - K(out)*field.real)*cexp(-1j*out*a)
            return fg/n
        for out in (k+l, k-l):
            dt = 1.e-5
            numeric = (trace(dt, out)-trace(-dt, out))/(2*dt)
            symbol = -0.25j*(k+m*(out-k))*(1-tanh(k)*tanh(out))
            check(abs(numeric-symbol) < 2.e-7, "strip rotation derivative")
    print("PASS  24 deformed analytic trace derivatives, including sign changes")


def variation(k, l, b, mu, lam, low, gauge):
    # Differentiate the graph system BEFORE taking arc modes. Inputs are an
    # elevation/velocity unit test at l and one normalized real branch at k.
    # Only the k+l coefficient of the cross term is needed.
    L = lambda x: sqrt(1+x*x)
    out = k+l
    yh, vh = mu/(2*L(k)*sig(k, b)), 1/(2*L(k))
    yl, vl = low
    def lin(x, y, v):
        return K(x)*v, -1j*x*(1+b*x*x)*y
    dyh, dvh = lin(k, yh, vh)
    dyl, dvl = lin(l, yl, vl)
    # The quadratic Dirichlet-Neumann and Bernoulli terms in graph variables.
    Y = -1j*out*((yl*vh + yh*vl) + K(out)*(yl*K(k)*vh+yh*K(l)*vl))
    V = 1j*out*((K(k)*vh)*(K(l)*vl)-vh*vl)
    # At second order d = v_a - U*kappa, and theta = eta_a.
    def prod(y, v, Y, V):
        return K(k)*v*(-l*l*Y)+K(l)*V*(-k*k*y)
    def corr(y, v, Y, V):
        arc = -L(out)*prod(y, v, Y, V)/(1j*out)
        off = -l*l*Y*(-tanh(k)/(2*k))*L(k)*(v-lam*sig(k,b)*y)
        return arc + gauge*off
    dc = corr(dyh, dvh, yl, vl)+corr(yh, vh, dyl, dvl)
    rhs = L(out)*(V+lam*sig(out,b)*Y)+dc
    rhs += 1j*lam*wave(out,b)*corr(yh,vh,yl,vl)
    # Add back the leading transport by the low velocity.
    return rhs + 1j*k*vl*(mu == lam)


def gauge_test():
    params = (0.01, 0.196786374625219, 1/3, 2.0)
    cases = 0
    for b, l, mu, lam, low, sign in product(
            params, (-0.5, 0.5), (-1, 1), (-1, 1),
            ((1, 0), (0, 1)), (-1, 1)):
        for power in (10, 14, 18, 22):
            q = variation(sign*2**power, l, b, mu, lam, low, 1)
            check(abs(q) < 10, "graph to corrected arc mode")
            cases += 1
    print("PASS ", cases, "high-low graph-system tests across both real branches")
    for g in (0, -1):
        def run(k):
            return abs(variation(k, 0.5, 1/3, 1, -1, (1, 0), g))
        check(run(2**22) > 30*run(2**10) and run(2**22) > 100,
              "bad gauge must fail")
    print("REJECT  omitted or reversed half-order correction")


def resonances():
    # Direct frequency mismatches, with the tension found by bisection,
    # independent of the explicit equal-input resonance curve.
    for x in (atanh(0.5), 1.2852341733417424, 10., 128.):
        lo, hi = 0., 1.
        def diff(b):
            return wave(2*x,b)-2*wave(x,b)
        check(diff(lo)<0<diff(hi), "resonance bracket")
        for _ in range(60):
            mid = (lo+hi)/2
            if diff(mid) < 0:
                lo = mid
            else:
                hi = mid
        b = (lo+hi)/2
        check(abs(diff(b))<1.e-11, "resonance")
        check(isclose(b*x*x*(3-tanh(x)**2), tanh(x)**2,
                      rel_tol=1.e-11), "curve")
    print("REJECT  division on the whole three-wave set or a b-independent high cutoff")
    for b in (0.01, 0.196786374625219, 1/3, 2.):
        k = 4096.
        for lam, mu in product((-1,1),repeat=2):
            def phase(l):
                return lam*(wave(k,b)+wave(-k-l,b))+mu*wave(l,b)
            check(phase(0.)==0., "low frequency zero")
            check(abs((phase(0.01)-phase(-0.01))/0.02)>0.8*sqrt(b*k),
                  "simple high-low zero")
    print("PASS  16 simple-zero slope samples including b=1/3")


def quartets():
    # A finite enumeration on the limiting geometry, not branch sampling
    # from the proof. Velocity collisions are compared exactly using integers.
    count = exceptional = 0
    for x,y,z in product(range(-6,7),repeat=3):
        t = -x-y-z
        ks = x,y,z,t
        if abs(t)>6 or not any(ks):
            continue
        for signs in product((-1,1),repeat=4):
            count += 1
            vs = [s*abs(k) for s,k in zip(signs,ks)]
            if any(vs[0]!=vs[i] and vs[j]!=vs[h]
                   for i,j,h in ((1,2,3),(2,1,3),(3,1,2))):
                continue
            if abs(sum(s*k*sqrt(abs(k)) for s,k in zip(signs,ks)))>1.e-10:
                continue
            exceptional += 1
            check(len(set(abs(k) for k in ks))==len(set(signs))==1,
                  "uncovered quartet")
    check(exceptional>0, "double collision absent")
    print("PASS ", count, "signed quartets with", exceptional,
          "nontransversal zero-phase cases, all paired")
    # Nontrivial zero phase at high frequency with a transverse pairing.
    b = 0.25
    lo, hi, k = 0., 1., 5000.
    for _ in range(55):
        r = (lo+hi)/2
        if wave((2-r)*k,b)-2*wave(k,b)-wave(r*k,b)>0:
            lo = r
        else:
            hi = r
    r = (lo+hi)/2
    modes = (k,k,-r*k,-(2-r)*k)
    branches = (1,1,-1,1)
    check(abs(sum(s*wave(x,b) for s,x in zip(branches,modes)))<1.e-8,
          "quartic resonance")
    def speed(x):
        return (wave(x+0.01,b)-wave(x-0.01,b))/0.02
    vs = [s*speed(x) for s,x in zip(branches,modes)]
    check(min(abs(vs[0]-vs[2]),abs(vs[1]-vs[3])) > 3,
          "transversality")
    print("REJECT  unrestricted four-wave division, including at high frequencies")


def interaction():
    # Exact integral of the exponential on the half-plane by Abel damping
    # in the difference variable. Use independent dispersion evaluations.
    for p,q,d in ((10.,2.,0.1),(100.,-7.,-0.25),(21.,0.,0.05)):
        b = 1/3
        k, kp, l, lp = p+d, p, q-d, q
        delta = wave(k,b)-wave(kp,b)-wave(l,b)+wave(lp,b)
        vel = (wave(k,b)-wave(kp,b))/(k-kp)+(wave(l,b)-wave(lp,b))/(l-lp)
        value = -1j*delta / ((1.e-10-1j*d)*vel)
        check(abs(value-1)<1.e-7, "interaction sign")
        check(abs(-value-1)>1.9, "reversed half-plane")
    print("PASS  half-plane multiplier on three transverse boxes")
    print("REJECT  reversed interaction sign")


if __name__ == "__main__":
    flat_trace()
    gauge_test()
    resonances()
    quartets()
    interaction()
    print("Finite diagnostics only. The PDE estimate requires mathematical review.")
