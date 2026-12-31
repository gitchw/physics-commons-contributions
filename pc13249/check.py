"""Finite checks only. Python standard library, no files or network."""
import cmath
from fractions import Fraction as F
from itertools import product
from math import (acosh, asin, atanh, ceil, comb, cos, cosh, exp, factorial,
                  fsum, hypot, log, pi, sin, sinh, sqrt, tanh)


def require(test, name):
    if not test:
        raise AssertionError(name)


def disk(t):
    # Formula (25), evaluated from factorials.
    return fsum((-t*t/4)**a / (factorial(a)*factorial(a+1)) for a in range(60))


def area_mean(fn, n=512):
    # Slice the ordinary unit disk by horizontal chords at y=sin(theta).
    return 2*fsum(cos(t)**2*fn(sin(t)) for t in
                  (pi*((i+.5)/n-.5) for i in range(n)))/n


def disk_checks():
    t0 = 3.8317059702075125
    values = [0., .125, 1., 2.5, t0, 5., 6.8, 8., 10.]
    for t in values:
        require(abs(area_mean(lambda y: cos(t*y))-disk(t)) < 3e-12, "disk series")
    require(abs(disk(t0)) < 1e-14 and disk(5) < -.1, "zero and sign")
    # Gaussian smoothing in physical space vs multiplication in Fourier space.
    # Normalized 1D marginal of a planar Gaussian, variance 1/L^2.
    for t, L in [(0., 2.), (2., 3.), (5., 5.)]:
        n = 160
        g = [((i+.5)*16/n - 8) for i in range(n)]
        w = [exp(-x*x/2) * 16/n/sqrt(2*pi) for x in g]
        def convolved(y):
            return fsum(v*cos(t*(y+x/L)) for x, v in zip(g, w))
        require(abs(area_mean(convolved, 128)-disk(t)*exp(-.5*(t/L)**2)) < 2e-13,
                "convolution")
    print("PASS disk: 9 chord quadratures, 3 convolution checks, zero and sign")


def flat_checks():
    # Flat 2-pi torus with probability area. Two equal-length wavevectors
    # (N,l),(N,-l). Center is encoded by its transverse phase.
    N = 4096
    for ell in [0, 32, 512, 1280]:
        lam = N*N + ell*ell
        eps = .125
        r = lam**(-.5+eps)
        require(abs(r*sqrt(lam) - lam**eps) < 1e-12, "frequency convention")
        t = 2*ell*r
        # Finite analogues R=.25,L=8 put the nonzero mode on both plateaus.
        require(not ell or (2*ell*.25 >= 2 and t < 8), "mask")
        def intensity(phase):
            if not ell:
                return 1.
            return abs((cmath.exp(1j*phase)+cmath.exp(-1j*phase))/sqrt(2))**2
        angles = [2*pi*i/128 for i in range(128)]
        # Real auxiliary basis element sqrt(2) cos(2 phase).
        c = fsum(intensity(z)*sqrt(2)*cos(2*z) for z in angles)/len(angles)
        raw, filtered = [], []
        for z in angles:
            raw.append(area_mean(lambda y: intensity(z+ell*r*y), 64)-1)
            filtered.append(disk(t)*c*sqrt(2)*cos(2*z))
        require(max(abs(a-b) for a,b in zip(raw, filtered)) < 1e-12, "triple sum")
        q = 2*ceil(log(1/r))
        avg = fsum(x**q for x in raw)/len(raw)
        ref = 0. if not ell else disk(t)**q*comb(q,q//2)/2**q
        require(abs(avg-ref) < 1e-12, "even scalar")
        if ell == 1280:
            require(abs(raw[0]-abs(disk(t))) > .2, "unsigned mask must fail")
            require(abs(raw[0]-disk(2*ell*sqrt(lam)**(-.5+eps))) > .05,
                    "wrong eigenvalue convention must fail")
    # |N^{-1} sum_{l=0}^{N-1} exp(i*l*x)|^2 has sup 1 and small L2.
    for n in (1, 8, 128):
        vals = [abs(sum(cmath.exp(2j*pi*l*i/(4*n)) for l in range(n))/n)**2
                for i in range(4*n)]
        rms = sqrt(fsum(x*x for x in vals)/len(vals))
        require(abs(rms*rms-(2*n*n+1)/(3*n**3)) < 1e-12, "narrow peak")
        if n == 128:
            require(max(vals) == 1 and rms < .08, "fixed norm obstruction")
    print("PASS flat controls: 512 ball averages, 4 even moments, 3 peak tests")
    print("REJECT unsigned multiplier, wrong wavelength convention, fixed L2 as a sup test")


def shell_checks():
    count = 0
    for delta in (0., .0025, .04, .20):
        a,b = 1-delta, 1+delta
        for impact in (0., a*.8, a, 1., b, 1.3):
            # Direct indicator along the line, without chord geometry.
            n = 40000
            estimate = (4/n)*sum(a <= hypot(impact, 4*(i+.5)/n-2) <= b for i in range(n))
            chord = 2*(sqrt(max(0,b*b-impact**2))-sqrt(max(0,a*a-impact**2)))
            require(abs(chord-estimate) <= 4*4/n, "line length")
            require(chord <= 4*sqrt(delta)+1e-12, "shell bound")
            if impact == a and delta > 0:
                require(abs(chord-4*sqrt(delta)) < 1e-12, "tangent")
                require(chord > 4*delta, "linear width must fail")
            count += 1
    print(f"PASS shell: {count} lines including zero width, tangencies and misses")
    print("REJECT bound 4*delta for a tangent ray")


def polar_checks():
    # Hyperbolic-plane distance to a point in a bin, from the hyperboloid.
    # At the edge of the shadow the ray has closest approach inside the bin.
    for D in (.6, 1.7, 3.):
        for rho in (0., .012, .05):
            def near(angle):
                s = min(D+.1, max(D-.1, atanh(tanh(D)*cos(angle))))
                return acosh(max(1., cosh(D)*cosh(s)-sinh(D)*sinh(s)*cos(angle)))
            lo, hi = 0., pi/2
            if rho:
                for _ in range(60):
                    mid = (lo+hi)/2
                    if near(mid) <= rho:
                        lo = mid
                    else:
                        hi = mid
            require(abs(lo-asin(sinh(rho)/sinh(D))) < 2e-11, "shadow angle")
            require(2*lo*sinh(D-.1) <= 3*rho+1e-12, "shadow length")
    # Numerically solve two Jacobi equations with prescribed curvature
    # coefficients, then compare their Wronskian with a curvature integral.
    for amplitude in (0., .4):
        n, dt = 4000, 2/4000
        y = (0., 1., 0., 1.)
        def rhs(t, y):
            u,v,w,z = y
            return v, u, z, (1+amplitude*tanh(t)**2)*w
        def step(y, k, s):
            return tuple(a+s*b for a,b in zip(y,k))
        integral = 0.
        for i in range(n):
            t = i*dt
            k1 = rhs(t,y)
            k2 = rhs(t+dt/2,step(y,k1,dt/2))
            k3 = rhs(t+dt/2,step(y,k2,dt/2))
            k4 = rhs(t+dt,step(y,k3,dt))
            old = y
            y = tuple(a+dt*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,k1,k2,k3,k4))
            integral += dt*amplitude*(tanh(t)**2*old[0]*old[2]+
                                      tanh(t+dt)**2*y[0]*y[2])/2
        u,v,w,z = y
        require(abs(u-sinh(2)) < 1e-11, "constant curvature")
        require(abs(u*z-v*w-integral) < 1e-6, "Wronskian sign")
        require(v/u-1e-12 <= z/w <= sqrt(1.4)/tanh(2*sqrt(1.4))+1e-12, "Riccati")
        if amplitude:
            require(abs(u*z-v*w+integral) > 1, "reversed sign must fail")
    print("PASS polar geometry: 9 shadow tests, 2 Jacobi and Wronskian tests")
    print("REJECT reversed curvature difference")

def block_checks():
    # Two-state stationary chain. At each tick retain the state with
    # probability beta, otherwise refresh from Bernoulli(rho).
    cases = 0
    for rho,beta in [(F(0),F(1,2)), (F(1,5),F(0)), (F(1,5),F(1,2)),
                     (F(1,5),F(1))]:
        pi0 = [1-rho, rho]
        def path(bits):
            pr = pi0[bits[0]]
            for i,j in zip(bits, bits[1:]):
                pr *= beta*(i == j) + (1-beta)*pi0[j]
            return pr
        paths = [(bits, path(bits)) for bits in product([0,1], repeat=6)]
        require(sum(w for _,w in paths)==1, "normalization")
        for n in (1,2,3,4):
            # Raw moment from path weights vs ordered times, with exact
            # multiplicities including repeats and a return-gap bound.
            raw = sum(w*sum(bits)**n for bits,w in paths)
            series = F(0)
            for times in product(range(6), repeat=n):
                ts = sorted(times)
                prob = rho
                for i,j in zip(ts,ts[1:]):
                    prob *= rho + (1-rho)*beta**(j-i)
                series += prob
            require(raw == series, "ordered gap expansion")
            if beta < 1:
                require(raw <= factorial(n)*6*rho*(6*rho+1/(1-beta))**(n-1),
                        "geometric gap sum")
            # Even blocks [0,1] and [4,5], with the intervening block skipped.
            obs = sum(w*(sum(bits[:2])+sum(bits[4:])-4*rho)**n for bits,w in paths)
            ind = sum(path(a)*path(b)*(sum(a)+sum(b)-4*rho)**n
                      for a,b in product(product([0,1], repeat=2), repeat=2))
            require(abs(obs-ind) <= 2*4**n*beta**3, "coupling across gap")
            if not beta or not rho:
                require(obs == ind, "independence endpoint")
            if n == 2 and rho and beta:
                require(obs-ind == 2*rho*(1-rho)*beta**3*(1+beta)**2 > 0,
                        "exact block covariance")
            cases += 1
        if rho and beta == 1:
            require(sum(w*(sum(bits)-6*rho)**2 for bits,w in paths)
                    == 36*rho*(1-rho), "no mixing")
    print(f"PASS return model: {cases} exact moment and alternating-block comparisons")
    print("REJECT exact factorization across a finite correlated gap")


def operator_checks():
    # Checks of the finite-dimensional identities used before symbol estimates.
    # A two-dimensional eigenspace is tested after a complex basis rotation.
    basis = [(1/sqrt(2),1j/sqrt(2),0), (1j/sqrt(2),1/sqrt(2),0), (0,0,1)]
    freq = [2.,2.,5.]
    def inner(x,y):
        return sum(complex(a).conjugate()*b for a,b in zip(x,y))
    def mv(A,x):
        return [sum(a*b for a,b in zip(row,x)) for row in A]
    for s in (0.,1.):
        A = [[s,1j*s,2*s],[-1j*s,2*s,0],[2*s,0,-s]]
        hs = sum(abs(a)**2 for row in A for a in row)
        require(abs(sum(inner(mv(A,u),mv(A,u)) for u in basis)-hs)<1e-12, "HS")
        for t in (0., .37):
            U = [cmath.exp(1j*t*k) for k in freq]
            At = [[U[i]*A[i][j]*U[j].conjugate() for j in range(3)] for i in range(3)]
            deriv = [[1j*(freq[i]-freq[j])*At[i][j] for j in range(3)] for i in range(3)]
            for u in basis:
                require(abs(inner(u,mv(At,u))-inner(u,mv(A,u))) < 1e-12, "invariance")
                require(abs(inner(u,mv(deriv,u))) < 1e-12, "commutator")
            if t and s:
                v = [1/sqrt(2),0,1/sqrt(2)]
                require(abs(inner(v,mv(deriv,v))) > .1, "off shell")
    print("PASS finite operators: 12 expectations, 2 Hilbert-Schmidt checks")
    print("REJECT commutator cancellation for a superposition of different energies")


def scaling_checks():
    # T is the log of wavenumber. Evaluate very small ratios in log space.
    for l in (5., 10., 30.):
        T = exp(l)
        R = l*log(l)/T
        require(abs(T*R/l-log(l))<1e-12, "block parameter")
        for eps in (0., .01, .125, .49, .5):
            log_r = (-.5+eps)*(2*T)
            if eps == 0:
                require(log_r == -T, "wavelength boundary")
            elif eps == .5:
                require(log_r == 0, "no shrinkage")
            else:
                require(log_r > -T and log_r < 0, "mesoscopic")
                q = 2*ceil(-log_r)
                require(2*(log(2*l)-log_r)/q <= 1+log(2*l)/(-log_r)+1e-10,
                        "moment interpolation")
                if l >= 10:
                    require(l+log_r < 0 and log(2*l)-log_r < T,
                            "short classical time and sublinear spectral cutoff")
        if l >= 10:
            require((1/T)*T/l < 1, "excluded log endpoint")
    # Bad sets moving with the center: one bad cell per row but no good row.
    for cells in (1,11,128):
        rows = [[int(i==j) for j in range(cells)] for i in range(cells)]
        require(all(max(row)==1 for row in rows) and
                max(map(sum, zip(*rows))) == 1, "moving centers")
    print("PASS scales: 15 radius cases, 3 moving-center arrays")
    print("REJECT endpoint substitution and swapping density with center supremum")


def radius_checks():
    # Exact double counting on a discrete circle with nonconstant
    # weights. Test a uniform input, then a single moving atom mixed in.
    n = 127
    mass = [F(5+i%7) for i in range(n)]
    total = sum(mass)
    mass = [x/total for x in mass]
    def inside(a,b,r):
        return min((a-b)%n,(b-a)%n) <= r
    trials = 0
    for alpha in (F(0),F(1,10)):
        nu = [(1-alpha)*x+alpha*(i==17) for i,x in enumerate(mass)]
        for s,d in ((0,0),(0,5),(1,1),(2,11),(3,23)):
            averaged = [sum(nu[i] for i in range(n) if inside(i,y,s))
                        for y in range(n)]
            small = [sum(mass[i] for i in range(n) if inside(i,y,s))
                     for y in range(n)]
            for center in (0,17,125):
                raw = sum(nu[i] for i in range(n) if inside(i,center,d))
                bounds = []
                for radius in (d-s,d+s):
                    outer = [y for y in range(n) if inside(y,center,radius)]
                    lhs = sum(averaged[y]*mass[y] for y in outer)
                    rhs = sum(nu[i]*sum(mass[y] for y in outer if inside(i,y,s))
                              for i in range(n))
                    require(lhs == rhs, "change integration order")
                    bounds.append(lhs)
                require(bounds[0]/max(small) <= raw <= bounds[1]/min(small),
                        "radius sandwich")
                if alpha == 0:
                    require(raw == sum(mass[i] for i in range(n) if inside(i,center,d)),
                            "normalized area")
                trials += 1
    for e0,e1 in ((.01,.05),(.01,.01),(.05,.01)):
        lam = 10**12
        ratio = (lam**(-.5+e0))/(lam**(-.5+e1))
        require((ratio < 1) == (e0 < e1), "direction of transfer")
    print(f"PASS Fubini: {trials} weighted balls and 3 scale-order cases")
    print("REJECT using a coarser radius as a finer averaging scale")


if __name__ == "__main__":
    polar_checks()
    block_checks()
    operator_checks()
    shell_checks()
    disk_checks()
    flat_checks()
    scaling_checks()
    radius_checks()
    print("PASS finite checks only. No official checker or verification of limiting theorems.")
