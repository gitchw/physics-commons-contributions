"""Local arithmetic and independent diagnostic tests. Standard library only."""
from fractions import Fraction as F
from math import cos, sin, pi, sqrt, hypot, gcd, factorial, fsum
from cmath import exp


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def powers():
    # Pure lambda powers. Build the norms from amplitudes and support areas.
    L, N, t, d, ratio = 13, 28, -41, -3, 6
    eps = L - N
    alpha = F(d, 2)
    r = t + alpha - N
    R = r + 2 * L
    H1 = alpha - r
    target = d * ratio
    rate = max(alpha - t - eps + R, 2 * alpha + L)
    primitive = max(t + eps + rate + N, t + L + d + L, t + d + 2*L)
    tests = {
        "covariance": (2*(H1/ratio - L), d),
        "radius/spacing": (R + N, 0),
        "source": (rate, d + L),
        "mismatch stress": (rate - N, target),
        "cutoff tensor": (d + 2*(R+N), target),
        "quadratic projection": (d + R + N, target),
        "sampling and ramps": (d + eps, target),
        "linear interaction": (alpha + max(R+L, R+N), target),
        "corrector": (primitive, target),
        "corrector derivative L2": (t + max(d+3*L, rate+2*N), H1)
    }
    for name, (value, bound) in tests.items():
        require(value <= bound, name)
        print(f"power {name}: {value} <= {bound}")
    require(2/sqrt(6) < 1 < sqrt(6), "subpower absorption")
    require(t+rate+N > target, "negative test for crude primitive")
    print(f"REJECT crude primitive: {t+rate+N} > {target}")
    end = F(94, 93)
    for p in [F(1), F(6501, 6500), F(101, 100), end-F(1, 10**6),
              end, end+F(1, 10**6), F(3, 2)]:
        # The dipole vorticity has amplitude sqrt(D)/r^2 on area O(r^2).
        core = alpha - 2*r + 2*r/p
        aux = t + max(rate+3*N-F(2*N, 1)/p, d+4*L-F(2*L, 1)/p)
        accepted = max(core, aux) < 0
        require(accepted == (p < end), "summability condition")
        require((core == 0) == (p == end), "boundary")
        print("DECAY" if accepted else "REJECT decay", p, "core", core, "Q", aux)
    require(F(1, 1)/F(3, 2) + F(1, 2)/F(3, 2) == 1, "transport endpoint")


def bessel(x, derivative=False):
    return fsum(((-1)**k * (x/2)**(2*k+1) /
                 (factorial(k)*factorial(k+1))) *
                ((2*k+1)/x if derivative else 1) for k in range(22))


lo, hi = 3., 4.
for _ in range(55):
    mid = (lo+hi)/2
    if bessel(mid) > 0:
        lo = mid
    else:
        hi = mid
b = (lo+hi)/2
c = 2/(b*bessel(b, True))


def profile(x, y, r):
    # h = 1. Return plane velocity, cutoff field and adjusted pressure.
    radius = hypot(x, y)
    z = radius/r
    if z <= 1:
        f, df = z-c*bessel(b*z), 1-c*b*bessel(b*z, True)
    else:
        f, df = 1/z, -1/z**2
    co, si = x/radius, y/radius
    vx = (df*si**2 + f/z*co**2)/r
    vy = (f/z-df)*co*si/r
    u = min(1., max(0., radius-1))
    chi = u**3*(10-15*u+6*u*u)
    dchi = 30*u*u*(1-u)**2
    gx = chi*(co*co-si*si)/radius**2 - co*co*dchi/radius
    gy = chi*(2*co*si)/radius**2 - co*si*dchi/radius
    pressure = vx/r - (vx*vx+vy*vy)/2 - gx
    if z <= 1:
        pressure -= (b*(f-z)*si/r)**2/2
    return (vx, vy), (vx-r*gx, vy-r*gy), pressure


def dipole():
    ub = sum(F((-1)**k * 2**(2*k+1), factorial(k)*factorial(k+1))
             for k in range(7))
    require(ub < 0 and abs(bessel(b)) < 1e-13, "series and root")
    # Flux differences across a small square, including the traveling term.
    r, step = .19, 2e-6
    def balance(x, y, direction):
        def flux(X, Y, i, j):
            v, w, p = profile(X, Y, r)
            T = w[i]*w[j]-v[i]*v[j]
            return w[i]*w[j] - (direction*w[i]/r if j == 0 else 0) + (
                p if i == j else 0) - T
        def residual(i):
            return sum((flux(x+dx, y+dy, i, j)-flux(x-dx, y-dy, i, j)) /
                       (2*step) for j, (dx, dy) in enumerate([(step,0),(0,step)]))
        return hypot(residual(0), residual(1))
    for x, y in [(.07,.08),(-.10,.12),(.36,-.31),(1.1,.73),(2.3,.25)]:
        require(balance(x, y, 1) < 2e-5, "traveling balance")
    require(balance(.07,.08,-1) > 1, "wrong direction went undetected")
    print("PASS finite differences in core, exterior, cutoff and tail")
    print("REJECT reversed travel direction")
    # Integrate W in the interior, independently of the boundary formula.
    def mass(r):
        total = [0., 0.]
        for a, d in [(0., r),(r, 1.),(1., 2.)]:
            n = 400
            for k in range(n+1):
                rho = a + k*(d-a)/n
                if rho == 0:
                    continue
                weight = (1 if k in (0,n) else 4 if k % 2 else 2)*(d-a)/(3*n)
                for j in range(8):
                    angle = 2*pi*(j+.13)/8
                    w = profile(rho*cos(angle), rho*sin(angle), r)[1]
                    for i in range(2):
                        total[i] += weight*rho*w[i]*2*pi/8
        return total
    for r in (.04, .19, .249):
        x, y = mass(r)
        require(hypot(x/r-2*pi, y/r) < 1e-7, "impulse")
        delta = .0001
        derivative = (mass(r+delta)[0]-mass(r-delta)[0])/(2*delta)
        require(abs(derivative-2*pi) < 1e-6, "radius derivative")
        require(abs(x/r-1) > 1, "unit impulse went undetected")
    print("PASS area quadrature for impulse and radius derivative at 3 radii")
    print("REJECT unit impulse without rescaling")


def orbit():
    for n in [7, 8, 15, 16]:
        for a, b in [(n,1),(-1,n),(n-1,n+1),(n+1,1-n)]:
            div = gcd(a,b)
            x, y = a//div, b//div
            # Integrate Fourier modes over the actual transverse segment.
            for i,j in [(1,0),(0,1),(-y,x),(3*y,-3*x)]:
                if i*x+j*y:
                    val = sum(exp(2j*pi*(i*x+j*y)*k/257) for k in range(257))/257
                else:
                    val = sum(exp(2j*pi*(-i*y+j*x)*(k/37-.5)/(x*x+y*y))
                              for k in range(37))/37
                require(abs(val)<1e-11, "orbit kernel")
    print("PASS segment and orbit modes for odd and even direction parameters")
    # Direct time-domain RK4 with nonconstant radius. Phase counts laps.
    # The observable is 1+0.6*cos. Its orbit mean weighted by a is 2+0.3*amp.
    for amp in [0., .8, 1.7]:
        A, T, tau, length = 2., .215, 1., sqrt(65.)
        eta = sqrt(tau*A/(2*pi*T))
        def rate(z):
            r = T*eta*(2+amp*cos(2*pi*z))/(length*A)
            return eta/(r*length)
        def advance(z, dt):
            k1 = rate(z)
            k2 = rate(z+dt*k1/2)
            k3 = rate(z+dt*k2/2)
            k4 = rate(z+dt*k3)
            return z+dt*(k1+2*k2+2*k3+k4)/6
        z, weight, steps = 0., 0., 4096
        for _ in range(steps):
            z = advance(z, T/(2*steps))
            weight += (1+.6*cos(2*pi*z))*2*pi*eta**2*T/(tau*steps)
            z = advance(z, T/(2*steps))
        require(abs(z-1)<1e-9 and abs(weight-(2+.3*amp))<1e-9, "ODE")
        if amp:
            require(abs(weight-2)>.1, "uniform sampling went undetected")
    print("PASS one lap and occupation for constant and two variable radii")
    print("REJECT unweighted occupation at variable radius")


def time_source():
    # One nonzero Fourier mode with k.m=1, before the common bump factor.
    # Integrate the full slot. Include both ramp derivatives and varying r.
    length, ramp, slot = sqrt(65.), .026, .25
    T = slot-2*ramp
    amp = sqrt(2/(2*pi*T))

    def components(t, z):
        a = min(t, slot-t)
        if a >= ramp:
            u, du = amp, 0.
        else:
            u = amp*sin(pi*a/(2*ramp))**2
            du = amp*pi/(2*ramp)*sin(pi*a/ramp)*(1 if t < slot/2 else -1)
        r = T*amp/(2*length)*(2+1.3*cos(2*pi*z))
        dz = u/(length*r)
        dr = -T*amp/(2*length)*1.3*2*pi*sin(2*pi*z)*dz
        phase = exp(-2j*pi*z)
        return (dz, 2*pi*(du*r + u*dr)*phase,
                2j*pi/length*2*pi*u*u*phase, 2*pi*du*r*phase)

    state = [.214, 0j, 0j, 0j]
    for start, duration in [(0.,ramp), (ramp,T), (slot-ramp,ramp)]:
        n = 1024
        dt = duration/n
        for j in range(n):
            t = start + j*dt
            z = state[0]
            k = components(t, z)
            l = components(t+dt/2, z+dt*k[0]/2)
            m = components(t+dt/2, z+dt*l[0]/2)
            o = components(t+dt, z+dt*m[0])
            for i in range(4):
                state[i] += dt*(k[i]+2*l[i]+2*m[i]+o[i])/6
    _, source, stress, frozen = state
    require(abs(source-stress)<1e-8, "source versus divergence")
    require(min(abs(source+stress),abs(frozen-stress))>.01, "slot mutations")
    print("PASS source versus divergence with both ramps and varying radius")
    print("REJECT opposite divergence sign and missing radius derivative")


def witness():
    # Check the scalar obstruction for sample endpoint shears.
    for d in (0., .001, .13):
        def shear(x):
            return d*sin(2*pi*x)
        h = 1e-6
        avg = 0.
        for j in range(100):
            x = j/100
            w = (shear(x+h)-shear(x-h))/(2*h)
            require(abs(w)<1, "cutoff range")
            avg += w*w/100
        require(abs(avg-2*pi*pi*d*d)<1e-9, "scalar integral")
        require((avg > 0) == (d > 0), "degenerate endpoint")
    print("PASS compact-test values on two sample shears")
    print("REJECT zero final shear as a witness")


if __name__ == "__main__":
    powers()
    dipole()
    orbit()
    time_source()
    witness()
    print("PASS local diagnostics only. No PDE proof or official verdict by code.")
