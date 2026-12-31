"""Independent consistency checks for PC-91569. Python 3, standard library.
No input files. The numerical tests do not evaluate the exact interacting theory.
"""
from fractions import Fraction as F
from math import asinh, atan, cos, exp, fsum, pi, sin, sinh, sqrt


def require(flag, label):
    if not flag:
        raise ArithmeticError(label)


def gauss(count):
    # Gauss-Legendre nodes on [-1,1], with weights.
    out = []
    for j in range(count):
        x = cos(pi * (j + .75) / (count + .5))
        for _ in range(25):
            p, q = 1., 0.
            for k in range(1, count + 1):
                p, q = ((2*k-1)*x*p - (k-1)*q)/k, p
            dp = count * (x*p - q) / (x*x - 1)
            step = p / dp
            if abs(step) <= 3.e-16:
                break
            x -= step
        else:
            raise ArithmeticError("quadrature root")
        out.append((x, 2 / ((1-x*x)*dp*dp)))
    require(abs(fsum(w for _, w in out)-2) < 2.e-13, "quadrature weights")
    return out


def harmonic(n):
    # pi times the cosine coefficient, by product-to-sum.
    return (1/(F(1, 2)+n) + 1/(F(1, 2)-n))/2


def d1(q):
    # m=1. Closed integral in (17), after u = 2x - 1.
    b = q/2
    if b < .01:
        return (F(1, 6) - q*q/60 + 3*q**4/1120) / (4*pi)
    return ((b*b-1)*atan(b)+b)/(32*pi*b**3)


def breit(q, nodes):
    # A separate loop integration after the frequency integral, spatial
    # momentum k = p + Q/2. Return the coefficient of lambda in T00.
    def radial(t):
        r = (1+t)/(1-t)
        h = 1 + r*r + q*q/4
        b = 1 + r*r - q*q/4

        def integrand(x):
            a = pi*(x+1)/2
            z = q*r*cos(a)
            u, v = sqrt(h+z), sqrt(h-z)
            return q*q*(1 + (r*sin(a))**2)/(u*v*(u*v+b)*(u+v))
        avg = fsum(w*integrand(x) for x, w in nodes)/2
        return r*2/(1-t)**2 * avg/(8*pi)
    return fsum(w*radial(t) for t, w in nodes)


def checks_loop():
    require(harmonic(2) == -F(2, 15), "angular integral")
    require(harmonic(2)*F(1, 4)*F(1, 32) == -F(1, 960), "normalization")
    require(F(1, 32)/15 == F(1, 480), "threshold")
    print("PASS exact: pi*harmonic(2)=-2/15, deficit/lambda=1/480, pi^2*slope/J=-1/960")
    nodes = gauss(112)
    for q in (.25, 2., 6.):
        value = breit(q, nodes)
        param = fsum(w*(1-x*x)/sqrt(1+(1-x*x)*q*q/4)
                     for x, w in nodes)/(32*pi)
        target = q*q*d1(q)/2
        require(abs(param - d1(q)) < 2.e-13, "closed D1")
        require(abs(value - target) <= 2.e-10*target, "independent Breit integral")
        require(abs(value + target) > target, "wrong sign was accepted")
        print(f"PASS loop: q={q:g} Breit={value:.10f} Feynman={target:.10f}")
    require(abs(d1(1.e6)*1.e6 - 1/32) < 1.e-11, "large transfer")
    print("PASS negative control: reversed loop sign rejected")


def bump(t):
    return exp(-1/(1-t*t)) if abs(t) < 1 else 0.


def packet(center, nodes, angles):
    # h is normalized. f(t)=bump(t-0.35) is fixed, real, and not even.
    norm = sqrt(fsum(w*bump(x)**2 for x, w in nodes))
    h = [(x, w*bump(x)/norm) for x, w in nodes]
    f2 = [(x+.35, w*bump(x)**2) for x, w in nodes]
    j = fsum(w*fsum(v*cos(t*x) for x, v in h)**2 for t, w in f2)
    a = [pi*(k+.5)/angles for k in range(angles)]
    ang = [(4*sin(t/2)**2, cos(2*t)/angles) for t in a]
    total, j2, free, bad = [], [], [], []
    for i, (x, wx) in enumerate(h):
        e = center + x
        r = sqrt(e*e-1.)
        for y, wy in h[:i+1]:
            ep = center + y
            rp = sqrt(ep*ep-1.)
            de = x-y
            g = fsum(v*cos(de*t) for t, v in f2)
            weight = wx*wy*g*(1 if x == y else 2)
            j2.append(weight)
            s0 = 4*sinh((asinh(r)-asinh(rp))/2)**2
            z = r*rp
            k1 = fsum(v*(s0+z*b+de*de)*d1(sqrt(s0+z*b))/2 for b, v in ang)
            k0 = fsum(v*(e*ep+1+z*(1-b/2)) for b, v in ang)
            free.append(weight*k0)
            total.append(weight*k1)
            bad.append(-weight*(e+ep)**2*(1-cos(de)))
    require(abs(j-fsum(j2)) < 2.e-13 and j > 0, "time integral")
    require(abs(fsum(free)) < 1.e-12*center**2, "free cancellation")
    return 240*pi*fsum(total)/(j*center), fsum(bad)/(j*center**2)


def checks_packets():
    nodes = gauss(32)
    ratios = []
    for r in (8, 48, 192):
        ratio, bad = packet(r, nodes, 1024)
        ratios.append(ratio)
        print(f"packet R={r:3d}  960*pi^2*A1/(J*R)={ratio:.7f}  bad_diag_test={bad:.6f}")
        require(bad < -.01, "missing Hessian counterexample")
    fine, _ = packet(192, gauss(44), 2048)
    require(abs(fine - ratios[-1]) < 2.e-6, "resolution check")
    require(all(t < 0 for t in ratios) and abs(1+fine) < .002, "negative linear term")
    print("PASS packet: free n=2 cancels, slope near -1, finer grid consistent")
    print("PASS negative control: zero diagonal with unbounded Hessian gives negative R^2 term")


def lorentz_mode(e, length, n):
    # Cosine coefficient of 1/(1+q^2/length^2) at equal energies.
    g = sqrt(1+4*(e*e-1)/(length*length))
    return ((g-1)/(g+1))**n / g


def checks_threshold():
    # Growing angular momentum can see a sign invisible at fixed n >= 2.
    e = 512
    for n, b in ((2, 0), (2*e, 2)):
        val = pi*e*(lorentz_mode(e, 1, n)-lorentz_mode(e, .5, n))
        asym = pi/2*(exp(-b)-.5*exp(-b/2))
        require(abs(val-asym) < .012 and val*asym > 0, "mode test")
        print(f"angular n={n:4d}  pi*k_n/(2E)={val:.6f}  limit={asym:.6f}")
    lam = .1
    eps = exp(-1/lam)
    critical = lam/(240*pi*eps)
    require(critical > 1, "test coupling")
    for length in (1., critical, 2*critical):
        diff = pi*eps*length/2 - lam/480
        values = []
        for e in (512, 2048):
            r = sqrt(e*e-1)
            count = 16384
            a = [pi*(j+.5)/count for j in range(count)]
            d = fsum(cos(2*t)*q*q*d1(q)/2
                     for t in a for q in [2*r*sin(t/2)])/count
            k = 2*e*e*eps*lorentz_mode(e, length, 2)+lam*d
            values.append(k)
        require(abs(pi*values[-1]/(2*2048) - diff) < 6.e-6, "endpoint slope")
        if length == critical:
            require(abs(diff) < 1.e-18 and abs(values[1]-values[0]) < .0001, "endpoint")
        else:
            require(values[-1]*diff > 0, "two sides of threshold")
        print(f"L={length:.6f}  C(0)-d/15={diff:+.8f}  k2(512,2048)=({values[0]:+.6f},{values[1]:+.6f})")
    print("PASS controls: growing mode, subcritical, equality, supercritical")


def mixed00(e, ep, mu, nu, spatial_sq, a, d, b):
    """Scalar implementation of the mixed 00 kernel in Eq. (4)."""
    return ((e+ep)**2*a + spatial_sq*d + (2*(e*e-ep*ep)-mu+nu)*b)/2


def check_projection():
    # Assemble all nine contravariant components independently of mixed00.
    eta = (1, -1, -1)
    indices = range(3)

    def dot(u, v):
        return sum(eta[i]*u[i]*v[i] for i in indices)

    def project(p, pp, d):
        mu, nu = dot(p, p), dot(pp, pp)
        total = [x+y for x, y in zip(p, pp)]
        diff = [x-y for x, y in zip(p, pp)]
        s = -dot(diff, diff)
        a, b = s/(1+s*s), dot(total, diff)/(1+s*s)
        tensor = []
        for i in indices:
            row = []
            for j in indices:
                g = eta[i] if i == j else 0
                row.append((total[i]*total[j]*a
                            + (diff[i]*diff[j] + g*s)*d
                            + (total[i]*diff[j] + diff[i]*total[j]
                               - g*dot(total, diff))*b)/2)
            tensor.append(row)
        for j in indices:
            col = [tensor[i][j] for i in indices]
            require(dot(diff, col) == 0, "tensor divergence")
            require(col == tensor[j], "tensor symmetry")
        ell = sum(v*v for v in diff[1:])
        e, ep = p[0], pp[0]
        right = mixed00(e, ep, mu, nu, ell, a, d, b)
        wrong = ((e+ep)**2*a + ell*d + ((e**2-ep**2)-mu+nu)*b)/2
        require(right == tensor[0][0], "full tensor 00 projection")
        require(wrong != tensor[0][0], "missing-factor mutation escaped")
        return right, wrong

    pair = (tuple(map(F, (3, 2, 2))), tuple(map(F, (2, 0, 0))))
    right, wrong = project(*pair, F(0))
    require((right, wrong) == (F(34, 25), F(151, 100)), "rational projection")
    moving = ((F(5, 4), F(3, 4), F(0)), (F(5, 2), F(0), F(3, 2)))
    for d in (F(0), F(-2, 5)):
        require(project(*moving, d) == project(*moving[::-1], d), "projection interchange")
    print("PASS exact tensor: T00=34/25, missing-factor value 151/100 rejected")
    print("PASS exact tensor: moving unequal masses, both orders, D=0 and D=-2/5")


def check_mixed():
    # Synthetic mass pairs (1,4) and (4,1), equal weights. The extra tree
    # sector with Z=1 contributes zero to all n >= 2 and is omitted.
    size = 32768
    r = 384
    e, ep = r+.375, r-.125

    def kernel(x, y, t, mu, nu):
        p, k = sqrt(x*x-mu), sqrt(y*y-nu)
        ell = (p-k)**2 + 4*p*k*sin(t/2)**2
        s = ell - (x-y)**2
        a, b = s/(1+s*s), (mu-nu)/(1+s*s)
        require(abs(s*b-(mu-nu)*a) < 1.e-13, "conservation")
        return mixed00(x, y, mu, nu, ell, a, 0, b)

    angles = [pi*(j+.5)/size for j in range(size)]
    vals = [(kernel(e, ep, t, 1, 4)+kernel(e, ep, t, 4, 1))/2 for t in angles]
    for t, val in zip(angles[::1000], vals[::1000]):
        swap = (kernel(ep, e, t, 1, 4)+kernel(ep, e, t, 4, 1))/2
        require(abs(swap-val) < 1.e-9, "mass symmetry")
    for n, b in ((2, 0.), (2*r, 2.)):
        val = pi*fsum(v*cos(n*t) for v, t in zip(vals, angles))/(2*r*size)
        x = b/sqrt(2)
        target = pi*exp(-x)*(cos(x)-sin(x))/(2*sqrt(2))
        require(abs(val-target) < .012 and val*target > 0, "mixed masses")
        print(f"mixed n={n:3d}  pi*K_n/(2R)={val:.10f}  limit={target:.10f}")
    print("PASS synthetic mixed masses: conservation, interchange and growing mode")


if __name__ == "__main__":
    print("Local algebra and floating-point consistency checks only. No official verifier.")
    checks_loop()
    checks_packets()
    checks_threshold()
    check_projection()
    check_mixed()
    print("PASS. Exact constructive stress-tensor inputs and the all-state QEI remain unverified.")
