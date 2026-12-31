"""Independent consistency tests for PC-4072. Python 3.10+ standard library."""
from cmath import exp as cexp
from fractions import Fraction as Q
from math import cos, cosh, exp, fsum, log, log1p, pi, sin, sinh, sqrt


def close(x, y, tol=2e-9):
    if not abs(x - y) <= tol:
        raise AssertionError((x, y, tol))


def integrate(f, a, b, n):
    if n % 2:
        raise ValueError(n)
    h = (b - a) / n
    return h / 3 * (f(a) + f(b) + fsum(
        (2 + 2 * (i % 2)) * f(a + i * h) for i in range(1, n)))


def static_spectrum(t):
    # Coefficient of z^3 in the quotient of two ideal Fermi products.
    # Insert one scattering-center level and divide by one free level.
    p = [1., 0., 0., 0.]
    for j in range(1 + int(23 / t)):
        a, b = exp(-t * (2*j + 0.5)), exp(-t * (2*j + 1.5))
        prev = p[:]
        for k in (1, 2, 3):
            p[k] += prev[k-1] * a - p[k-1] * b
    return p[3]


def radial_terms(X, count, wrong_sign=False):
    # Static l=0 kernel, EC (14)-(17), four reflected terms.
    h = X / count
    def entries(i, j):
        ans = []
        for e in (1, -1):
            for f in (1, -1):
                a, b = exp(e*(i+0.5)*h), exp(f*(j+0.5)*h)
                r = 1 if wrong_sign else e*f
                c = 2*h/pi * r * (a*b)**1.5 / ((1+a*a)*(1+b*b))**0.25
                ans.append((c/(1+a*a+b*b), 0.5*log((1+a*a)/(1+b*b))))
        return ans
    return [[entries(i, j) for j in range(i+1)] for i in range(count)]


def density(terms, S):
    # Differentiate the Cholesky recurrence for the Nystrom determinant.
    L, dL = [], []
    value = 0.
    for i, row in enumerate(terms):
        v, w = [], []
        for j, entry in enumerate(row):
            x, y = complex(i == j), 0j
            for amp, phase in entry:
                u = amp * cexp(1j*S*phase)
                x += u
                y += 1j*phase*u
            c, d = (v, w) if i == j else (L[j], dL[j])
            for k in range(j):
                z = c[k].conjugate()
                x -= v[k]*z
                y -= w[k]*z + v[k]*d[k].conjugate()
            if i == j:
                close(x.imag, 0.)
                close(y.imag, 0.)
                diag = sqrt(x.real)
                value += y.real / x.real
                v.append(diag)
                w.append(y.real/(2*diag))
            else:
                v.append(x/c[j])
                w.append((y-v[-1]*d[j])/c[j])
        L.append(v)
        dL.append(w)
    return value


def static_integral(X, count, limit, steps):
    terms = radial_terms(X, count)
    g = [density(terms, j*limit/steps) for j in range(steps+1)]
    def result(t):
        z = [a*(sin(t*j*limit/steps)/sinh(t) if t else j*limit/steps)
             for j, a in enumerate(g)]
        return (z[0]+z[-1]+fsum(z[i]*(2+2*(i % 2)) for i in range(1, steps))
                ) * limit / (steps*6*pi)
    return [result(t) for t in (0., 0.5, 1.25, 3.)]


def check_static():
    target = [1/16] + [static_spectrum(t) for t in (0.5, 1.25, 3.)]
    print("Static impurity 3+1, t = 0, 0.5, 1.25, 3")
    print("  levels / limit  " + " ".join(f"{x:.9f}" for x in target))
    for opts, tol in [((6, 24, 12, 72), 8e-6), ((8, 48, 18, 144), 4e-8)]:
        values = static_integral(*opts)
        print(f"  X,N,Smax,M={opts}  " + " ".join(f"{x:.9f}" for x in values))
        for a, b in zip(values, target):
            close(a, b, tol)
    wrong = density(radial_terms(6, 24, True), 1.)
    right = density(radial_terms(6, 24), 1.)
    if not wrong < 0 < right:
        raise AssertionError("reflection-sign mutant escaped")
    print(f"  rejected reversed reflection at S=1 ({wrong:.7f} vs {right:.7f})")


def test_lattices():
    # Real roots |2j+a| vs |2j+b|. The sine integral uses instead
    # the elementary determinant ratio of cosh(pi*S)-cos(pi*a) factors.
    for a, b in [(0.25, 0.8), (0., 1.), (0.7, 0.7), (0.9, 0.2)]:
        A, B = cos(pi*a), cos(pi*b)
        def weighted(s):
            if not s:
                return 2.*((a == 0) - (b == 0))
            u = 2*sinh(pi*s/2)**2
            return pi*s*sinh(pi*s)*(A-B)/((u+(1-A))*(u+(1-B)))
        def axis(t):
            def f(s):
                return weighted(s)*(sin(t*s)/s if s else t) if t else weighted(s)
            return integrate(f, 0., 16., 4096)/(2*pi*(sinh(t) if t else 1))
        def heat(v):
            u = exp(v)
            k = int(8/sqrt(u))+3
            return exp(-v/2)*fsum(exp(-u*(2*j+a)**2)-exp(-u*(2*j+b)**2)
                                  for j in range(-k, k+1))
        # For u > exp(8) the modes in this test with nonzero exponent
        # have negligible weight. Keep the zero-mode tail analytically.
        integral = (integrate(heat, -5., 8., 1600)
                    + 2*((a == 0)-(b == 0))*exp(-4))/(4*sqrt(pi))
        close(integral, axis(0.))
        for t in [0.04, 0.45, 1.7, 5.]:
            real = fsum(exp(-t*abs(2*j+a))-exp(-t*abs(2*j+b))
                        for j in range(-800, 801))/(2*sinh(t))
            close(real, axis(t))
        print(f"  shifts {a:.2f},{b:.2f}  heat={integral:.8f}  S moment={axis(0.):.8f}")
        if a == 0:
            missing = fsum(exp(-abs(2*j+a))*(j != 0)-exp(-abs(2*j+b))
                           for j in range(-64, 65))/(2*sinh(1.))
            if abs(axis(1.) - missing) < 0.1:
                raise AssertionError("threshold deletion escaped")
            print(f"  rejected deleted threshold mode, gap={axis(1.)-missing:.8f}")
    # Deliberately perturb an even meromorphic ratio without moving its divisor.
    error = integrate(lambda s: -2*s*s*exp(-s*s), 0., 12., 2048)/(2*pi)
    close(error, -1/(4*sqrt(pi)))
    if abs(error) < 0.1:
        raise AssertionError("normalization mutant escaped")
    print(f"  rejected divisor-preserving multiplier, shift={error:.8f}")
    # On the imaginary axis take the logarithm from its real values.
    # Integration by parts measures the branch and discrete changes
    # without reusing the analytic derivative in (13).
    a, b = 0.25, 1.75
    def log_test(theta, branch):
        x, y = sin(theta), cos(theta)
        if y < 1e-7:
            return (a*a-b*b)*(0.5 if branch else 1)
        delta = (a*a-b*b)*y*y/(x*x+b*b*y*y)
        if branch:
            delta /= sqrt(1+delta)+1
        return log1p(delta)/(y*y)
    shift, cut = [-integrate(lambda x: log_test(x, t), 0., pi/2, 4096)/(2*pi)
                  for t in (False, True)]
    close(shift, (b-a)/2)
    close(cut, (b-a)/4)
    print(f"  discrete factor={shift:.6f}  square-root cut={cut:.6f}")


def packet_tests():
    # Finite ideal states with two bosons and two fermions. Enumerate
    # occupations exactly, then compute log Xi in the truncated ring.
    modes = [(1, 1, Q(1, 2)), (1, 1, Q(1, 3)),
             (2, 1, Q(1, 5)), (1, 0, Q(2, 3))]
    def multiply(x, y):
        z = {}
        for (p, q), a in x.items():
            for (r, s), b in y.items():
                if p+r <= 8 and q+s <= 6:
                    key = (p+r, q+s)
                    z[key] = z.get(key, 0)+a*b
        return z
    unit = {(0, 0): Q(1)}
    xi = unit
    for p, q, w in modes:
        xi = multiply(xi, {(p*k, q*k): w**k for k in range(
            2 if (p+q) % 2 else 9)})
    del xi[0, 0]
    power = unit
    coeff = {}
    for k in range(1, 15):
        power = multiply(power, xi)
        for n, v in power.items():
            coeff[n] = coeff.get(n, 0) + (-1)**(k-1)*v/k
    cycles = {}
    for p, q, w in modes:
        for k in range(1, 9):
            key = (p*k, q*k)
            cycles[key] = cycles.get(key, 0) + (-1)**((p+q)*(k-1))*w**k/k
    for p in range(9):
        for q in range(7):
            if coeff.get((p, q), 0) != cycles.get((p, q), 0):
                raise AssertionError((p, q))
    if coeff[4, 2] >= 0 or coeff[2, 2] <= 0 or coeff[3, 2]:
        raise AssertionError("exchange or disconnected terms")
    print("  exact occupation expansion through (8,6) agrees with graded cycles")
    print(f"  [4,2]={coeff[4,2]}  [2,2]={coeff[2,2]}  rejected bosonic trimer")


def D(t):
    return (2*sinh(t/2))**(-3)


def scale_tests():
    # Integral of the Neumann minus Dirichlet flat kernels on the half line.
    for t in (0., 0.02, 0.5, 2.):
        flat = integrate(lambda r: exp(-r*r)*exp(-(cosh(t)-1)*r*r/2),
                         0., 12., 2048)/sqrt(pi)
        close(flat, 1/(2*cosh(t/2)))
        if t:
            pair = fsum(exp(-t*(2*j+0.5))-exp(-t*(2*j+1.5))
                        for j in range(1+int(23/t)))
            close(flat, pair)
        # Tracing a swap selects identical one-pair states. Sum the
        # center shells with their actual degeneracies, and the two
        # relative ladders, at double time.
        if t:
            count = 2 + int(25/t)
            cm = fsum((n+1)*(n+2)*exp(-2*t*(n+1.5))/2 for n in range(count))
            internal = fsum(exp(-2*t*(2*n+0.5))-exp(-2*t*(2*n+1.5))
                            for n in range(count))
            exchange = cm*internal/(2*D(t))
            close(exchange, 1/(32*cosh(t)*cosh(t/2)**3))
        else:
            exchange = flat/16
            close(exchange, 1/32)
        print(f"  t={t:.2f}  flat pair={flat:.8f}  pair exchange={exchange:.8f}")
    for p, q, up, down, ref, beta in [
        (3, 1, 4.5, 1., 2.3, 0.67), (2, 2, 1., 1., 1., 1.),
        (2, 5, 0.7, 3., 1.9, 1.35)]:
        masses = [up]*p + [down]*q
        # Independent Gaussian center integral in physical position units.
        eta = 0.6
        length = sqrt(2*pi*beta/ref)
        h = sqrt(beta/sum(masses))
        z = integrate(lambda r: exp(-fsum(m*eta**2*beta*r*r/2 for m in masses)),
                      -22*h/beta, 22*h/beta, 2048)
        factor = length**3 / (z*eta*beta)**3
        close(factor, ((p*up+q*down)/ref)**1.5)
    print("  Gaussian center normalization passed for three mass and order choices")


if __name__ == "__main__":
    print("Local consistency checks only. No official checker.")
    print("Mass scaling, flat heat and exchange")
    scale_tests()
    print("Occupation tests")
    packet_tests()
    print("Synthetic infinite spectra including a threshold and cancellation")
    test_lattices()
    check_static()
    print("PASS")
