"""Offline checks of formulas in proof.md, not a resonance solver. Python 3.10+."""
from cmath import exp
from fractions import Fraction as F
from functools import lru_cache
from math import cos, pi, sin, sqrt


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1, abs(b))


# Test (5)-(6) on a periodic comb restricted to positive time. A compact
# cardinal spline and a tent replace the smooth kernels only in this test.
step, w = 0.25, 4*pi
shift = step/3


def quadrature():
    """12-point Gauss-Legendre rule from the Legendre recurrence."""
    for j in range(1, 13):
        x = cos(pi*(j - 0.25)/12.5)
        for _ in range(12):
            p, q = 1., x
            for k in range(2, 13):
                p, q = q, ((2*k-1)*x*q - (k-1)*p)/k
            deriv = 12*(p-x*q)/(1-x*x)
            x -= q/deriv
        yield x, 2/((1-x*x)*deriv**2)


rule = list(quadrature())


def integrate(func, cuts):
    points = sorted(set(cuts))
    return sum((b-a)/2 * sum(c*func((a+b+(b-a)*x)/2) for x, c in rule)
               for a, b in zip(points, points[1:]))


def spline(n, t, order):
    # q_n is a convolution of n uniform densities on [1-step/2,1+step/2].
    z = (t-n)/step + n/2

    @lru_cache(None)
    def basis(k, j, r):
        u = z-j
        if u < 0 or u >= k:
            return 0.
        if r:
            return basis(k-1, j, r-1) - basis(k-1, j+1, r-1)
        if k == 1:
            return 1.
        return (u*basis(k-1, j, 0) + (k-u)*basis(k-1, j+1, 0))/(k-1)

    return basis(n, 0, order)/step**(1+order)


def sinc(x):
    return sin(x)/x if x else 1.


def comb(n, m, selected, strength):
    # Atoms at shift + j*step, j >= 0, with weights 1 + strength*(-1)^j.
    # The support in these trials is far enough right for periodic extension.
    grid = [n+(k-n/2)*step for k in range(n+1)]
    left, right = grid[0], grid[-1]
    atoms = [(shift+j*step, 1+strength*(-1)**j)
             for j in range(int((right+1)/step)+1)
             if left-1/m <= shift+j*step <= right+1/m]
    cuts = grid + [t+v/m for t, _ in atoms for v in (-1, 0, 1)
                   if left < t+v/m < right]

    def raw(t):
        signal = sum(a*max(0, 1-m*abs(t-x)) for x, a in atoms)
        # P(z) = 1 + (z/w)^2 kills both adjacent shifted poles.
        test = spline(n, t, 0) + spline(n, t, 2)/w**2
        return m*signal*test*exp(-1j*selected*w*t)

    direct = integrate(raw, cuts)
    # Independently sum the Fourier coefficients of the two translated combs.
    def mode(j):
        a = (strength if j % 2 else 1)/step
        r = j-selected
        return (a*exp(-1j*j*w*shift)*sinc(j*w/(2*m))**2
                * (1-r*r) * sinc(r*w*step/2)**n * exp(1j*r*w*n))

    spectral = sum(mode(j) for j in range(-300, 301))
    check(close(direct, spectral, 3e-9), 'comb by two representations')
    check(not close(direct/m, spectral, 1e-3), 'dropped m must fail')
    if selected:
        check(not close(direct, mode(selected).conjugate(), .01), 'wrong phase')
    return abs(direct-mode(selected))


def kernels():
    for sel, strength in [(0, 0), (0, 2), (1, 2)]:
        for n in (6, 10, 12):
            err = comb(n, 17+n, sel, strength)
            # The mask kills r=+/-1 and sinc kills even nonzero r.
            # Each side has coefficients <= 8*r^2*(2/(pi*r))^n.
            bound = 16*(2/pi)**n*(3.**(2-n) + 3.**(3-n)/(n-3))
            check(err <= bound+1e-10, 'analytic residue tail')
            if sel == 0 and strength == 2 and n == 10:
                check(err > 1e-5, 'regression for the initial arbitrary tolerance')
    for n in (6, 10):
        grid = [n+(j-n/2)*step for j in range(n+1)]
        check(close(integrate(lambda t: spline(n, t, 0), grid), 1), 'mass')
        check(spline(n, 0, 0) == 0 and spline(n, n, 0) <= 1/step, 'support/max')
    # A signed bump signal is piecewise linear, so its maximum in modulus
    # occurs at an endpoint or knot. Exercise the support argument and the
    # reverse triangle step with both a surviving atom and total cancellation.
    for atoms in [[(2., 2), (2.03, -1), (2.5, 1)], [(2., 2), (2., -2)]]:
        m = 10
        cuts = sorted({x+j/m for x, _ in atoms for j in (-1, 0, 1)})
        def signal(t):
            return sum(wt*max(0, 1-m*abs(t-x)) for x, wt in atoms)
        peak = max(abs(signal(t)) for t in cuts)
        mass = abs(integrate(lambda t: m*signal(t)*(t-1), cuts))
        check(mass <= 2*len(atoms)*(max(cuts)-1)*peak+1e-10, 'support bound')
        check((mass > 0) == (len(atoms) == 3), 'nonzero residue required')
        for remainder in (peak/4, peak):
            observed = abs(peak-remainder)
            check(observed >= peak-remainder, 'reverse triangle inequality')
            if peak:
                check((observed >= peak/2) == (remainder <= peak/2), 'loss')
    # Zeros of the polynomial and an exactly cancelled signed pair.
    check(all(abs(1+(z/w)**2) < 1e-14 for z in (1j*w, -1j*w)), 'pole mask')
    check(abs(1-(1j*w/w)**2) > 1, 'wrong mask rejected')
    check(sum((1, -1)) == 0 < sum(map(abs, (1, -1))), 'opposite signs')
    # Union of the possible signal intervals bounds their combined support.
    for centers in ([0, 0], [0, .1, .5], [0, .2, .4]):
        cuts = sorted({x+v for x in centers for v in (-.1, .1)})
        length = sum(b-a for a, b in zip(cuts, cuts[1:])
                     if any(abs((a+b)/2-x) < .1 for x in centers))
        check(length <= .2*len(centers)+1e-12, 'support cover')
    print('PASS  9 comb integrals vs Fourier series, mass, support and cancellation')
    print('PASS  negative controls for missing m, reversed phase and wrong pole mask')


def dot(a, b):
    return (a.conjugate()*b).real


def unit(z):
    return z/abs(z)


def perimeter(scale, moving):
    # Center-to-center initialization, then enforce the law of reflection.
    centers = [0j, 8+0j, 2+7j]
    radii = [.8, .9, 1.1*scale]
    if not moving:
        centers, radii = centers[:2], radii[:2]
    x = centers.copy()
    for _ in range(60):
        directions = [unit(unit(x[i-1]-z)+unit(x[(i+1) % len(x)]-z))
                      for i, z in enumerate(x)]
        x = [c+r*u for c, r, u in zip(centers, radii, directions)]
    return sum(abs(z-x[i-1]) for i, z in enumerate(x)), x


def shoot(y, tangent, laps, k1, k2, length):
    # Actual line-circle intersections and vector reflections. At zero
    # curvature the corresponding obstacle is replaced by a flat mirror.
    x = (sqrt(1-(y*k1)**2)-1)/k1 if k1 else 0.
    p, v = complex(x, y), unit(complex(1, tangent))
    for _ in range(laps):
        for sign, k, face in [(1, k2, length), (-1, k1, 0)]:
            if k:
                center = face+sign/k
                d = center-p
                t = dot(v, d)-sqrt(1/k**2-dot(1j*v, d)**2)
                p += t*v
                normal = unit(p-center)
            else:
                p += (face-p.real)/v.real*v
                normal = complex(-sign)
            v -= 2*dot(v, normal)*normal
    return p.imag, v.imag/v.real


def geometry():
    h = 1e-5
    for moving in (False, True):
        _, x = perimeter(1, moving)
        diff = (perimeter(1+h, moving)[0]-perimeter(1-h, moving)[0])/(2*h)
        expected = 0 if not moving else dot(
            unit(x[2]-x[1])+unit(x[2]-x[0]), x[2]-(2+7j))
        check(close(diff, expected, 2e-8), 'length derivative')
        check(diff < -1 if moving else diff == 0, 'motion sign')
    for k1, k2, f in [(0, 0, 1.), (0, .25, 1.), (.3, .5, 1.2)]:
        tr = 2+4*f*(k1+k2)+4*f*f*k1*k2
        eig = (tr+sqrt(tr*tr-4))/2
        for j in (1, 2, 3):
            def column(dy, dt):
                h = 1e-8
                p = shoot(h*dy, h*dt, j, k1, k2, f)
                q = shoot(-h*dy, -h*dt, j, k1, k2, f)
                return [(a-b)/(2*h) for a, b in zip(p, q)]
            a, c = column(1, 0)
            b, d = column(0, 1)
            check(close(a*d-b*c, 1, 2e-6), 'return determinant')
            check(close(a+d, eig**j+eig**(-j), 2e-7), 'return trace')
            den = sqrt(abs((1-a)*(1-d)-b*c))
            if eig == 1:
                check(den == 0, 'flat pair must be singular')
            else:
                check(close(2*f/den, 2*f/(eig**(j/2)-eig**(-j/2)), 2e-7),
                      'primitive weight')
                if j > 1:
                    check(not close(2*f*j/den, 2*f/(eig**(j/2)-eig**(-j/2))),
                          'repeated period in numerator must fail')
    # Cover with exp(H*T)=2^j and lengths 4^(-j), threshold q=1/2.
    for q, decays in [(0.25, False), (0.5, False), (1, True)]:
        cost = [2**j*(4**(-j))**q for j in range(1, 10)]
        check((cost[-1] < cost[0]) == decays, 'cover threshold')
    print('PASS  moving and fixed words, 9 optical returns, cover threshold')
    print('PASS  flat mirrors are singular, repeated-period numerator rejected')


def spectral():
    # Integrate on raw t intervals, compare with the tent transform at
    # complex frequencies. This checks scaling, decay and the zero limit.
    for mu, m in [(0j, 1), (7+2j, 4), (-7+2j, 4), (4j, 2)]:
        ell = 2
        value = integrate(lambda t: exp(1j*mu*t)*max(0, 1-m*abs(t-ell)),
                          [ell-1/m, ell, ell+1/m])
        z = 1j*mu/m
        factor = (exp(z)+exp(-z)-2)/z**2 if z else 1
        check(close(value, exp(1j*mu*ell)*factor/m, 1e-12), 'trace scaling')
        check(abs(value) <= exp(-mu.imag*(ell-1/m)).real/m+1e-12, 'depth')
    C, K = 2, 12
    # Mock poles, including a double pole in the count, an endpoint,
    # one zero depth, an excluded low frequency and two sorts of tails.
    positive = [5-2j, 5-2j, 12-.3j, 7+0j, .5-.1j, 13-1j, 11-3j]
    count = [k for k in positive if 1 <= k.real <= K and -C <= k.imag < 0]
    images = [mu for k in positive for mu in (k.conjugate(), -k)
              if 0 < mu.imag <= min(C, abs(mu.real)/2) and 1 <= abs(mu.real) <= K]
    back = [z.conjugate() if z.real > 0 else -z for z in images]
    check(len(count) == 3 and len(back) == 2*len(count), 'sheet factors')
    check(all(back.count(z) == 2*count.count(z) for z in count), 'multiplicities')
    check(len(set(count)) != len(count), 'distinct counting rejected')
    # A step function made of blocks of unit increments. It has large
    # subsequences and bounded unit-window counts but huge relative gaps.
    R, total = 16, 0
    for _ in range(4):
        total += R
        check(total**4 > (2*R)**3, 'subsequence')
        check(total**2 < R**3-1, 'large gap')
        R = R**3
    print('PASS  raw time integrals, wedge symmetry, multiplicities and both endpoints')
    print('PASS  distinct counting rejected, sparse blocks defeat all-cutoff inference')


def balances():
    # Powers of K in each raw contribution, divided by the target
    # exp(-BT). Negative exponents mean that the comparison is strict.
    a, B, A, b, d = F(1, 100), F(11, 10), 1, 1, F(1, 2)

    def powers(beta=5, C=4, D=8, lam=F(19, 20), M=64, g=0, p=F(7, 10)):
        T = F(lam, beta)
        target = -B*T
        return (A*(1+a)*T-lam-target, -lam-target,
                lam-D*(1-a)*T-target, (1+d)*lam-lam-C*(1-a)*T-target,
                2-lam-M*(1-lam)-target, p-lam-g*(1-a)*T-target)

    for g in (0, F(1, 4)):
        check(max(powers(g=g)) < 0, 'ordinary scaling')
        # Take K = exp(n) on a geometric grid.
        # Check rounding directly on scaled integer powers of that base.
        for n in range(100, 301):
            log_m = F(19*n, 20)
            t = log_m//5
            check(0 <= log_m-5*t < 5, 'rounding')
            check(log_m-(B-g*(1-a))*t > F(7*n, 10), 'finite cutoff')
    for kwargs, index in [({'beta': 2}, 0), ({'D': 6}, 2), ({'C': 3}, 3),
                          ({'lam': 1}, 4), ({'M': 4}, 4), ({'p': F(4, 5)}, 5)]:
        check(powers(**kwargs)[index] >= 0, 'failure expected')
    check(powers(C=(B+5*d)/(1-a))[3] == 0, 'strict endpoint')
    # Eliminate beta directly by testing all candidates on a rational grid.
    for gap in (0, F(1, 4)):
        for dim in (F(1, 5), F(1, 2), F(4, 5)):
            for depth in (4, 7):
                threshold = 1-dim*(b-gap)/(depth-b)
                for power, exists in [(threshold-F(1, 50), True),
                                      (threshold, False), (threshold+F(1, 50), False)]:
                    witness = any(A+b < z and b+dim*z < depth and
                                  (1-power)*z > b-gap
                                  for z in (F(i, 50) for i in range(1, 1501)))
                    check(witness == exists, 'elimination')
    print('PASS  exact exponents, 402 rounded cutoffs, 36 elimination trials')
    print('PASS  6 adverse parameter choices and equality at the depth threshold')


if __name__ == '__main__':
    kernels()
    geometry()
    spectral()
    balances()
    print('PASS  finite checks only, no physical spectrum or proof certification')
