"""Finite independent diagnostics for PC-4291. Python standard library only."""

from cmath import exp
from fractions import Fraction as F
from math import atan2, cos, hypot, pi, sin, sqrt


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def near(a, b, tolerance=2e-9):
    check(abs(a - b) <= tolerance, (a, b, tolerance))


def e(x):
    return exp(2j * pi * x)


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


def unit(t):
    return cos(t), sin(t)


def mv(a, x):
    return dot(a[:2], x), dot(a[2:], x)


def inv(a):
    p, q, r, s = a
    d = p * s - q * r
    return s / d, -q / d, -r / d, p / d


def angle(v):
    return atan2(v[1], v[0])


def angles(n):
    return [2 * pi * (j + 0.25) / n for j in range(n)]


def mean(items):
    items = list(items)
    return sum(items) / len(items)


identity = (1, 0, 0, 1)
shear = (1.5, 0.75, 0, 2 / 3)
matrices = (identity, shear)
wave = (2, -1)
grid = [(i / 7, j / 7) for i in range(7) for j in range(7)]


def observable(x, a):
    return cos(a) + (1 + 0.4 * sin(a)) * cos(2 * pi * dot(wave, x))


def checks_projection():
    for a in (0.0, 0.49, pi / 2):
        near(mean(observable(p, a) for p in grid), cos(a))
    near(mean(cos(a) for a in angles(64)), 0)
    near(mean(cos(a) ** 2 for a in angles(64)), 0.5)
    # The vertical unit direction preserves x. Its invariants are larger.
    for p in grid:
        near(e(p[0] + 0.75 * unit(pi / 2)[0]), e(p[0]))
    check(abs(e(0.75 * unit(0.49)[0]) - 1) > 0.2, "ordinary motion")
    check(abs(mean(observable(p, 0) for p in grid)) > 0.9, "global mean mutation")
    print("PASS projection and exceptional direction | reject global centering")


def z_of(a, T, t):
    # Read the quadratic form from three actual lengths by polarization.
    u, v, w = [hypot(*mv(a, x)) ** 2 for x in ((1, 0), (0, 1), (1, 1))]
    return tuple(x * (T / t) ** 2 / 2 for x in (u - v, w - u - v, u + v))


def phi(z, theta, lam):
    return lam / sqrt(dot(z, (*unit(2 * theta), 1)))


def checks_metric():
    for a in matrices:
        for th in (0.0, 0.74, pi / 2, 2.2):
            p = mv(a, unit(th))
            r = hypot(*p)
            eps = 1e-5
            lo = mv(a, unit(th - eps))
            hi = mv(a, unit(th + eps))
            derivative = atan2(lo[0] * hi[1] - lo[1] * hi[0], dot(lo, hi)) / (2 * eps)
            near(derivative, 1 / r ** 2, 2e-8)
            for T, t in ((4, 4), (4, 5.375), (4, 8)):
                z = z_of(a, T, t)
                u, v, w = z
                norm = sqrt(w * w - u * u - v * v)
                # Recover the metric on vectors outside the polarization data.
                for x in ((-1, 0), (0.21, -0.37)):
                    near(dot(x, mv((w + u, v, v, w - u), x)) / norm, hypot(*mv(a, x)) ** 2)
                velocity = mv(inv(a), unit(angle(p)))
                for q, q0 in zip(velocity, unit(th)):
                    near(q * t, t * q0 / r)
                near(t * dot(wave, velocity), T * phi(z, th, dot(wave, unit(th))))
    print("PASS metric, angular derivative, physical time, inverse projection | endpoints + interior")


def direct_correlation(a, t):
    # Uniform NEW angles. Transport on the parallelogram torus by actual unit vectors.
    def by_angle(alpha):
        shift = mv(inv(a), unit(alpha))
        total = 0
        for p in grid:
            q = tuple((x + t * d) % 1 for x, d in zip(p, shift))
            total += observable(p, alpha) * (observable(q, alpha) - cos(alpha))
        return total / len(grid)
    return mean(by_angle(alpha) for alpha in angles(512))


def spectral_correlation(a, t, use_jacobian=True, use_speed=True):
    # OLD angles. Only the two nonconstant Fourier coefficients enter.
    def by_angle(theta):
        v = unit(theta)
        u = mv(a, v)
        r = hypot(*u)
        c = (1 + 0.4 * sin(angle(u))) / 2
        s = t / r if use_speed else t
        return c * c * (e(s * dot(wave, v)) + e(-s * dot(wave, v))) / (
            r * r if use_jacobian else 1
        )
    return mean(by_angle(theta) for theta in angles(2048))


def checks_spectral():
    for a in matrices:
        for t in (0, 0.37, 2.125, 5.5):
            near(direct_correlation(a, t), spectral_correlation(a, t))
    ref = direct_correlation(shear, 0.37)
    check(abs(ref - spectral_correlation(shear, 0.37, False)) > 1e-3, "missing Jacobian")
    check(abs(ref - spectral_correlation(shear, 0.37, True, False)) > 1e-3, "wrong time")
    # Nonzero constant frequency and the zero atom, with ordinary angular marginal.
    for freq in (0, 1.25):
        for t in (0, 1.37, 25):
            near(abs(mean(e(t * phi((0, 0, 1), th, freq)) for th in angles(64))), 1)
    print("PASS direct torus grid vs spectral integral (8 cases) | reject missing Jacobian and wrong speed")
    print("PASS common-frequency and zero-atom obstructions (abstract measures)")


def gradient(z, th, lam):
    step = 1e-5
    out = []
    for j in range(3):
        delta = [step * (j == k) for k in range(3)]
        up = [x + v for x, v in zip(z, delta)]
        down = [x - v for x, v in zip(z, delta)]
        out.append((phi(up, th, lam) - phi(down, th, lam)) / (2 * step))
    return out


def checks_gradient():
    for z in (z_of(identity, 1, 1), z_of(shear, 2, 2.25)):
        for th in (0, 0.37, 0.68):
            for lam in (-1.7, 0, 2):
                g = gradient(z, th, lam)
                u = mv((z[2] + z[0], z[1], z[1], z[2] - z[0]), unit(th))
                for actual, v in zip(g, (*unit(2 * th), 1)):
                    near(actual, -lam * v / (2 * dot(unit(th), u) ** 1.5), 2e-8)
                near(hypot(*g[:2]), abs(g[2]), 2e-8)
                if lam:
                    recovered = angle([v / g[2] for v in g[:2]]) / 2
                    near(th, recovered, 2e-8)
                    near(-2 * g[2] * dot(unit(th), u) ** 1.5, lam, 2e-8)
                for a, b in zip(g, gradient(z, th + pi, lam)):
                    near(a, b, 2e-8)
        check(hypot(*gradient(z, 0.2, 0)) == hypot(*gradient(z, 0.7, 0)) == 0, "zero collision")
        check(hypot(*(a-b for a, b in zip(gradient(z, 0.2, -1), gradient(z, 0.7, -1)))) > 0.1,
              "ordinary separation")
    print("PASS finite-difference cone gradient and inverse | detect antipodal and zero collisions")


def sinc(x):
    return sin(pi * x) / (pi * x) if x else 1


def checks_moments():
    # On a single angle fiber let u = z.w and measure ds = |d(u^-1/2)|.
    # Numerically integrate in u. Compare the entire even moment with the
    # Fourier sum over independent tuples, integrated exactly on s in [1,2].
    from itertools import product
    n = 8192
    du = 0.75 / n
    for freqs in ((1.0,), (0.25, 1.0, 1.625)):
        for T in (1, 3.5):
            for k in (1, 3):
                def integrand(u):
                    return abs(mean(e(T * v / sqrt(u)) for v in freqs)) ** (2*k) / (2*u**1.5)
                integral = sum((1 if i in (0, n) else 4 if i % 2 else 2)
                               * integrand(0.25 + i*du) for i in range(n + 1)) * du / 3
                sums = [sum(p) for p in product(freqs, repeat=k)]
                exact = mean(e(1.5 * T * (p-q)) * sinc(T * (p-q)) for p in sums for q in sums)
                near(integral, exact)
    # Product windows at two radii. Compare angular graph mass with area mass.
    for r in (F(1, 8), F(1, 16)):
        pts = [F(2*j+1, 128) for j in range(64)]
        count = sum(abs(x-F(1, 2)) < r for x in pts)
        near(F(count, 64), 2*r)
        near(F(count*count, 64*64), 4*r*r)
    print("PASS second and sixth moments vs exact tuple integrals | graph and area window masses")


def checks_localization():
    # e(T phi(z)) depends only on z.w. Parameterize a box by u=z.w and
    # two transverse coordinates, and evaluate a product Fourier coefficient.
    for th in (0.0, 0.43):
        a, b = unit(2 * th)
        T, lam = 8, -1.25
        n = 12
        offsets = [(j+0.5)/n - 0.5 for j in range(n)]
        box = [(0.125*x, 0.125*y, 1 + 0.25*u - 0.125*(a*x+b*y))
               for x in offsets for y in offsets for u in offsets]
        for shift in (0, 8):
            xi = (5*a+shift, 5*b, 5)
            direct = mean(e(T*phi(z, th, lam) - dot(xi, z)) for z in box)
            along = mean(e(T*lam/sqrt(1+0.25*u) - 5*(1+0.25*u)) for u in offsets)
            near(direct, along if shift == 0 else 0)
            check(abs(along) > 0.5, "nonzero longitudinal response")
    # Scale and sector-edge bookkeeping via an angular grid.
    for k in (8, 16):
        n = 16*k*k
        count = 0
        for th in angles(n):
            sector = (2*th % (2*pi)) * k / (2*pi)
            if abs(sector - round(sector)) < 1/k:
                count += 1
        check(F(count, n) == F(2, k), "boundary-strip mass")
    print("PASS physical box Fourier coefficients on/off ray | doubled-angle strip mass")


def checks_sampling():
    # Shape and time samples on a grid. Count occupied bins before projection
    # and after forgetting dyadic time. Multiple times can share the same shape.
    for T in (8, 16):
        for m in (1, T):
            projected = set()
            full = set()
            for j in range(m):
                a = (1, j / T, 0, 1)
                for t in (T, 1.5*T, 2*T):
                    z = z_of(a, T, t)
                    u, v, w = z
                    scale = sqrt(w*w-u*u-v*v)
                    projected.add(round(T*v/scale))
                    full.add(tuple(round(x, 10) for x in z))
            check(len(full) == 3*m and projected == set(range(m)), "time projection")
    print("PASS projection of dyadic endpoint/interior samples | repeated and separated shapes")


def checks_powers():
    # Work with actual rational scales. Test the powers before taking small losses.
    for d in (F(1), F(7, 5), F(2)):
        for T in (2**10, 2**20):
            h = F(1, 1 << ((T.bit_length()-1)//2))
            spectral = F(1, 2 ** ((T.bit_length()-1) * d.numerator // d.denominator))
            m2 = spectral * h
            moment = h**4 * m2 * (1 / h)**3
            expected = F(1, T) * spectral
            check(moment == expected and h**6 <= moment, "cone powers")
            check(moment * T**3 == T*T*spectral, "packing exponent")
            check(h**4 * m2 * (1/h)**2 != moment, "missing sector power")
            for b in (F(0), F(1, 10)):
                gain = 2 ** ((T.bit_length()-1)*b.numerator//b.denominator)
                target = (2-d+6*b)*(T.bit_length()-1)
                check(target.denominator == 1 and moment*T**3*gain**6 == 2**target.numerator,
                      "threshold exponent")
    print("PASS exact exponent bookkeeping (d = 1, 7/5, 2) | reject missing sector power")


if __name__ == "__main__":
    checks_projection()
    checks_metric()
    checks_spectral()
    checks_gradient()
    checks_moments()
    checks_localization()
    checks_sampling()
    checks_powers()
    print("Finite diagnostics only. No official checker or numerical proof of a limit.")
