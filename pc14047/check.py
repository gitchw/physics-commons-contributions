"""Finite consistency tests for the proof. Standard library only."""

from fractions import Fraction as Q
from math import cosh, fsum, log, pi, sin, sinh, sqrt, tan


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def sign(k):
    return (k > 0) - (k < 0)


def modes():
    # At output k take the two differentiated input coefficients to be
    # c and -c, the invariant recurrence. Divide XH by i*c.
    factor = lambda k: sign(k + 1) - sign(k - 1)
    for k in range(-101, 102, 2):
        require(factor(k) == int(abs(k) == 1), "angular commutator")
    require(factor(0) == 2, "odd input could contribute to mode zero")
    require(-factor(1) != 1, "reversed sign should fail")
    # The odd imaginary part of the principal value integrand has a
    # removable singularity. Integrate on shifted equally spaced nodes.
    n = 256
    angles = [2*pi*(j + 0.5)/n for j in range(n)]
    for k in range(-23, 24):
        coeff = -fsum(sin(k*t)/tan(t/2) for t in angles)/n
        require(abs(coeff + sign(k)) < 1e-11, "circle kernel")
    print("PASS 102 odd output modes and 47 kernel multipliers")
    print("PASS negative controls for dropped parity and reversed Hilbert sign")


def variance():
    # Independent integration-by-parts check with D(t)=1-sech(t).
    # D'(t)/sinh(t)=sech(t)^2. Its triangular integral is log(cosh T).
    for T in (0.125, 1.0, 4.0, 9.0):
        n = 8192

        def integrand(t, first_term=True):
            if t == 0:
                return 0.5
            # Stable form for D(t).
            D = 2*sinh(t/2)**2/cosh(t)
            b = cosh(t)/sinh(t)**2
            w = (1-t/T)*b
            if first_term:
                w += 1/(T*sinh(t))
            require(0 <= w <= 2*b, "positive dominated weight")
            return D*w

        def simpson(first):
            return T/(3*n)*fsum((1 if j in (0, n) else 2 if j % 2 == 0 else 4)
                                * integrand(j*T/n, first) for j in range(n+1))

        exact = log(cosh(T))/T
        require(abs(simpson(True)-exact) < 1e-11, "finite-time kernel")
        require(abs(simpson(False)-exact) > 1e-4, "lost boundary weight")
    print("PASS four variance integrals within 1e-11 of the closed form")
    print("PASS negative control omitting the first weight in (3)")


def geometry():
    # Minkowski hyperboloid variation by initial angle. At theta use
    # cos(theta)=3/5, sin(theta)=4/5. Use rational exp(t).
    inner = lambda u, v: -u[0]*v[0] + u[1]*v[1] + u[2]*v[2]
    for i in range(2, 22):
        e = Q(i)
        c, s = (e + 1/e)/2, (e - 1/e)/2
        x = (c, 3*s/5, 4*s/5)
        v = (s, 3*c/5, 4*c/5)
        angular = (0, -4*s/5, 3*s/5)
        require(inner(x, x) == -1 and inner(v, v) == 1, "unit speed")
        require(inner(x, angular) == inner(v, angular) == 0, "normal")
        require(inner(angular, angular) == s*s != c*c, "Jacobi factor")

    count = 0
    for i in range(-4, 5):
        for j in (-3, -2, -1, 1, 2, 3):
            for k in range(-4, 5):
                a, b, x = Q(i, 12), Q(j, 2), Q(k, 16)
                y = a + b*x
                r = 1 - x*x - y*y
                num = r*(1+b*b)+(x+b*y)**2
                require(r > 0 and num == 1+b*b-a*a, "Klein metric")
                require(x == -a/b+y/b, "inverse chart")
                require((1+1/(b*b)-(a/b)**2)*b*b == num, "length weight")
                count += 1
    print("PASS 20 exact normal variations and", count, "rational Klein cases")
    print("PASS negative control replacing sinh by cosh")


def exponents():
    for d in (2, 4, 100, 1000000):
        s = Q(1, 2)-Q(1, d)
        delta = Q(1, 2*d)
        alpha = 2*(1-delta)
        require(1+2*s-alpha == -Q(1, d), "subcritical decay")
        require(2-alpha > 0, "endpoint fails")
        require(1+2*s-2*(1-2*delta) == 0, "borderline is not summable")
    print("PASS four strict exponents and endpoint/equality rejections")


def scope():
    # Flat torus with invariant horizontal velocities and smooth nonuniform
    # density r(y) = 1 + cos(2*pi*y)/2. Its two nonconstant Fourier
    # coefficients are at (0,+1) and (0,-1), transverse to the flow.
    modes = {(0, 0): Q(1), (0, 1): Q(1, 4), (0, -1): Q(1, 4)}
    require(sum(abs(v) for k, v in modes.items() if k != (0, 0)) < 1,
            "strictly positive density")
    for velocity in ((1, 0), (-1, 0)):
        require(all(k*velocity[0] + l*velocity[1] == 0 for k, l in modes),
                "flat transport invariance")
    require(modes[0, 1] != 0, "flat counterexample must be nonuniform")
    print("PASS flat torus negative control with smooth nonuniform base")

    # Toy spectral coefficients supported at k=j, eigenvalues k^2.
    def energy(N, j):
        return fsum(sqrt(1+k*k)*(k == j) for k in range(1, N+1))

    for j in (11, 20, 100):
        require(energy(10, j) == 0 and energy(j, j) > j,
                "a fixed cutoff misses moving energy")
    print("PASS negative control for interchanging the two cutoffs")


if __name__ == "__main__":
    modes()
    variance()
    geometry()
    exponents()
    scope()
    print("Finite consistency checks only. No official checker or proof formalization.")
