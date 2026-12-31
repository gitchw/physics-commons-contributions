"""Small independent checks for proof.md. Standard library, no file access."""
from fractions import Fraction as Q
from math import pi, cos
from cmath import exp


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def mul(s, x):
    return tuple(s * a for a in x)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def derivative(f, x, j):
    # Exact for polynomials of degree at most four, using independent samples.
    def at(k):
        return f(add(x, (0, k) if j else (k, 0)))
    return (at(-2) - 8*at(-1) + 8*at(1) - at(2)) * Q(1, 12)


def div(f, x):
    return sum(derivative(lambda z: f(z)[j], x, j) for j in range(2))


def fluxes():
    # Arbitrary harmonic quadratic potentials. The pressure is manufactured
    # by (4). These tests concern bulk identities only, with no surface.
    wrong_sign = wrong_momentum = wrong_shift = 0
    total = 0
    for a, b in [(Q(1, 3), 2), (-2, Q(2, 5)), (0, 0)]:
        def linear(z):
            x, y = z
            return a*x + b*y, b*x - a*y

        v = (Q(4, 7), -3)
        gravity = (Q(5, 4), 7)
        shift = (Q(-2, 3), 1)

        def u(z):
            return add(linear(z), v)

        def w(z):
            return add(mul(2, z), u(z))

        def energy(z):
            return Q(1, 2)*dot(u(z), u(z))

        def pressure(z):
            phi = Q(1, 2)*dot(z, linear(z)) + dot(v, z)
            return 3*phi - 2*dot(z, u(z)) - energy(z) - dot(gravity, z)

        for k in range(-3, 4):
            z = Q(k, 5), Q(1-k, 7)
            total += 1
            require(div(w, z) == 4 and div(u, z) == 0, "dilation")
            for j in (0, 1):
                unit = (1-j, j)
                stress = div(lambda t: add(mul(u(t)[j], w(t)),
                                            mul(pressure(t), unit)), z)
                require(stress == 5*u(z)[j] - gravity[j], "momentum")
                wrong_momentum += stress != 4*u(z)[j] - gravity[j]
                moment = div(lambda t: mul(t[j], w(t)), z)
                require(moment == 6*z[j] + u(z)[j], "first moment")
                wrong_sign += moment != 6*z[j] - u(z)[j]
            rate = div(lambda t: add(mul(energy(t), w(t)),
                                     mul(pressure(t), u(t))), z)
            require(rate == 6*energy(z) - dot(gravity, u(z)), "energy")
            y = add(z, mul(-1, shift))
            vel = add(u(z), mul(2, shift))
            drift = add(mul(2, y), vel)
            require(drift == w(z), "frame drift")
            acc = add(linear(drift), mul(-1, vel))
            grad = tuple(derivative(pressure, z, j) for j in range(2))
            effective = mul(-1, add(acc, grad))
            require(effective == add(gravity, mul(2, shift)), "frame force")
            wrong_shift += effective != add(gravity, mul(-2, shift))
    require(min(wrong_sign, wrong_momentum, wrong_shift) > 0, "bulk mutations")
    print("PASS  exact polynomial bulk identities and translations,", total, "points")
    print("REJECT  wrong first-moment sign, momentum coefficient and frame shift")


def decay():
    p = Q(1, 2)
    record = [str(p)]
    for q in [1, Q(1, 2), 0, Q(-1, 2), -1, Q(-5, 4)]:
        require(q >= p + Q(1, 2), "trace power")
        require(abs(q) < Q(3, 2) if p == -2 else abs(q) <= 1, "barrier")
        p = q - 1
        record.append(str(p))
    strip = 1 + p
    # dyadic exponents including the cutoff derivative for the fluxes
    errors = (strip + 2 - 1, strip + Q(3, 2) - 1,
              2 + p, 2 + q - 1)
    require(max(errors) == Q(-1, 4), "cutoff")
    require(not (abs(Q(-3, 2)) < Q(3, 2)), "endpoint")
    require(2 + (-2) >= 0, "insufficient decay")
    print("PASS  side RMS powers", " -> ".join(record), "and worst flux power -1/4")
    print("REJECT  endpoint harmonic barrier and premature p = -2 moment cutoff")


def geometry():
    # Exact signed moments of unit-width columns on a comparison graph
    # L = -|x|. They are synthetic discrepancies, not water waves.
    def moments(columns):
        area = horizontal = vertical = 0
        for center, height in columns:
            require(abs(center) >= 1, "column crosses kink")
            area += height
            horizontal += center*height
            vertical += -abs(center)*height + Q(1, 2)*height**2
        return area, horizontal, vertical

    base = [(1, 1), (2, -2), (3, 1)]
    require(moments(base) == (0, 0, 3), "vertical moment is independent")
    require(moments([(-1, 1), (1, -1)]) == (0, -2, 1), "one transition")
    require(moments([(-1, -1), (1, -1)])[0] < 0, "one-sided")
    balanced = [(-4, 1), (-3, -1), (3, -1), (4, 1)]
    require(moments(balanced) == (0, 0, 0), "balanced columns")
    print("PASS  synthetic balanced columns can pass all three moment tests")
    print("REJECT  one-sided defect, one transition, and zero area/x-moment with wrong y-moment")


def corner():
    # Orient the bisector vertically, choose effective gravity 1.
    # The exact cone is singular at the vertex at every time.
    c = 2j / 3
    count = 0
    tol = 2e-11
    for sign in (-1, 1):
        for r in [0.125, 1, 7, 31]:
            zeta = r*exp(sign*1j*pi/3)
            z = -1j*zeta
            derivative_z = 1.5j*c*zeta**0.5
            u = derivative_z.conjugate()
            w = 2*z + u
            require(abs((w/z).imag) < tol, "tangent")
            require(abs(abs(u)**2/2 + z.imag) < tol, "Bernoulli")
            require(abs((c*zeta**1.5).imag) < tol, "real trace")
            require(abs(abs(u)**2/2 - z.imag) > tol, "flipped gravity")
            count += 1
    for j in range(1, 32):
        theta = -pi/3 + 2*pi*j/96
        require((c*exp(1.5j*theta)).imag > 0, "image orientation")
        w = exp(1j*theta)
        require((w/(1+w*w)).real >= 0.5 - tol, "arc barrier")
    for alpha in [pi/3, pi/2, 3*pi/4]:
        require(abs((c*exp(0.75j*alpha)).imag) > tol, "wrong opening")
    # A critical mode is zero on both sides yet grows like r^nu.
    require(abs((exp(1j*pi/3)**1.5).real) < tol and 4**1.5 > 4,
            "critical harmonic example")
    print("PASS  floating-point Stokes wedge,", count, "ray points, plus orientation and arc samples")
    print("REJECT  wrong gravity sign, three other openings and weakening little-oh at critical growth")


def moving_wedge():
    # Exact, persistently singular Stokes sector rotated and translated.
    # Test in the original positive-gravity frame, independent of fluxes().
    angle = 0.19
    rot = exp(1j*angle)
    g = 1.8j
    effective = rot*1j
    vertex = (effective-g)/2
    frame_errors = []
    for j in range(-6, 7):
        theta = pi*j/18
        for radius in (0.7, 1.3, 4.0):
            # zeta = i * (X-vertex) / rot, Phi0 = 2i/3 zeta^(3/2).
            zeta = radius*exp(1j*theta)
            y = -1j*rot*zeta
            x = y + vertex
            u0 = (-zeta**0.5 / rot).conjugate()
            u = u0 - 2*vertex
            w = u + 2*x
            du = (-0.5j*zeta**(-0.5) * w / rot**2).conjugate()
            gradp = -0.5*y/radius - effective
            require(abs(du - u + gradp + g) < 1e-11, "original frame momentum")
            if abs(j) == 6:
                require(abs((w/y).imag) < 1e-11, "moving wedge kinematics")
                require(abs(radius*(cos(theta)-0.5)) < 1e-11, "surface pressure")
                frame_errors.append(abs(((u0 + 2*x)/y).imag))
    require(max(frame_errors) > 0.1, "untranslated velocity mutation")
    print("PASS  39 samples of a tilted translated sector with positive gravity")
    print("REJECT  missing velocity translation. The sector itself already has a corner.")


if __name__ == "__main__":
    fluxes()
    decay()
    geometry()
    corner()
    moving_wedge()
    print("PASS  auxiliary checks only. No Euler existence or analytic proof is certified.")
