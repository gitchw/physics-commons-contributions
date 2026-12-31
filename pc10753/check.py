"""Reproducible stress tests for PC-10753. Python 3, standard library only."""
import cmath
import math

TURN = 2j * math.pi


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def near(a, b, rel=2e-8):
    require(abs(a - b) <= rel * max(1e-25, abs(a), abs(b)), (a, b))


def integrate(rhs, initial, end=1.0, steps=1024):
    """Classical RK4 in a real path parameter, also for complex states."""
    y = initial
    h = end / steps
    for j in range(steps):
        t = j * h
        a = rhs(t, y)
        b = rhs(t + h / 2, y + h * a / 2)
        c = rhs(t + h / 2, y + h * b / 2)
        d = rhs(t + h, y + h * c)
        y += h * (a + 2 * b + 2 * c + d) / 6
    return y


def travel(lam, x, y, time):
    # Direct integration of the two differential equations along the time chord.
    count = math.ceil(350 * max(1, abs(time), abs(lam * time)))
    return (integrate(lambda t, a: time * a, x, steps=count),
            integrate(lambda t, b: lam * time * b, y, steps=count))


def cross_axis():
    # Nonlinear regular transport from y=1 to x=1.
    def transport(v):
        return v * (1.1 + 0.2j + v / 3)

    for lam, k in [(0.2 + 0.65j, 3), (-0.6 - 0.45j, -2)]:
        v = 0j
        for _ in range(24):
            time = -(cmath.log(1.1 + 0.2j + v / 3) + TURN * k) / (1 + lam)
            v = cmath.exp(time)
        u = transport(v)

        def shoot(start):
            # Correct time to hit y=1, using the ODE for the endpoint slope.
            s = time
            for _ in range(4):
                x, y = travel(lam, 1, start, s)
                s -= (y - 1) / (lam * y)
            near(y, 1)
            return transport(x)

        near(shoot(u), u)
        eps = 1e-4
        measured = (shoot(u * (1 + eps)) - shoot(u * (1 - eps))) / (2 * eps * u)
        predicted = -(1 + v / (3 * (1.1 + 0.2j + v / 3))) / lam
        near(measured, predicted, 2e-6)
        require(abs(measured - 1) > 0.3, "loss of simplicity")
    print("PASS  two cross-axis orientations, nonlinear return and shooting derivative")


def alternating():
    for delta in (-0.02j, 0j, 0.02j):
        la, lb = 0.3 + 0.38j + delta, -0.4 + 0.27j - delta
        a, b = 0.27, 0.18j
        for _ in range(9):
            s = a * cmath.exp(4 * TURN * la)
            t = b * cmath.exp(10 * TURN * lb)
            a, b = 0.27 + t / 3, 0.18j - s / 2 + s * s
        x1, s = travel(la, 1, a, 4 * TURN)
        x2, t = travel(lb, 1, b, 10 * TURN)
        near(x1, 1)
        near(x2, 1)
        near(a, 0.27 + t / 3)
        near(b, 0.18j - s / 2 + s * s)
        _, backwards = travel(lb, x2, t, -10 * TURN)
        near(backwards, b)
    print("PASS  two unequal winding counts, three parameters and inverse transport")


def restore():
    # Near cancellation of turns, then restoration through the opposite gate.
    for lam in (0.37 + 0.22j, 0.33 + 0.19j):
        initial = 0.23 + 0.16j
        x, w = travel(lam, 1, initial, 9 * TURN)
        x, w = travel(lam, x, w, -8 * TURN)
        near(x, 1)
        near(w, initial * cmath.exp(TURN * lam))
        n, k = -3, 5
        unit = 0.78 + 0.14j
        u = cmath.exp(TURN * n / lam) * unit
        s = -TURN * n / lam - cmath.log(unit) + TURN * k
        x, w = travel(lam, u, 1, s)
        near(x, 1)
        near(w, cmath.exp(-lam * cmath.log(unit) + TURN * k * lam))
        # Wrong choice of lifted time preserves x but changes the mark.
        bad_x, bad_w = travel(lam, u, 1, s + TURN)
        near(bad_x, 1)
        require(abs(bad_w - w) > 0.5 * abs(w), "missed wrong winding")
    print("PASS  cancelled powers and opposite-axis reconstruction")
    print("REJECT  extra turn keeps the axial endpoint coordinate but moves the mark")


def controls():
    # On the x circle, the transverse equation is dy/dt = 2 pi i lambda y.
    for turns, expected in [(1, -1), (2, 1)]:
        _, multiplier = travel(0.5, 1, 1, turns * TURN)
        near(multiplier, expected)
    for eta in (-0.02, 0, 0.02):
        _, mu = travel(0.5 + 1j * eta, 1, 1, 6 * TURN)
        require((eta < 0 and abs(mu) > 2) or (eta > 0 and abs(mu) < 0.5)
                or (eta == 0 and abs(abs(mu) - 1) < 1e-8), "wall test")
    print("PASS  multiplier -1 is allowed")
    print("REJECT  double circuit has multiplier 1 and the power gap fails on a real wall")

    # Compare nonlinear and displaced transports to a directly integrated circuit.
    q = cmath.exp(TURN * (0.1 + 0.2j))
    u = 0.04j
    def transport(z, shift=0):
        return q ** 2 * z + z * z + shift
    _, circuit = travel(0.1 + 0.2j, 1, u, 2 * TURN)
    near((transport(u) - transport(-u)) / 2, circuit)
    require(abs(transport(u) - circuit) > 0.001, "nonlinear return")
    _, axis = travel(0.1 + 0.2j, 1, 0, 2 * TURN)
    require(transport(0) == axis and abs(transport(0, 0.001) - axis) > 0.0009,
            "translated center")
    print("REJECT  derivative agreement alone and a displaced gate center")

    # A regular mark can split on a discriminant, e.g. y=x^2 on y=s.
    # In the regular polynomial field (1,2x), along y=x^2-s, intersect y=0.
    for s in (0.25, 0.01, 0.0):
        x = math.sqrt(s)
        def height(z):
            return integrate(lambda t, y: 2 * t, -s, end=z)
        require(abs(height(x)) < 1e-12, "intersection")
        slope = (height(x + 1e-4) - height(x - 1e-4)) / 2e-4
        require((abs(slope) < 1e-8) == (s == 0), "tangency at discriminant")
    print("REJECT  tangency at s=0 in the regular plaque intersection test")


def infinity():
    # (x+x^2, i*y*(1-e*y)), y=1/e. Integrate the transverse variational
    # equation using dt=dx/(x+x^2) along a small x circle.
    for e in (0.1, 0.001, 0.00001):
        y = 1 / e
        require(abs(1 - e * y) < 1e-14, "invariance")
        def variational(t, u):
            x = 0.25 * cmath.exp(TURN * t)
            return 1j * (1 - 2 * e * y) * (TURN * x) / (x + x * x) * u
        near(integrate(variational, 1), math.exp(2 * math.pi))
    # At e=0 the field still has degree two but both top forms vanish at [0:1].
    # For comparison (x^2,y^2) has squared norm >= 1/2 on the unit sphere.
    for j in range(101):
        r = j / 100
        require(r ** 2 + (1 - r) ** 2 >= 0.5 - 1e-15, "norm inequality")
    print("PASS  sampled nonvanishing top pair")
    print("REJECT  bounded-length simple loops can escape at a common top zero")


if __name__ == "__main__":
    cross_axis()
    alternating()
    restore()
    controls()
    infinity()
    print("Completed local checks only. No official checker and no numerical proof.")
