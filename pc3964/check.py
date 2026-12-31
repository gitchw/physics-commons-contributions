"""Independent finite checks for PC-3964. Run with python -B -S check.py."""
from math import cos, exp, fsum, isclose, log, pi, sin, sqrt


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def bessel(n, x):
    # Power series, only orders 0 and 1 on the interval [0,4].
    term = 1.0 if n == 0 else x / 2
    terms = [term]
    for m in range(1, 26):
        term *= -(x * x / 4) / (m * (m + n))
        terms.append(term)
    return fsum(terms)


def test_lamb():
    # Integrate K_1 * Q_L with CZ (3.3), without using the stream function.
    lo, hi = 3.8, 3.9
    for _ in range(50):
        mid = (lo + hi) / 2
        if bessel(1, mid) > 0:
            lo = mid
        else:
            hi = mid
    k = (lo + hi) / 2
    require(abs(bessel(1, k)) < 1e-12 and bessel(0, k) < 0, "Bessel root")
    nr, na = 128, 1024
    angles = [(2 * i + 1) * pi / na for i in range(na)]
    trig = [(cos(a), sin(a)) for a in angles]

    def speed(x):
        rings = []
        for i in range(1, nr):  # endpoint integrals vanish
            r = i / nr
            amp = -2 * k / bessel(0, k) * bessel(1, k * r)
            integral = fsum(
                (r * s) * (amp * s) / ((x - r * c)**2 + (r * s)**2)
                for c, s in trig
            ) / na
            rings.append((4 if i % 2 else 2) * r * integral)
        return fsum(rings) / (3 * nr)

    for side in (-1, 1):
        step = side / 64
        v1, v2, v3, v4 = [speed(side + j * step) for j in range(1, 5)]
        # One-sided cubic extrapolation from exterior samples.
        speed0 = 4 * v1 - 6 * v2 + 4 * v3 - v4
        slope = (-26 * v1 + 57 * v2 - 42 * v3 + 11 * v4) / (6 * step)
        require(abs(speed0 - 1) < 0.0001, "saddle speed")
        require(abs(slope + side * 2) < 0.005, "strain sign or size")
        print(f"Lamb x={side:+d}  speed~{speed0:.5f}  strain~{slope:+.4f}")
        if side == 1:
            require(slope < 0, "front cannot supply the rear strain")
    print("PASS  rear strain and negative control at front")


def marker(x, y, h):
    z = (x*x + y*y) / (h*h)
    if z <= 0.25:
        return y
    if z >= 1:
        return 0.0
    a = exp(-1 / (1 - z))
    b = exp(-1 / (z - 0.25))
    return y * a / (a + b)


def measure(h):
    # Physical mesh independent of h. Use direct Cartesian integration,
    # second differences, and velocity at an exterior point.
    dx = 1 / 256
    n = int(h / dx) + 2
    coords = [i * dx for i in range(-n, n + 1)]
    grid = [[marker(x, y, h) for x in coords] for y in coords]
    mass = signed = hess = velocity = 0.0
    for i in range(1, 2*n):
        lower, row, upper = grid[i-1:i+2]
        y = coords[i]
        for j in range(1, 2*n):
            x, w = coords[j], row[j]
            mass += abs(w)
            signed += w
            xx = row[j+1] - 2*w + row[j-1]
            yy = upper[j] - 2*w + lower[j]
            xy = (upper[j+1] - upper[j-1] - lower[j+1] + lower[j-1]) / 4
            hess += xx*xx + yy*yy + 2*xy*xy
            velocity += y * w / ((2*h - x)**2 + y*y)
    require(abs(signed * dx**2) < 1e-12, "circulation")
    slope = (grid[n+1][n] - grid[n-1][n]) / (2 * dx)
    return mass * dx**2, sqrt(hess) / dx, velocity * dx**2 / (2*pi), slope


def test_marker():
    base = measure(1.0)
    for h in (1.0, 0.5, 0.25):
        values = base if h == 1 else measure(h)
        ratios = [v / b for v, b in zip(values, base)]
        for got, want in zip(ratios, (h**3, 1.0, h**2, 1.0)):
            require(isclose(got, want, rel_tol=0.015), "marker scaling")
        require(values[-1] == 1.0, "marker derivative")
        print(f"h={h:.2f}  L1, Hessian L2, speed, slope ratios " +
              " ".join(f"{x:.5f}" for x in ratios))
    print("PASS  odd marker, critical norm and velocity scaling")


def test_transport():
    # Pull the marker back by a linear area-preserving saddle.
    # This tests transport and scaling, not the nonlinear Euler evolution.
    for j in (1, 3, 6):
        r, a = 2.0**(-j), 4.0**(-j)
        for s in (0.0, 1.0, 6.0):
            t, h = s / a, 0.125
            stretch = exp(a * t)
            dy = r * h / (10 * stretch)

            def pulled(y):
                return a * marker(0, y * stretch / r, h)

            diff = (pulled(dy) - pulled(-dy)) / (2 * dy)
            require(isclose(diff, r * exp(s), rel_tol=1e-12), "transport")
    print("PASS  linear transport including time zero and rescaling")


def test_intervals():
    # These thresholds are specific to Gamma=1 and Gamma=sqrt(t).
    # Compare values before taking logs, including an additive error of 1.
    count = 0
    for j in range(1, 9):
        a, r = 4.0**(-j), 2.0**(-j)
        for gamma, threshold in (
            (lambda t: 1.0, lambda n: max(2*n, 2*(n+1)*log(2))*4**n),
            (sqrt, lambda n: (2*n*4**n)**2),
            (lambda t: max(1.0, sqrt(t)*(0.6 + 0.4*sin(log(t)))),
             lambda n: (2*n*4**n)**2),
        ):
            left, right = threshold(j), threshold(j+1)
            for t in (left, sqrt(left * right), right):
                # Compare (r exp(a t) - 1) / exp(a t) with
                # exp(j Gamma(t)) / exp(a t) to avoid overflow.
                require(r - exp(-a*t) >= exp(j * gamma(t) - a*t), "late bound")
                count += 1
        # A linear target violates the first threshold for all positive t.
        require(1 > a / (2*j), "linear control")
    print(f"PASS  {count} threshold tests including both interval endpoints")
    # At the same left endpoint a duration-dependent multiplier can fail.
    a, r, left = 0.25, 0.5, 64
    amplitude = r * exp(a * left)
    require(amplitude - 1 > exp(sqrt(left)), "positive comparison")
    require(amplitude / (1 + 10**6)**6 < 1, "horizon loss")
    print("PASS  negative controls for a linear target and a horizon loss")


if __name__ == "__main__":
    print("PC-3964 finite diagnostics only. No PDE solution or official verdict.")
    test_lamb()
    test_marker()
    test_transport()
    test_intervals()
    print("PASS  all finite diagnostics")
