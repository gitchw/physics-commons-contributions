"""Exact algebraic regression checks for the zero-entropy slice theorem.

These checks are finite identities and sign checks. They are not numerical orbit
simulations and are not used as a substitute for the proof in proof.md.
"""
from fractions import Fraction as Q
from itertools import product
import sympy as s


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def identity(expr, message):
    require(s.cancel(expr) == 0, message)


def check_algebra():
    a, q, x, y, d = s.symbols("a q x y d")
    A = 1 + q
    D = q / (1 - q - q**2)
    M = 1 + q * D
    identity(A * M - 1 - D, "run-entry identity")
    identity(
        s.Rational(1, 2) - q * (M + D)
        - (1 - 3 * q - q**2) / (2 * (1 - q - q**2)),
        "endpoint margin",
    )
    c = (a + q - 1) / 2
    e = (1 + q**2 - a * (1 - q)) / 2
    p = 1 / (1 + a + q)

    def energy(u, v):
        return (u - p) ** 2 + 2 * c * (u - p) * (v - p) + e * (v - p) ** 2

    for u, depth in ((x, s.Integer(0)), (-d, d)):
        after = 1 - a * (u + 2 * depth) - q * y
        drop = energy(u, y) - energy(after, u)
        wanted = (
            (1 - q) * (A - a) * (u - y) ** 2 / 2
            + 4 * a * depth * (s.Rational(1, 2) - q * y - c * depth)
        )
        identity(drop - wanted, "quadratic dissipation identity")

    q0 = (s.sqrt(13) - 3) / 2
    identity(q0**2 + 3 * q0 - 1, "q0 polynomial")
    identity(D.subs(q, q0) - s.Rational(1, 2), "critical depth")
    cycle = [
        (-s.Rational(1, 2), 1 + q0 / 2),
        (0, -s.Rational(1, 2)),
        (1 + q0 / 2, 0),
    ]
    for (u, v), (w, lag) in zip(cycle, cycle[1:] + cycle[:1]):
        identity(1 - (1 + q0) * abs(u) - q0 * v - w, "critical cycle")
        identity(u - lag, "critical lag")
    print("PASS  run bounds, energy identity, q0 endpoint and three-cycle")


def check_inversion():
    def step(point, a, b):
        x, y = point
        return 1 - a * abs(x) + b * y, x

    for b in (Q(-3, 10), Q(3, 10), Q(-4), Q(4)):
        for x, y in product((Q(-2), Q(0), Q(3, 7)), repeat=2):
            inverse = (y, (x - 1 + Q(13, 10) * abs(y)) / b)
            change = lambda z: (-b * z[1], -b * z[0])
            require(
                change(inverse)
                == step(change((x, y)), Q(13, 10) / abs(b), 1 / b),
                "inversion conjugacy",
            )
    print("PASS  inversion conjugacy for both signs and |b| above/below one")


def check_signed_returns():
    """At q=3/10 and a=1+q, finite sign-word returns reduce to the segment."""
    q = Q(3, 10)
    a = 1 + q
    checked = 0
    for n in range(1, 10):
        points = set()
        for signs in product((-1, 1), repeat=n):
            checked += 1
            P = ((Q(1), 0), (0, Q(1)))
            v = (0, 0)
            for sign in signs:
                B = ((-sign * a, -q), (1, 0))
                v = (
                    B[0][0] * v[0] + B[0][1] * v[1] + 1,
                    B[1][0] * v[0] + B[1][1] * v[1],
                )
                P = tuple(
                    tuple(
                        B[i][0] * P[0][j] + B[i][1] * P[1][j]
                        for j in range(2)
                    )
                    for i in range(2)
                )
            det = (1 - P[0][0]) * (1 - P[1][1]) - P[0][1] * P[1][0]
            if not det:
                continue
            x = ((1 - P[1][1]) * v[0] + P[0][1] * v[1]) / det
            y = (P[1][0] * v[0] + (1 - P[0][0]) * v[1]) / det
            point = (x, y)
            ok = True
            for sign in signs:
                if sign * point[0] < 0:
                    ok = False
                    break
                point = (1 - a * abs(point[0]) - q * point[1], point[0])
            if not ok or point != (x, y):
                continue
            points.add((x, y))
        p = 1 / (2 * a)
        if n % 2:
            require(points == {(p, p)}, "odd return classification")
        else:
            require(
                all(x + y == 1 / a and min(x, y) >= 0 for x, y in points),
                "even return segment",
            )
    print(f"PASS  {checked} exact sign-word returns at q=3/10, lengths 1 to 9")


def check_sharp_negative_control():
    q = Q(1, 3)
    a = 1 + q
    orbit = [Q(1, 16), Q(17, 16), Q(-7, 16)]
    for i, value in enumerate(orbit):
        next_value = 1 - a * abs(value) - q * orbit[i - 1]
        require(next_value == orbit[(i + 1) % 3], "q=1/3 endpoint orbit")
    require(1 - 3 * q - q * q < 0, "q0 margin fails at q=1/3")
    print("PASS  negative control: q=1/3 has an extra endpoint three-cycle")


if __name__ == "__main__":
    check_algebra()
    check_inversion()
    check_signed_returns()
    check_sharp_negative_control()
    print("All exact auxiliary checks passed. The theorem proof is analytic.")
