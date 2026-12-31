"""Exact algebra checks for proof.md. Uses only the Python standard library."""

from fractions import Fraction as Q
from itertools import product


def check(condition, name):
    if not condition:
        raise AssertionError(name)


def jets(data, phase_sign=1, potential_sign=-1, flux_sign=1):
    """Direct differentiation of T A T - D on a real amplitude times exp(i theta).

    h = sqrt(t_y), h1 and h2 are y derivatives. v1 and v2 are t derivatives.
    Divide out exp(i theta), keeping separate real and imaginary parts.
    """
    k, m, z, alpha, h, h1, h2, v, v1, v2 = map(Q, data)
    w = m**2 * h**4
    wy = 4 * m**2 * h**3 * h1
    A, Ay = 1 / w, -wy / w**2
    theta1 = z / k + phase_sign * w / (2 * k**2) + alpha * h**2
    theta2 = phase_sign * wy / (2 * k**2) + 2 * alpha * h * h1
    f = h * v
    f1 = h1 * v + h**3 * v1
    f2 = h2 * v + 4 * h**2 * h1 * v1 + h**5 * v2
    # First T q, then its derivative including the phase.
    tr = (z - k * theta1) * f
    ti = k * f1
    tr1 = (z - k * theta1) * f1 - k * theta2 * f - theta1 * ti
    ti1 = k * f2 + theta1 * tr
    real = z * A * tr - k * (Ay * ti + A * ti1) - flux_sign * theta1 * f
    imag = z * A * ti + k * (Ay * tr + A * tr1) + flux_sign * f1
    kap = m**2 / k**2
    potential = -h2 / h**5 + 4 * h1**2 / h**6 + potential_sign * m**2 * w / (4 * k**4)
    target = (-v2 + (alpha**2 + potential - kap * z / k) * v, -2 * alpha * v1)
    return (kap * real / h, kap * imag / h) == target


def flat(k, g, p, offset=1):
    k, g, P = Q(k), Q(g), Q(p, 2)
    kap = g / k**2
    N = P**2 / kap + offset * kap / 4
    z = k * (N - kap / 2)
    return all(l > 0 and (z - k * l)**2 == g * l for l in (N - P, N + P))


def quadratic(p, kap, gap, X, wrong_sign=False):
    """Discriminant of the linear two-mode model in alpha, with no alpha^2 in b0."""
    a = kap**2 - p**2
    b = -2 * X * kap
    c = X**2 + (1 if wrong_sign else -1) * gap**2
    return b**2 - 4 * a * c


def center(coef, p, drop_negative=False):
    """Sum the second and third order terms of (15) for even Fourier data."""
    modes = [l for l in coef if l != 0]
    if drop_negative:
        modes = [l for l in modes if l > 0]
    second = sum(coef[l]**2 / (l * (p - l)) for l in modes)
    paired = sum(2 * coef[l]**2 / (p**2 - l**2) for l in coef if l > 0)
    cyclic = sum(coef[l] * coef.get(j - l, 0) * coef[-j] / (l * j)
                 for l, j in product(modes, repeat=2))
    return second == paired and cyclic == 0


def branch(C, shift=1):
    """Second-order mean expansions in the physical coordinate and in y."""
    a1, b1 = -1 / C, -C
    speed2 = (9 - 10 * C**2 + 9 * C**4) / (16 * C**4)
    a2, b2 = speed2 - Q(1, 2), Q(1, 2)
    # sqrt(k/c_f) and the mean of sqrt(b)*(a/c_f)^(-3/2)
    first = a2 / 2 - a1**2 / 4
    second = b2 / 2 - 3 * a2 / 2 + (15 * a1**2 - b1**2 - 6 * a1 * b1) / 16
    target = (-9 + 21 * C**2 - 3 * C**4 - C**6) / (16 * C**4)
    # s = dt/dy has y-mean exactly one. Compare <s^2>_y and <s^3>_y.
    kap, f = 1 / C, (b1 - a1) / 2
    delta_part = kap * f**2 / 4
    energy_part = f**2 / (8 * kap) - shift * 3 * kap * f**2 / 8
    beta = f**2 * (1 / kap - kap) / 8
    return first + second == target and delta_part + energy_part == beta


def off_center_test():
    """At fixed alpha_c, a nonzero diagonal difference changes the inertia test."""
    p = 17
    slope = Q(1, 2**(p*p))
    D = Q(1, 2**p)
    u = D * (1 + slope**2 / 4)
    b, ell = -u, slope * u
    determinant = (b + ell) * (b - ell) - D**2
    check(determinant < 0 and abs(b) > D, "reject dropping ell at fixed alpha")
    check(b**2 < ell**2 + D**2 <= (D + u / p**2)**2, "retained diagonal difference")
    check(u * (1 - Q(1, p**2)) < D, "absorption")
    check((b + ell) * (b - ell) > 0, "zero coupling gives no opening here")


def main():
    data = [(k, m, z, a, h, -2, 3, 5, -7, 11)
            for k, m, z, a, h in product((1, Q(5, 3)), (2, Q(3, 7)),
                                        (-3, 0, 17), (-1, Q(2, 5), 0), (1, Q(4, 3)))]
    check(all(jets(row) for row in data), "differential pencil")
    print("PASS direct pencil vs Hill transform,", len(data), "rational jets")
    cases = list(product((1, Q(5, 4), 2), (1, Q(3, 2)), range(4, 26)))
    check(all(flat(*row) for row in cases), "flat crossing")
    print("PASS flat positive-carrier dispersion,", len(cases), "crossings, both modes")
    p, kap, root = Q(101), Q(20), Q(99)
    check(p**2 - kap**2 == root**2, "Pythagorean parameters")
    for D in (Q(1, 9), Q(1, 10**80)):
        edge = D * root / p
        for side in (-1, 1):
            check(quadratic(p, kap, D, side * edge) == 0, "edge")
            check(quadratic(p, kap, D, side * edge * Q(9, 10)) < 0, "inside")
            check(quadratic(p, kap, D, side * edge * Q(11, 10)) > 0, "outside")
        check(-quadratic(p, kap, D, 0) / (4 * root**4) == (D / root)**2, "growth")
    check(quadratic(p, kap, 0, 0) == 0, "closure")
    off_center_test()
    print("REJECT dropping the diagonal difference at fixed alpha_c, PASS corrected bound")
    print("PASS linear two-mode model, edges, growth, closure and small coupling")
    co = {l: Q((-1)**abs(l), 2 + abs(l)) for l in range(-5, 6) if l}
    check(all(center(co, p0) for p0 in range(13, 41)), "center expansion")
    print("PASS paired second order and cyclic third order, 28 orders")
    check(all(branch(Q(j, 20)) for j in range(1, 21)), "branch means")
    print("PASS both branch coefficients, 20 rational depth parameters")
    check(not branch(Q(1, 2), shift=-1), "branch mutation")
    print("REJECT reversed energy term in the branch coefficient")
    for fault in ("phase_sign", "potential_sign", "flux_sign"):
        sign = 1 if fault == "potential_sign" else -1
        check(any(not jets(row, **{fault: sign}) for row in data), fault)
        print("REJECT reversed", fault)
    check(not flat(1, 1, 9, offset=-1), "flat mutation")
    check(quadratic(p, kap, D, 0, wrong_sign=True) > 0, "coupling mutation")
    check(not center(co, 20, drop_negative=True), "missing modes")
    print("REJECT wrong flat offset, wrong determinant sign, missing negative modes")
    print("PASS algebra checks only. No Euler spectral computation or official verdict.")


if __name__ == "__main__":
    main()
