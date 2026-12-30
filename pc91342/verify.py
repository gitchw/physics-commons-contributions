"""Exact local checks for PC-91342. This is not a proof of the limit theorem."""

from fractions import Fraction as F
import sys

import sympy as sp


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def exact(a, b):
    return sp.simplify(sp.expand(a - b)) == 0


def reject(label, predicate, altered):
    if predicate(altered):
        raise AssertionError("accepted mutation " + label)
    print("REJECT", label)


def radial_and_bounce():
    n, r, E = sp.symbols("n r E", positive=True)
    F0 = 1 - r**-2 - r**2 / E**2 - r**3 / E**sp.Rational(5, 2)
    acc = r * sp.diff(F0, r) / 2
    beta = (n - 1) * (n + 1) * (n + 2)
    # Remove the first derivative from f'' + (x'/2) f' + ... = 0.
    physical = beta * r**2 / (2 * E**2) - (n - 1) * (acc - 3 * F0 / 2)
    transformed = physical - acc / 4 - F0 / 16
    j, k = (24 * n - 25) / 16, n - sp.Rational(3, 4)
    q = (j - (j + k) / r**2 + (beta / 2 - j + k) * r**2 / E**2
         + 7 * r**3 / (16 * E**sp.Rational(5, 2)))
    require(exact(transformed, q), "transformed coefficient")
    print("PASS radial coefficient and damping removal")
    reject("wrong damping correction", lambda v: exact(v, q), transformed + F0 / 8)

    # u = E^(-1/2). r^3/E^(5/2) starts beyond the requested orders.
    u, z, s = sp.symbols("u z s", positive=True)
    a = 7 * sp.sqrt(2) / 2
    tau2 = u * z**2 / sp.sqrt(a)
    r2 = 1 + tau2 + tau2**2 / 3
    inv2 = 1 - tau2 + 2 * tau2**2 / 3
    Q = j - (j + k) * inv2 + (beta / 2 - j + k) * r2 * u**4
    scaled = sp.expand(u * Q.subs(n, sp.sqrt(2) / u**2 + s / u) / sp.sqrt(a))
    require(exact(scaled.coeff(u, -1), 0), "cancellation at the minimum")
    lam = 2 * s / sp.sqrt(a)
    require(exact(scaled.coeff(u, 0), z**2 + lam), "Weber coefficient")
    c4 = -4 * sp.sqrt(2) / (3 * a**sp.Rational(3, 2))
    c2 = 11 * s / (2 * a)
    c0 = (sp.Rational(11, 4) + 3 * sp.sqrt(2) * s**2 / 2) / sp.sqrt(a)
    target = c4 * z**4 + c2 * z**2 + c0
    require(exact(scaled.coeff(u, 1), target), "first correction")
    print("PASS cancellation and Weber expansion through first order")

    alpha = c4 / 8
    b = (c2 - 6 * alpha * lam) / 4
    T = z + u * (alpha * z**3 + b * z)
    D = sp.diff(T, z)

    def pullback(sign):
        nu = lam + u * (c0 - 2 * b * lam - 3 * alpha)
        pulled = D**2 * (T**2 + nu) + sign * sp.diff(D, z, 2) / (2 * D)
        pulled -= sp.Rational(3, 4) * (sp.diff(D, z) / D)**2
        return sp.diff(pulled, u).subs(u, 0)

    require(exact(pullback(1), target), "cubic change")
    print("PASS cubic pullback, including Schwarzian term")
    reject("reversed Schwarzian term", lambda v: exact(v, target), pullback(-1))


def transfer_and_speed():
    t = sp.symbols("t", real=True)
    l = sp.symbols("l", positive=True)
    P = sp.Matrix([[sp.cos(t), sp.sin(t)], [-sp.sin(t), sp.cos(t)]])
    H = sp.diag(sp.sqrt(l), 1 / sp.sqrt(l))
    J = sp.diag(1, -1)
    swap = sp.Matrix([[0, 1], [1, 0]])
    center = sp.simplify(H * swap * H.inv() * J)
    require(center == sp.Matrix([[0, -l], [1 / l, 0]]), "reflection signs")
    require(exact(sp.trace(P * center) / 2, (l + 1 / l) * sp.sin(t) / 2),
            "orientation of trace peaks")
    print("PASS reflection, determinant and half-trace orientation")
    reject("omitted derivative reflection", lambda m: m.det() == 1, H * swap * H.inv())

    # Leading Stirling phase, differentiated BEFORE substituting n(E,s).
    E, n, s, a = sp.symbols("E n s A", positive=True)
    offset = (n - sp.sqrt(2) * E) / sp.sqrt(E)
    g = -offset / sp.sqrt(a) * (sp.log(offset / sp.sqrt(a)) - 1)
    mixed = sp.diff(g, E, E, n).subs(n, sp.sqrt(2) * E + s * sp.sqrt(E))
    u = sp.symbols("u", positive=True)
    # Extract the constant coefficient after normalization by E^(3/2).
    scaled = sp.expand(mixed.subs(E, u**-2) / u**3)
    coeff = sp.Poly(scaled, u).nth(0)
    want = 2 / (sp.sqrt(a) * s**2)
    require(exact(coeff, want), "mixed Gamma derivative")
    print("PASS leading fixed-degree mixed derivative 2/(sqrt(A)*s**2)")
    reject("reversed Gamma phase", lambda v: exact(v, want), -coeff)
    reject("separable phase only", lambda v: exact(v, want), sp.Integer(0))


def powers():
    cut, eta, harmonics = F(1, 20), F(-2, 3), F(3, 4)
    small = max(-1 + 6 * cut, -14 * cut, -F(1, 2) - 14 * cut, -1 + 4 * cut)
    require(small == -F(7, 10) < eta, "matching margin")
    require(max(-F(3, 10) - F(1, 2), -F(9, 10)) < eta, "width errors")
    require(-168 * (eta + harmonics) <= -12, "Fourier truncation")
    require(F(1, 5) < 1 - harmonics, "shifted curvature margin")
    theta_E = -F(3, 2) - F(1, 3)
    curvature = theta_E - F(1, 3) + 1  # |r| h has size q X
    gain = -F(5, 6) - curvature / 2
    near = gain + F(2, 3) - F(1, 2)
    nonstationary = harmonics - F(5, 6)
    require(curvature == -F(7, 6) and gain == -F(1, 4), "curvature")
    require(near == nonstationary == -F(1, 12), "summed exponents")
    require(near + F(1, 6) / 2 == 0, "rare-tail endpoint")
    print("PASS matching, normalized stationary term, pair sum:", small, gain, near)
    reject("old cut at the new precision",
           lambda x: max(-1 + 6 * x, -14 * x) < eta, F(1, 16))
    reject("too many harmonics for the endpoint argument",
           lambda x: F(1, 5) < 1 - x, F(4, 5))


if __name__ == "__main__":
    print("Python", sys.version.split()[0], "SymPy", sp.__version__)
    radial_and_bounce()
    transfer_and_speed()
    powers()
    print("PASS all exact checks and seven negative controls")
