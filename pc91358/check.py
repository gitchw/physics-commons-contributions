"""Exact local identity checks for the two proofs. Run with Python and SymPy."""

from sympy import I, Function, diff, exp, integrate, oo, pi, simplify, symbols

checks = []


def check(name, residual, wrong):
    """Require a zero residual and detect one deliberately corrupted formula."""
    if simplify(residual) != 0:
        raise ArithmeticError(f"{name} failed: {simplify(residual)}")
    if simplify(wrong) == 0:
        raise ArithmeticError(f"{name} missed its negative control")
    checks.append(name)
    print(f"PASS {name} | negative control rejected")


# Recenter a general complex field. The derivatives of u are left symbolic.
x, y, b1, b2 = symbols("x y b1 b2", real=True)
u = Function("u")
v = u(x + b1, y + b2)
phase = (-b2 * x + b1 * y) / 2
for axis, var, potential, shifted in (
    ("x", x, -y / 2, -(y + b2) / 2),
    ("y", y, x / 2, (x + b1) / 2),
):
    def gauge_error(sign):
        multiplier = exp(sign * I * phase)
        return (diff(multiplier * v, var) / multiplier + I * potential * v
                - diff(v, var) - I * shifted * v)

    check("magnetic translation " + axis, gauge_error(1), gauge_error(-1))


def d1(f):
    return diff(f, x) - I * y * f / 2


def d2(f):
    return diff(f, y) + I * x * f / 2


comm = d1(d2(u(x, y))) - d2(d1(u(x, y)))
check("unit curvature", comm - I * u(x, y), comm + I * u(x, y))

# Work in first jets at an arbitrary r > 0. a^2 + (r F/2)^2 = 1.
r, M, a, F, beta = symbols("r M a F beta", positive=True)
b, db, eps = symbols("b db eps", real=True)
U, dU = symbols("U dU")
w = r * F / 2
dF = -a
dbeta = -beta * r**2 * F / (4 * a)
unit_error = a**2 + w**2 - 1
radial_pair = beta / a * (-a * dU + w * r * U / 2)
check("exterior evaluation (15)", radial_pair + dbeta * U + beta * dU,
      radial_pair - dbeta * U + beta * dU)
product = dbeta * F + beta * dF
check("adjoint normalization", product + beta / a + beta / a * unit_error,
      product - beta / a + beta / a * unit_error)
psi = b - a * F * db
check("backward correction", product * b + beta * F * db
      + beta / a * (psi + b * unit_error),
      product * b + beta * F * db + beta / a * (b + a * F * db + b * unit_error))
# First variation of the squared magnetic norm of F exp(eps b).
sq = exp(2 * eps * b) * ((dF + eps * F * db)**2 + w**2)
variation = diff(sq, eps).subs(eps, 0) / 2 - b * unit_error
check("trial exponent", variation - psi, variation - (b + a * F * db))

# Independently integrate the cone mass and its layer-cake formula.
cone = integrate(2 * pi * r * exp(-r / M), (r, 0, oo))
layers = integrate(pi * r**2 * exp(-r / M) / M, (r, 0, oo))
check("cone mass", cone - 2 * pi * M**2, cone - pi * M**2)
check("layer integral", layers - cone, layers / M - cone)
ell, rate = symbols("ell rate", positive=True)
shells = integrate((4 * ell + 2 * pi * r) * exp(-rate * r), (r, 0, oo))
overlap = 1 + shells / ell**2
check("shifted grid", overlap - (1 + 4 / (rate * ell) + 2 * pi / (rate * ell)**2),
      overlap - (1 + 4 / (rate * ell) + pi / (rate * ell)**2))
print(f"{len(checks)} exact identities and {len(checks)} negative controls passed.")
print("Scope: algebra and scalar integrals only. The analytic proofs require review.")
