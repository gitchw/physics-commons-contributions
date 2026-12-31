"""Exact, offline supplementary checks for PC-15661. Python standard library only."""
from fractions import Fraction as F
from itertools import product

# Each function compares two computations. The second pass changes one input
# formula. An unexpected agreement in the second pass is a test failure.


def scaling(bad):
    for a, u, v in product((2, 3), (F(1, 3), F(2, 5)), (F(1, 2), F(2, 3))):
        for p in (1, 2, 5):
            H = (u + v) / 2
            if (u / a) * (v / a) != (u * v) / a**(1 if bad else 2):
                return False
            if (H / a)**p * a**2 != F(a)**(2 - p) * H**p:
                return False
    return True


def shape(bad):
    for u, v in product((F(1, 3), F(2, 5), F(4, 3)), (F(1, 2), F(2, 3))):
        k, H = u * v, (u + v) / 2
        normal = (1 - u*u, 1 - v*v)
        if v * normal[0] + u * normal[1] != 2 * H * (1 - k):
            return False
        if sum(normal) / 2 != 1 + k - (1 if bad else 2) * H**2:
            return False
    return True


def adjoint(bad):
    # Divide by s^(p-2) in w and by s^(p-1) in D. Allow rational p.
    for s, p in product((F(1, 5), F(3, 4)), (F(1, 7), F(2), F(17, 3))):
        c = 1 - s*s
        rhs = 2 * s**3 + p * s * (1 + s*s - 2*s*s)
        w = rhs / (2 * c * s)
        D = p / 4 + (1 if bad else -1) * w / 2
        if w <= 0 or D != -s*s / (2*c):
            return False
        # q = 2 f g, so the coefficient of f_n is 4D after normalization.
        if 4 * D != -2 * s*s / c:
            return False
        u, v = s * F(3, 2), s * F(2, 3)
        # Only the difference is needed. The identity term cancels.
        if (-w*v/2) - (-w*u/2) != w * (u-v)/2:
            return False
    return True


def bend(bad):
    # Differentiate pi*J = 1 + z*A with A' = 1/(1+z^2).
    # Treat the value A as free. All checks are rational identities.
    for z, A in product((F(-3), F(-1, 5), F(0), F(4, 3)), (F(2), F(-1))):
        den = 1 + z*z
        J = 1 + z*A
        dJ = A + z/den
        ddJ = 2/den - (1 if bad else 2)*z*z/den**2
        if den * ddJ + 2*z*dJ != 2*J or den*ddJ != 2/den or ddJ <= 0:
            return False
    return True


def jump(bad):
    # Local model after the sheet and offset signs cancel.
    # The test polynomial vanishes at both ends of [-1,1].
    for coeffs in ((1, 0, -1), (2, 1, -2, -1), (0, 1, 0, -1)):
        def value(t):
            return sum(c*t**i for i, c in enumerate(coeffs))
        # Integral of -sgn(a) * derivative on the two open halves.
        result = value(0) - value(-1) - (value(1) - value(0))
        if result != (-2 if bad else 2) * value(0):
            return False
    return True


def fiber(bad):
    # Sample the exact four quadrature nodes in twice the rotation angle.
    # The squared pairing has harmonics of degrees at most two in that angle.
    nodes = ((1, 0), (0, 1), (-1, 0), (0, -1))
    for a, b in ((F(1), F(2)), (F(-1, 2), F(1, 9))):
        for u, v, w in product((-1, 0, 1), repeat=3):
            total = 0
            for C, S in nodes:
                D11, D22, D12 = a+b*C, a-b*C, b*S
                total += (D11*(u+v) + D22*(u-v) + 2*D12*w)**2
            predicted = 4*a*a*u*u + (4 if bad else 2)*b*b*(v*v+w*w)
            if total/4 != predicted or bool(total) != any((u, v, w)):
                return False
    return True


def order(bad):
    # Plane area scales as radius^2. The density in three-space has degree -1.
    volume_degree = 2 - 3
    return -3 - volume_degree == (-1 if bad else -2)


def margins(bad):
    beta = F(1 if bad else 3, 2)
    exponents = (1, 2, -2, -beta)  # charts, translates, polar density, switch
    return (sum(exponents) < 0 and 2 - beta**2 + beta > 0
            and F(95-30, 2) > 30 and F(1, 2)**2 + F(1, 2) < 2)


def interpolation(bad):
    m = 12
    for A in (1, 2, 5):
        M = (A + 1)*m + 2*A + 1
        # Exponents of r, d, R_M in the interpolated L2 upper bound.
        weak = F(M, M+2)
        low = 1 - F(m, M)
        exps = (low * weak, low * weak, 2 * (1-low) * weak + (1-weak))
        r, d, high = (x * (M+2) for x in exps)
        power = M + 2 - d
        if (power, r, high) != (m + (1 if bad else 2), M-m, 2*m+2):
            return False
        if r - A*power != 1:
            return False
    return True


tests = (
    (scaling, "common metric scaling", "scale k by a single inverse power"),
    (shape, "determinant and trace speeds", "halve the H squared term"),
    (adjoint, "adjoint cancellation and shear", "reverse the adjoint sign"),
    (bend, "bend Jacobi equation and shear", "drop a factor in the second derivative"),
    (jump, "signed offset boundary term", "reverse the jump sign"),
    (fiber, "rotation quadratic form and rank", "double the shear weight"),
    (order, "three-dimensional Fourier degree", "assign order minus one"),
    (margins, "barrier and summation margins", "use slow switch decay"),
    (interpolation, "two-metric interpolation", "lose only one weak derivative"),
)

if __name__ == "__main__":
    for test, label, mutation in tests:
        if not test(False):
            raise SystemExit("FAIL  " + label)
        print("PASS  " + label)
        if test(True):
            raise SystemExit("MISSED  " + mutation)
        print("REJECT  " + mutation)
    print(f"{len(tests)} checks passed | {len(tests)} defective controls rejected")
    print("Scope: selected algebra and exponent checks only. Expert review is required.")
