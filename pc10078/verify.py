"""Offline consistency and mutation tests for proof.md. Python >= 3.9.

This does not solve a PDE, check the imported eigenpair, or certify the proof.
All scalars in the algebraic tests are integers or exact rational numbers.
"""
from fractions import Fraction as F
from itertools import product


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def reject(ok, label):
    require(not ok, "mutant survived: " + label)
    print("REJECTED  " + label)


# Independent coefficient comparisons for each ordered tensor component.
names = ("q", "l", "y", "h", "V")


def outer(a, b):
    return [(i, j) for i in a for j in b]


def both(a, b):
    return outer(a, b) + outer(b, a)


def tensor_identity(drop=False, double=False):
    linear = outer("q", "q") + both("q", "ly")
    other = both("q", "h") + outer("lyh", "lyh") + both("V", "qlyh")
    if drop:
        other.remove(("V", "y"))
    if double:
        other += outer("V", "V")
    # Independent target: the full stress minus the background stress.
    for ij in product(names, repeat=2):
        for chi in (F(0), F(2, 7), F(1)):
            j = (chi - 1) * linear.count(ij) + chi * other.count(ij)
            if linear.count(ij) + j != chi * (ij != ("V", "V")):
                return False
    return True


def glue(image=1, exterior=True):
    # Independent formal basis: E_inf a, E_D a*, B_inf F, B_D F, B_D exterior.
    whole = (1, 0, 1, 0, 0)
    heat = (-1, 1, 0, 0, 0)
    correction = (0, 0, -image, image, int(exterior))
    return tuple(map(sum, zip(whole, heat, correction))) == (0, 1, 0, 1, 1)


def kernel_cost(p, distance=0):
    # Dimension 3, projected heat divergence homogeneous of order -4.
    require((4 - distance) * p > 3, "integrability at infinity")
    return (4 - distance - F(3, 1) / p) / 2


def admissible(mu, delta):
    # Slack for separation, the heat discrepancy and the square of the mode.
    return min(delta - mu, F(1, 8) - delta, 2*mu - delta) > 0


def powers():
    a = F(1, 8)
    b = F(1, 4)
    k1, k43, k65 = (kernel_cost(p) for p in (1, F(4, 3), F(6, 5)))
    require((k1, k43, k65) == (F(1, 2), F(7, 8), F(3, 4)), "kernels")
    for weight, cost in ((-b, k1), (a, k43)):
        require(cost < 1 and b < 1 and weight + 1 - cost - b == 0, "(3)")
    require(kernel_cost(F(4, 3), 1) + F(1, 2) == k43, "far weight")
    require(kernel_cost(4, 1) - b == k43, "near weight")
    require(1 - k43 - a == 0, "critical time convolution")
    require(4 * a < 1 and 2 * b < 1, "energy source")
    require(1 - b - b == F(1, 2), "image gain")
    require(1 + a - F(3, 8) == F(3, 4), "force into X4")
    require(1 - F(3, 4) == b, "force into weighted L2")
    require(1 - k65 > 0 and F(105, 1000) - 3*b > -1, "eigenfunction tail")
    # Affine inequalities attain their worst value at an endpoint.
    # The actual spectral circle is chosen in the proof, never fixed by this test.
    for mu in (F(105, 1000), F(12, 100)):
        require(mu < a < 2*mu, "open interval")
        for delta in (F(121, 1000), F(124, 1000)):
            require(admissible(mu, delta), "fast remainder")
            require(min(b-delta, a+mu-delta, 1-2*b-delta) > 0, "slack")


def recurrence(wrong_sign=False, shift=0):
    # Exact two-sided inverse on finitely supported inputs, including the last step.
    f = {n: F(n*n + 4*n - 5, 11) for n in range(-9, 0)}
    for m, high in ((F(2, 3), False), (F(7, 5), True)):
        def value(n):
            if high:
                return (1 if wrong_sign else -1) * sum(
                    m**(n-1-k+shift) * f[k] for k in f if k >= n)
            return sum(m**(n-1-k) * f[k] for k in f if k < n)

        for n in range(-13, 0):
            if value(n+1) != m*value(n) + f.get(n, 0):
                return False
        if high and value(0) != 0:
            return False
    return True


def shear(power=2, work=1):
    # u = c sin(x_2) e_1 with constant-in-time forcing amplitude f.
    # Nonlinearity vanishes. Compare the physical ODE and energy derivative.
    for nu, f, c in product((F(2, 3), F(7, 2)), (F(0), F(-5)), (F(-1), F(3))):
        u = nu*c
        du = nu**2 * (f/nu**power - c)
        if du + nu*u != f or u*du + nu*u*u != work*f*u:
            return False
    return True


def projected(correct_pressure=True):
    # Test the Fourier kernel after factoring out -i times the heat multiplier.
    for k in product(range(-2, 3), repeat=3):
        norm = sum(v*v for v in k)
        if not norm:
            continue
        for i, j in product(range(3), repeat=2):
            div = [k[j] * int(h == i) for h in range(3)]
            scale = F(k[i]*k[j], norm) if correct_pressure else 0
            sol = [div[h] - scale*k[h] for h in range(3)]
            if sum(k[h]*sol[h] for h in range(3)) != 0:
                return False
    return True


def main():
    print("PC-10078 | offline algebra only | no official checker")
    powers()
    print("PASS      heat, weights, time integrals and exponent margins")
    reject(admissible(F(11, 100), F(1, 8)), "zero cutoff slack at delta=1/8")
    reject(admissible(F(12, 100), F(11, 100)), "remainder slower than mode")
    require(tensor_identity() and glue(), "stress and image algebra")
    print("PASS      ordered stress coefficients and cell reconstruction")
    reject(tensor_identity(drop=True), "missing V tensor y")
    reject(tensor_identity(double=True), "background stress counted twice")
    reject(glue(image=-1), "reversed image sign")
    reject(glue(exterior=False), "exterior stress omitted")
    require(recurrence(), "discrete inverse")
    print("PASS      finite-source low/high recurrence and terminal condition")
    reject(recurrence(wrong_sign=True), "positive backward sum")
    reject(recurrence(shift=1), "shifted backward exponent")
    require(projected(), "projection")
    print("PASS      Fourier projection on 124 frequencies x 9 tensor entries")
    reject(projected(False), "pressure projection omitted")
    require(shear(), "viscosity and work")
    print("PASS      force rescaling and energy work on exact shear ODE")
    reject(shear(power=1), "force divided by viscosity only once")
    reject(shear(work=-1), "wrong sign of force work")
    print("DONE      no profile, spectrum or PDE existence certified")


if __name__ == "__main__":
    main()
