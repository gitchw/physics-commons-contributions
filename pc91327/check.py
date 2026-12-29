"""Finite exact algebra audit for PC-91327. No PDE or spectral certification."""

from fractions import Fraction as Q
from itertools import product


def require(condition, label):
    if not condition:
        raise ValueError(label)


def amplitude(x, y, a, b, coefficient=2):
    # x,y are B1,B2. a,b are the two logarithmic amplitude derivatives.
    d = x - y
    derivative = coefficient * (x * a - y * b)
    return (a - b) * derivative - d * (a * a - b * b)


def phase(x, y, a, b, coefficient=2):
    # Add the amplitude velocity term to the paired current difference.
    return (x - y) * (a * a - b * b) + coefficient * (x * a - y * b) * (a - b)


def shift(m, u, x, y, mixed=3):
    # Actual and reference amplitudes m,u with phase gradients x+y,x.
    v = (m - u) * (m * (x + y) ** 2 - u * x**2)
    v += y * (m**2 * (x + y) - u**2 * x)
    return v - ((m - u) ** 2 * x**2 + (mixed * m + u) * (m - u) * x * y
                + m * (2 * m - u) * y**2)


def endpoint(t2):
    # The signs in C3 and C9, with the gradient ratio capped at 7/6.
    return (t2 > Q(9, 16) and 12 - 8 / t2 >= 0
            and 4 * (1 / t2 - 1) <= 2 and t2 > Q(11, 14) ** 2)


def audit():
    # Each difference has degree at most 2 separately in each variable.
    # Unisolvence on a 3 x 3 x 3 x 3 grid verifies polynomial identities.
    grid = (Q(-1), Q(0), Q(2))
    for x, y, a, b in product(grid, repeat=4):
        require(amplitude(x, y, a, b) == (x + y) * (a - b) ** 2, "C8 amplitude")
        target = (x + y) * (a - b) ** 2 + 2 * (x - y) * (a + b) * (a - b)
        require(phase(x, y, a, b) == target, "C8 phase")
        require(shift(x, y, a, b) == 0, "C5 reference")
    # q + 1/q - 1 <= 7/6 iff (3q-2)(2q-3) <= 0 for q>0.
    for q in grid:
        require(6 * q**2 - 13 * q + 6 == (3 * q - 2) * (2 * q - 3), "ratio")
    require(endpoint(Q(2, 3)), "endpoint signs")
    print("PASS  C5 and both C8 identities by exact polynomial interpolation")
    print("PASS  gradient ratio factorization and endpoint inequalities")
    require(amplitude(2, 1, 1, 0, 1) != 3, "mutated density derivative")
    require(phase(2, 1, 1, 0, 1) != 5, "mutated current coefficient")
    require(shift(2, 1, 1, 1, 2) != 0, "mutated reference coefficient")
    require(not endpoint(Q(2, 3) - Q(1, 1000)), "below endpoint")
    print("PASS  four negative controls (three mutations and a lower level)")
    # Linear ramp to zero at S. Its mass on [0,1] divided by its
    # derivative energy on [0,S] is S - 1 + 1/(3S), unbounded.
    for length in (10, 100, 1000):
        mass = 1 - Q(1, length) + Q(1, 3 * length**2)
        require(mass * length > length - 1, "spurious strip anchor")
    print("PASS  long-ramp counterexample to a short-strip anchor")
    print("Scope: algebra only. The continuum arguments require review.")


if __name__ == "__main__":
    audit()
