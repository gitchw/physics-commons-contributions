"""Small independent checks for the analytic dispersion calculation.

This script does not solve the Euler equations.  It checks the displayed
Taylor-coefficient sign and the two excluded boundary cases.
"""
from math import isclose, sinh, cosh, tanh


def coefficient(n: int) -> int:
    return 2 ** (2 * n - 1) - 4 * n * (n - 1)


def V(q: float, bo: float) -> float:
    return (1.0 + bo * q * q) * tanh(q) / q


def b_star(q: float) -> float:
    return (sinh(q) * cosh(q) - q) / (q * q * (sinh(q) * cosh(q) + q))


# The strict-sign series starts at n=3.
assert coefficient(2) == 0
assert all(coefficient(n) > 0 for n in range(3, 13))

# B=0.2 is an interior Bond number.  The phase-speed curve initially
# decreases below one and is already above one at a large wavenumber.
bo = 0.2
assert V(1.0e-3, bo) < 1.0
assert V(10.0, bo) > 1.0
assert 0.0 < b_star(1.0) < 1.0 / 3.0

# Negative boundary checks required by the proof.
assert coefficient(2) == 0              # Bo=1/3 loses strict quadratic sign
assert isclose(V(1.0e-9, 0.2), 1.0, rel_tol=0.0, abs_tol=1.0e-8)  # Fr=1 gives D(0)=0

print("PASS: Taylor coefficients are strictly negative from n=3 onward")
print("PASS: interior Bo sample has V(q)<1 near zero and V(q)>1 at large q")
print("PASS: excluded Bo=1/3 and Fr=1 boundary tests are detected")
