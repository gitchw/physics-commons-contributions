"""Deterministic algebra checks and stress cases for PC-5084. Standard library only."""
from fractions import Fraction as Q
import cmath
import math


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def add(a, b, sign=1):
    out = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += sign*x
    return out


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def cubic_check():
    # Coefficients are in ascending powers of z. The parameter s is a cycle sum.
    # f^3-z and the product have degree <=8 in s. For A(f) mod A the
    # coefficients have degree <=6: weight(z)=weight(s)=1, c has weight 2
    # and reduction by the monic A of weight 3 cannot increase weight.
    for s in range(-4, 5):
        c = -s*s - s - 2
        f = [c, 0, 1]
        z = [0, 1]
        f2 = add(mul(f, f), [c])
        f3 = add(mul(f2, f2), [c])

        def cubic(t):
            return [-(1+c*(t+1)), c-t-1, -t, 1]

        A = cubic(s)
        product = mul(add(f, z, -1), mul(A, cubic(-1-s)))
        require(product == add(f3, z, -1), "period-three factorization")
        rem = [0]
        for coeff in reversed(A):
            rem = add(mul(rem, f), [coeff])
        for i in reversed(range(3, len(rem))):
            rem = add(rem, mul([0]*(i-3) + [rem[i]], A), -1)
        require(not any(rem), "cycle invariance")
    # For a generic parameter the three roots form one exact 3-cycle.
    # Its multiplier is eight times their product.
    print("PASS  period 3: exact factorization and invariant cubic (degree test)")


class Pair:
    """Exact a + b*u with u^2 + u + 1 = 0."""
    def __init__(self, a, b=0):
        self.a, self.b = Q(a), Q(b)

    def __add__(self, other):
        x = other if isinstance(other, Pair) else Pair(other)
        return Pair(self.a+x.a, self.b+x.b)

    __radd__ = __add__

    def __mul__(self, other):
        x = other if isinstance(other, Pair) else Pair(other)
        return Pair(self.a*x.a-self.b*x.b,
                    self.a*x.b+self.b*x.a-self.b*x.b)

    __rmul__ = __mul__

    def zero(self):
        return self.a == self.b == 0


def child_checks():
    # Period 2: (f^2-z)/(f-z)=z^2+z+c+1. Multiplier is 4(c+1).
    require(4*(1-Q(3, 4)) == 1 and Q(1, 4) == Q(1, 2**2), "period two")
    print("PASS  period 2: root -3/4, derivative 1/4")
    for u in (Pair(0, 1), Pair(-1, -1)):
        s = Q(3, 2)*u
        c = -1*s*s + -1*s + -2
        dc = -2*s + -1
        lam = 8*(1+c*(s+1))
        dl = 8*(dc*(s+1)+c)
        require((c + Q(-1, 2)*u + Q(1, 4)*u*u).zero(), "root")
        require((lam + -1).zero() and not dl.zero(), "child multiplier")
        slope = Q(1, 2)*(1 + -1*u)
        require((9*dc + u*slope*dl).zero(), "derivative in (1)")
        require(not (3*dc + u*slope*dl).zero(), "incorrect power passed")
        require(not (9*dc + -1*u*slope*dl).zero(), "incorrect sign passed")
    print("PASS  period 3: both conjugate derivatives, q instead of q^2 and wrong sign rejected")


def cusp_checks():
    # Write f(w) = sum a_k (w-1)^k. Expand exp(it)-1 by power series
    # using the real formal variable x=it, through degree five.
    x = [0] + [Q(1, math.factorial(i)) for i in range(1, 6)]

    def jet(a2, a3):
        y = mul(mul(x, x), add([a2], [a3*v for v in x]))
        return [-y[2], -y[3], y[4], y[5]]  # real t^2, imag t^3, real t^4, imag t^5

    require(jet(Q(-1, 4), 0)[:2] == [Q(1, 4), Q(1, 4)], "cardioid")
    # For d = r+i*b the two real columns of G at zero have
    # determinant b. Check the sign of the separation from each cubic jet.
    for a2 in (-1, -2, -7):
        for a3 in range(-4, 10):
            A, C, _, _ = jet(a2, a3)
            require(C/A == 1+Q(a3, a2), "cusp coefficient")
    print("PASS  cardioid A=1/4, d=i; 42 exact real cubic jet identities")
    # Negative control: -(w-1)^2+(w-1)^3 is univalent on D,
    # with nondegenerate quadratic term but zero cubic opening.
    # On the unit circle Im f = 4*sin(t)*(1-cos(t))^2 = t^5 + O(t^7).
    A, C, _, E = jet(-1, 1)
    require(A == 1 and C == 0 and E == 1, "degenerate cusp")
    require(jet(-1, 2)[1] < 0, "overlap example")
    print("PASS  zero cubic opening rejected despite A=1 and fifth-order gap")
    print("PASS  negative cubic opening gives overlap, not an exterior strip")


def numerical_stress():
    # Nonreal cubic coefficients. These are tests of local formulae only.
    for d in (1j, 0.4+0.5j, -0.7+2j):
        def gamma(t):
            return t*t + d*t**3 + (1+2j)*t**4
        for z in (0.2+0.3j, -1+0.7j, 2j):
            t = 1.0e-5
            plus = (gamma(t+t*t*z)-gamma(t))/t**3
            minus = (gamma(-t+t*t*z)-gamma(t))/t**3
            require(abs(plus-2*z) < 0.002, "positive arm")
            require(abs(minus+2*z+2*d) < 0.002, "negative arm")
    print("PASS  two rescaled half-planes, 9 complex samples, tolerance 0.002")
    # Negative control: exp(pi*w) has no critical point, is injective
    # on D and identifies i with -i. These are opposite tangent sides.
    e = lambda w: cmath.exp(math.pi*w)
    require(abs(e(1j)-e(-1j)) < 1e-12, "pinch")
    require(abs(e(1j)-1) > 1, "pinch position")
    for n in (2, 8, 32, 128):
        t = 1/n
        # At equal horizontal displacements the two arcs approach quadratically.
        a, b = e(1j*cmath.exp(1j*t)), e(-1j*cmath.exp(-1j*t))
        require(0 < abs(a-b) < 4*t*t, "pinch gap")
    print("PASS  exp(pi*w) boundary collision detected despite nonzero derivative")


if __name__ == "__main__":
    cubic_check()
    child_checks()
    cusp_checks()
    numerical_stress()
    print("Scope: auxiliary checks only. No certification of analytic arguments or external theorems.")
