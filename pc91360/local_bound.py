"""Integer polynomial certificate for the central neighborhood in proof.md."""
from collections import defaultdict
from fractions import Fraction as F


class Poly(dict):
    """Six-variable polynomial, indexed by exponent tuples."""
    def __init__(self, x):
        super().__init__(x if isinstance(x, dict) else {(0,)*6: x})

    def __add__(self, other):
        z = Poly(self)
        for i, a in Poly(other).items():
            z[i] = z.get(i, 0) + a
        return z

    __radd__ = __add__

    def __neg__(self):
        return Poly({i: -a for i, a in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        z = defaultdict(int)
        for i, a in self.items():
            for j, b in Poly(other).items():
                z[tuple(map(int.__add__, i, j))] += a*b
        return Poly(z)

    __rmul__ = __mul__

    def __pow__(self, n):
        return Poly(1) if n == 0 else self * self**(n-1)


def substitute(P, args):
    result = Poly(0)
    for powers, value in P.items():
        term = Poly(value)
        for x, i in zip(args, powers):
            term *= x**i
        result += term
    return result


def check_local(radius=F(1, 32)):
    a, b, c, d, e, f = [Poly({tuple(int(i == j) for j in range(6)): 1})
                         for i in range(6)]
    x, y, u, r, s, v = [1 + i for i in (a, b, c, d, e, f)]

    def L(z):
        return z*(3-z)

    def R(z, Z):
        return v*(3-2*z) - u*(3-2*Z)

    def T(x, y, u):
        return u**4 + 18*u**2 - L(x)**2 - L(y)**2

    M = u + v
    N = v*(L(x)+L(y)) + u*(L(r)+L(s)) - u*v*M
    B = u*v*M**5
    K = (729*M**5 * (v*T(x, y, u) + u*T(r, s, v))
         + 2*N**4 * (9*M**2 + R(x, r)**2 + R(y, s)**2)
         - 243*B * (78 - 4*(a+b+d+e) + 65*(c+f)))
    K2 = Poly({i: t for i, t in K.items() if sum(i) == 2})
    p, q = (a, b, c), (d, e, f)
    w = tuple(-i-j for i, j in zip(p, q))
    cyclic = K2 + substitute(K2, q+w) + substitute(K2, w+p)
    expected = 15552 * sum(3*sum(z**2 for z in row) + sum(row)**2
                            for row in (p, q, w))
    if any((cyclic - expected).values()):
        raise ArithmeticError("Wrong quadratic on the zero-sum subspace")
    remainder = 32*K - B*K2
    bounds = [F(0)] * 6
    for powers, t in remainder.items():
        if t == 0:
            continue
        degree = sum(powers)
        if degree < 3:
            raise ArithmeticError("Uncancelled low-order term")
        weight = F(abs(t), degree) * radius**(degree-2)
        for j, k in enumerate(powers):
            bounds[j] += k*weight
    divisor = 17496 * 1024 * (1-radius)**7
    if max(bounds) * 36 >= divisor:
        raise ArithmeticError("Remainder coefficient exceeds budget")
    return max(bounds) / divisor


if __name__ == "__main__":
    print("Local maximum coefficient", check_local())
