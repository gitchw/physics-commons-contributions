"""Exact finite cross-checks for proof.md. No dynamical theorem is tested by simulation."""
from fractions import Fraction as Q
from math import comb, factorial


def require(condition, label):
    if not condition:
        raise ValueError(label)


def moving_curve(sign=1):
    # x(s,t) = (s+t, t+s*t, s^2+t^2), alpha = dy + x_1 dz.
    # a = alpha(x_s), b = alpha(x_t). Differentiate B = -a/b directly.
    for s in map(Q, ("0", "1/5", "3/4")):
        for t in map(Q, ("1/4", "1/2", "2")):
            a, b = t + 2*s*(s+t), 1+s + 2*t*(s+t)
            a_t, b_s, b_t = 1+2*s, 1+2*t, 2*s+4*t
            speed = -a/b
            speed_t = (-a_t*b + a*b_t)/(b*b)
            exterior = (1+speed)*2*t - (2*s + speed*2*t)
            rhs = sign*exterior/b - (b_s + speed*b_t)/b
            require(speed_t == rhs, "commutator sign")


def differences():
    for j in range(1, 14):
        for degree in range(j+2):
            value = sum((-1)**(j-i) * comb(j, i) * i**degree
                        for i in range(j+1))
            target = (0 if degree < j else factorial(j) if degree == j
                      else Q(j, 2)*factorial(j+1))
            require(value == target, "forward differences")
        # Normalize kappa*zeta to 1 in (13).
        step = Q(1, 2*(j+1))
        require(j*step < 1 and step > Q(1, 4*(j+1)), "interpolation")
    for b in range(1, 33):
        alpha = Q(1, 2*(b+4))  # c = 1 in (11)
        sigma = alpha/(4*b)
        require(alpha > alpha/4 + b*sigma, "translation error")
        require(1 > (b+3)*alpha + b*sigma, "smoothing error")


def curvature(factor=2):
    # Formal first derivative of the pushed density in the basis
    # b_0 o F^(-j), j >= 1. Each step shifts the old coefficients by one.
    derivative = []
    for n in range(18):
        direct = [-1] + [factor*x for x in derivative]
        require(direct == [-1] + [-2]*n, "variance lag coefficient")
        derivative = [-1] + derivative


def length_bound(constant=8):
    # A single concave quadratic -gamma*x^2/2 + E saturates 4 sqrt(E/gamma).
    # Check the proof's allowance for two full component bounds.
    for t in (Q(1, 7), Q(1), Q(5, 3)):
        gamma = Q(2, 3)
        error = gamma*t*t
        length = 4*t
        require(gamma*length**2/8 == 2*error, "midpoint gap")
        require(2*length <= constant*t, "two-component budget")


def renewal(sign=-1):
    # Noncommuting finite test for the telescope in (18), I = J = identity.
    def transfer(x):
        a, b, c = x
        return ((a+2*b)/3, (b+c)/2, (2*a+3*c)/5)

    def low(x):
        return (x[0], Q(0), x[2])

    def plus(x, y, scale):
        return tuple(a + scale*b for a, b in zip(x, y))

    def power(x, n):
        for _ in range(n):
            x = transfer(x)
        return x

    y = (Q(2), Q(0), Q(-1))
    require(low(transfer(y)) != transfer(low(y)), "test is degenerate")
    terms = []
    z = y
    for n in range(1, 15):
        tmp = transfer(z)
        terms.append(low(tmp))
        z = plus(tmp, terms[-1], -1)
        rhs = power(y, n)
        for t, a in enumerate(terms, 1):
            rhs = plus(rhs, power(a, n-t), sign)
        require(rhs == z, "telescope sign")


def main():
    for check in (moving_curve, differences, curvature, length_bound, renewal):
        check()
        print("PASS", check.__name__)
    mutations = [(moving_curve, -1, "commutator sign"),
                 (curvature, 1, "variance lag coefficient"),
                 (length_bound, 4, "two-component budget"),
                 (renewal, 1, "telescope sign")]
    for check, bad, message in mutations:
        try:
            check(bad)
        except ValueError as exc:
            require(str(exc) == message, "unexpected reason for rejection")
            print("REJECTED", message)
        else:
            raise ValueError("mutation survived")
    print("Finite arithmetic checks only. Expert review is required.")


if __name__ == "__main__":
    main()
