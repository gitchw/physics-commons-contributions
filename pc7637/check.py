"""Finite identities and negative controls for the PC-7637 argument. Python 3.10+."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import prod


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def matrix(n, entry):
    return [[entry(i, j) for j in range(n)] for i in range(n)]


def ricci_symbol(trace_sign):
    """Differentiate connection coefficients, then compare on the slice."""
    count = 0
    for n in (3, 4, 7):
        for xi in ([1] + [0] * (n - 1), list(range(1, n + 1))):
            norm = sum(x*x for x in xi)
            p = matrix(n, lambda i, j: int(i == j) - Q(xi[i]*xi[j], norm))

            def twice_ric(t):
                # Strip i from the connection symbol, then restore i^2.
                def gamma(k, i, j):
                    return xi[i]*t[j][k] + xi[j]*t[i][k] - xi[k]*t[i][j]

                return matrix(n, lambda i, j: sum(
                    -xi[k]*gamma(k, i, j) + xi[j]*gamma(k, i, k)
                    for k in range(n)))

            for a, b in combinations_with_replacement(range(n), 2):
                t = matrix(n, lambda i, j: p[i][a]*p[j][b] + p[i][b]*p[j][a])
                trace = sum(t[i][i] for i in range(n))
                target = matrix(n, lambda i, j:
                                norm*t[i][j] + trace_sign*xi[i]*xi[j]*trace)
                if twice_ric(t) != target:
                    return False, count
                count += 1
            for a in range(n):
                t = matrix(n, lambda i, j: xi[i]*(j == a) + xi[j]*(i == a))
                if any(any(row) for row in twice_ric(t)):
                    return False, count
                count += 1
    return True, count


def axis_test(sign):
    """Hyperbolic equidistant curve, with rational enclosures for the width."""
    count = 0
    for j in range(4, 17):
        y = Q(1, 2**j)
        # Width R = 2 atanh(y). Bound the positive series remainder geometrically.
        lo = 2 * sum(y**(2*k+1)/(2*k+1) for k in range(10))
        hi = lo + 2*y**21/(21*(1-y*y))
        sech = (1-y*y)/(1+y*y)
        tanh = 2*y/(1+y*y)
        # Divide (15) by P. The test uses c=1/4 just in this model.
        upper = 1 + sign*tanh*(lo if sign < 0 else hi) + hi**2*(1+tanh**2)/4
        lower = 1 + sign*tanh*(hi if sign < 0 else lo) + lo**2*(1+tanh**2)/4
        if sech < lower:
            return False, count
        require(sech >= upper, "inconclusive width enclosure")
        count += 1
    return True, count


def window_test(sign):
    """Exact complex arithmetic for an integration-by-parts model of (18)."""
    count = 0
    for frequency, endpoint in product(
            (Q(0), Q(1, 13), Q(-4, 3), Q(15), Q(200)), (0, 1)):
        # Represent z by a pair. D=1-i*frequency. Check constant and linear
        # coefficients in the formal endpoint value exp(-D) by evaluating at 0,1.
        def divide(z):
            a, b = z
            d = 1+frequency**2
            return ((a-frequency*b)/d, (b+frequency*a)/d)

        def times_d(z):
            a, b = z
            return a+frequency*b, b-frequency*a

        # I_k = integral_0^1 t^k exp(-Dt) dt.
        moments = [divide((1-endpoint, 0))]
        for k in (1, 2):
            a, b = moments[-1]
            moments.append(divide((k*a-endpoint, k*b)))
        # Polynomial cutoff (1-t)^2, valid for the single integration by parts.
        window = tuple(a-2*b+c for a, b, c in zip(*moments))
        loss = tuple(2*(a-b) for a, b in zip(moments[0], moments[1]))
        if times_d(window) != (1+sign*loss[0], sign*loss[1]):
            return False, count
        count += 1
    return True, count


def distortion_test(power_shift):
    """Exact checks without taking n-th roots."""
    count = 0
    for n in (3, 4, 6):
        for singular in combinations_with_replacement((Q(1, 3), Q(1), Q(5, 4), Q(3)), n):
            jac = prod(singular)
            qn = jac / singular[0]**n
            if not (qn >= 1 and singular[-1]**n <= jac*qn**(n-1+power_shift)):
                return False, count
            if (jac/singular[0])**n != jac**(n-1)*qn:
                return False, count
            count += 1
    return True, count


def main():
    for test, correct, error in (
        (ricci_symbol, 1, -1),
        (axis_test, -1, 1),
        (window_test, -1, 1),
        (distortion_test, 0, -1),
    ):
        ok, count = test(correct)
        require(ok and count, test.__name__)
        require(not test(error)[0], "negative control escaped in " + test.__name__)
        print(f"{test.__name__} PASS ({count} cases) | negative control rejected")
    print("Scope limited to finite identities and a hyperbolic model. Expert review required.")


if __name__ == "__main__":
    main()
