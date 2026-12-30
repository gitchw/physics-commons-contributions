"""Exact checks of selected algebra in proof.md. No geometry is simulated."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import factorial

I = range(3)


def require(condition, label):
    if not condition:
        raise ValueError(label)


def symbol(sign):
    """Check 2 Ric' + sign * 2 D D* at the unit covector e_1."""
    e = [1, 0, 0]
    for a, b in combinations_with_replacement(I, 2):
        def t(i, j):
            return int(tuple(sorted((i, j))) == (a, b))

        tr = sum(t(k, k) for k in I)
        for i, j in product(I, repeat=2):
            mixed = e[i] * t(0, j) + e[j] * t(0, i)
            ric2 = t(i, j) + e[i] * e[j] * tr - mixed
            out = ric2 + sign * mixed
            require(out == t(i, j) + e[i] * e[j] * tr, "symbol")


def cotton(schouten_factor):
    """Derivative of the Ricci linearization for T_22 = (x^1)^3."""
    def jet(a, b, i, j, k):
        return 6 if (a, b, i, j, k) == (1, 1, 0, 0, 0) else 0

    def dr(p, i, j):
        return F(1, 2) * sum(
            jet(k, j, p, k, i) + jet(k, i, p, k, j)
            - jet(i, j, p, k, k) - jet(k, k, p, i, j) for k in I
        )

    def ds(p, i, j):
        return dr(p, i, j) - (i == j) * schouten_factor * sum(
            dr(p, k, k) for k in I
        )

    require(ds(0, 1, 1) - ds(1, 0, 1) == F(-3, 2), "Cotton")


# Polynomials in s modulo s^6, with delta = 3s. The coefficient of s^5
# in the ball-volume deficit is linear in a by degree counting.
def mul(p, q):
    return [sum(p[j] * q[i-j] for j in range(i+1)) for i in range(6)]


def power(p, n):
    acc = [F(1)] + [F(0)] * 5
    for _ in range(n):
        acc = mul(acc, p)
    return acc


def ball(volume_exponent):
    # t = s*u, u in [0,1]. Each s^(2k) in the exponential contributes
    # (a*(9-u^2))^k/k!. Integrate each monomial in u exactly.
    sinh = [F(i % 2, factorial(i)) for i in range(6)]
    area = power(sinh, 2)
    for a in (F(0), F(1, 5), F(1, 11)):
        def integrate(profile, weight):
            out = [F(0)] * 6
            for k in range(3):
                pol = power([9, 0, -1, 0, 0, 0], k)
                for j in range(5 - 2*k):
                    integral = sum(F(x, i+j+1) for i, x in enumerate(pol))
                    out[j+2*k+1] += (
                        profile[j] * (weight*a)**k * integral / factorial(k)
                    )
            return out

        q = integrate([1, 0, 0, 0, 0, 0], 1)
        h_vol = integrate(area, volume_exponent)
        g_vol = [F(0)] * 6
        for i in range(5):
            for j, coeff in enumerate(power(q, i+1)):
                g_vol[j] += area[i] * coeff / (i+1)
        deficit = [x-y for x, y in zip(g_vol, h_vol)]
        require(deficit == [F(0)] * 5 + [4*a/15], "ball")


def main():
    for name, check, correct, wrong in (
        ("symbol", symbol, 1, -1),
        ("Cotton", cotton, F(1, 4), F(1, 3)),
        ("ball", ball, 3, 2),
    ):
        check(correct)
        try:
            check(wrong)
        except ValueError as err:
            if str(err) != name:
                raise
        else:
            raise RuntimeError("negative control failed for " + name)
        print(f"{name} PASS | negative control rejected")
    print("Scope: algebra only. The analytic theorem requires proof review.")


if __name__ == "__main__":
    main()
