"""Supplementary algebra checks for PC-8848. Standard library, no file I/O."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd
import sys


def require(condition, label):
    if not condition:
        raise ValueError(label)


def reject(name, check):
    try:
        check()
    except ValueError:
        print("rejected:", name)
    else:
        raise RuntimeError("negative control passed: " + name)


def d(n):
    return F(4, 9) * (n*n - 1)**2 * (2 + 4*n*n)


def phase(q, signs=(1, 1, -1), weights=(10, 1, 1)):
    pairs = list(combinations(range(3), 2))
    require(all(gcd(q[i], q[j]) == 1 for i, j in pairs), "coprimality")
    target = [int(signs[i] != signs[j]) for i, j in pairs]
    normal = (q[2], -q[1], q[0])
    require(sum(a*b for a, b in zip(target, normal)) % 2 == 1, "parity")
    w = [weights[i]*weights[j] / d(q[i]*q[j]) for i, j in pairs]
    bound = F(9, 7) * max(w) / min(w) * F(5, q[2]**2)
    require(bound < F(1, 2), "trial outside certified range")
    return bound


def mul(a, b):
    out = [F(0)] * 5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i+j < 5:
                out[i+j] += x*y
    return out


def inverse(a):
    b = [1 / a[0]]
    for i in range(1, 5):
        b.append(-sum(a[j]*b[i-j] for j in range(1, min(i+1, len(a)))) / a[0])
    return b


def arc(v, dv, ddv, normal_sign=-1):
    # Taylor polynomials at a midpoint in Lazutkin distance, degree four.
    speed = inverse(mul([v, dv, ddv/2], [v, dv, ddv/2]))
    phi = [F(0), v, dv/2, ddv/6]
    p2 = mul(phi, phi)
    p3 = mul(p2, phi)
    p4 = mul(p2, p2)
    cosine_loss = mul(speed, [a/2 - b/24 for a, b in zip(p2, p4)])
    sine = mul(speed, [a - b/6 for a, b in zip(phi, p3)])
    require(cosine_loss[2]/12 == F(1, 24), "cubic")
    offset = sine[2]/12 / speed[0]
    require(offset == -dv/8, "direction")
    fifth = cosine_loss[4]/80 + normal_sign * offset**2 * speed[0]/2
    require(fifth == -ddv/(240*v) - v*v/1920, "local fifth coefficient")
    for s in (1, -1):
        # Positive angular difference from chord at either endpoint.
        b = s * (dv/8 - offset)
        cubic = speed[0] * (v/2)*b + s*speed[1]/2 * v*v/8
        require(cubic == 0, "endpoint derivative")


def scaling(m, lam, turn_power=5, energy_power=2):
    lam = F(lam)
    # Cube the coefficient ratios to avoid taking fractional powers.
    l3 = F(m**3, lam**2)
    a3 = F(m**turn_power, lam**4)**3 / l3**4
    require(a3 == F(m**3, lam**4), "competitor energy factor")
    require(m*a3 == F(m, lam)**4, "normalized A factor")
    require(m*a3 == (l3/m)**energy_power, "A divided by L squared")


def main():
    require(sys.version_info >= (3, 9), "Python 3.9 or newer")
    q = (24, 23, 25)
    require(d(600)/d(552) < F(21, 10), "weight ratio")
    require(F(9, 7)*21*F(5, 25**2) < F(1, 2), "rounded loss bound")
    print("phase triple", q, "exact rational upper bound on 1-cos(s):", phase(q))
    require(F(1, 16)+F(1, 24) < F(1, 8), "tail")
    for m, h in product((2, 3, 24, 552, 600, 27600), range(1, 21)):
        require(d(m)*h**6 <= d(m*h), "harmonic ratio")
    print("120 harmonic tests passed")
    for v, dv, ddv in product((F(1, 3), F(1), F(7, 4)),
                              (F(-3), F(0), F(2, 3)),
                              (F(-1), F(0), F(11, 5))):
        arc(v, dv, ddv)
    require((F(1, 3)+F(1, 4))/160-F(1, 128) == -F(8, 1920), "average")
    print("27 midpoint jets, both endpoints, and averaged coefficient passed")
    for m, lam in product((1, 2, 7, 99, 100003), repeat=2):
        scaling(m, lam)
    for m, lam in product((1, 2, 23), (F(3, 2), F(23, 24), F(999, 1000))):
        scaling(m, lam)
    print("34 scaling checks passed, including nonintegral label ratios")
    for n in (2, 3, 23, 24, 25, 600, 27600):
        # Quadratic term of U / W^2 at mean-zero radius perturbation.
        r2 = (1-n*n)**2
        u2 = (F(2, 9) + F(32, 36)*n*n)*r2
        w2 = -F(1, 9)*r2
        require(2*(u2-2*w2) == d(n), "Hessian")
        t = F(1, n*n)
        require(F(9, 4)*d(n)/n**6 == 4-6*t+2*t**3, "normalized symbol")
    print("7 normalized Hessian checks passed")
    reject("coincident divisors", lambda: phase((24, 25, 27)))
    reject("all upper extrema", lambda: phase(q, (1, 1, 1)))
    reject("compatible parity", lambda: phase((23, 25, 27)))
    reject("insufficient trial bound", lambda: phase((6, 5, 7)))
    reject("wrong normal correction", lambda: arc(F(1), F(2), F(0), 1))
    reject("wrong turn exponent", lambda: scaling(3, 2, 4))
    reject("wrong energy exponent", lambda: scaling(1, F(23, 24), energy_power=1))
    print("PASS: finite algebra only. No official checker.")


if __name__ == "__main__":
    main()
