"""Exact auxiliary checks for PC-91642. Python 3.9+, standard library only."""

from fractions import Fraction as Q
from itertools import combinations
from math import gcd


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def average(values):
    return sum(values, Q()) / len(values)


def moments(values, k):
    m = len(values)
    x = [v - average(values) for v in values]
    sums = [sum(t) for t in combinations(x, k)]
    second = Q(k * (m - k), m * (m - 1)) * sum(v**2 for v in x)
    require(average([t**2 for t in sums]) == second, "variance")
    if m >= 3:
        factor = Q(k * (m - k) * (m - 2 * k), m * (m - 1) * (m - 2))
        require(average([t**3 for t in sums]) == factor * sum(v**3 for v in x),
                "cube")
    return second


def moment_tests():
    count = 0
    for m in range(2, 12):
        for k in range(1, m):
            for a in (0, 2, 5):
                row = [Q(i*i - a*i + 2, i + 1) for i in range(m)]
                moments(row, k)
                count += 1
    print("Exact subset moments, m=2..11, all mixed k, rows:", count)

    # One-transitivity on remaining labels alone need not give the variance.
    row = [1, -1, 1, -1]
    true_second = moments(row, 2)
    cyclic = average([(row[i] + row[(i+1) % 4])**2 for i in range(4)])
    require(cyclic == 0 and true_second == Q(4, 3), "cyclic control")
    # Check the complex norm identity separately on ordered rational pairs.
    xs, ys = [1, 4, -3, -2, 0], [-2, 1, 0, 5, -4]
    vals = [sum(xs[i] for i in I)**2 + sum(ys[i] for i in I)**2
            for I in combinations(range(5), 3)]
    pair_sum = sum((xs[i]-xs[j])**2 + (ys[i]-ys[j])**2
                   for i, j in combinations(range(5), 2))
    require(average(vals) == Q(3*2, 5*4)*Q(pair_sum, 5), "complex norm")
    print("Complex variance, m=5, k=3, mean squared norm:", average(vals))
    print("Negative control: cyclic adjacent pairs", cyclic,
          "versus all pairs", true_second)

    # The affine group of F_7 acts doubly transitively, tested on a triple.
    x = [1, 1, 1, 0, 0, 0, -3]
    orbit = [sum(x[(a*j+b) % 7] for j in (0, 1, 2))**3
             for a in range(1, 7) for b in range(7)]
    all_cubes = [sum(t)**3 for t in combinations(x, 3)]
    require(average(orbit) != average(all_cubes), "affine control")
    print("Negative control: affine triple cubes", average(orbit),
          "versus all triples", average(all_cubes))


def slope_tests():
    count = 0
    for n in range(3, 61):
        for p in range(2, n+1):
            for q in range(1, p):
                if gcd(p, q) != 1:
                    continue
                mu = Q(p, q)
                direct = (mu**3 - 1)*q - mu**2*(1 + Q(1, n-1)) + 1
                bound = mu**2*(p - 1 - Q(1, n-1)) - (q - 1)
                require(direct == bound and direct > 0, "Puiseux ratio")
                count += 1
    print("Strict pole inequalities, 3 <= n <= 60, reduced ratios:", count)
    # Three cube roots of unity each repeated twice, so the real ratios
    # seen from any one label are 1 once and -1/2 four times.
    row6 = [Q(6, 5)] + [Q(-3, 10)]*4
    moments(row6, 3)
    total6 = 6*sum(t**3 for t in row6)
    require(total6 == Q(243, 25), "six slopes")
    print("Centered cube obstruction, n = 6 sum =", total6)
    # Rational points on the unit circle. Each direction occurs twice.
    cases = [
        [(1, 0), (-1, 0)],
        [(1, 0), (-1, 0), (0, 1), (0, -1)],
        [(1, 0), (-1, 0), (Q(3, 5), Q(4, 5)), (-Q(3, 5), -Q(4, 5))],
    ]
    for slopes in cases:
        a = slopes * 2
        n = len(a)
        require(all(x*x + y*y == 1 for x, y in a), "unit")
        require(all(sum(c) == 0 for c in zip(*a)), "zero trace")
        total = Q()
        for i, (x, y) in enumerate(a):
            row = [x*u + y*v + Q(1, n-1) for j, (u, v) in enumerate(a) if i != j]
            require(sum(row) == 0, "centering")
            moments(row, n//2)
            total += sum(t**3 for t in row)
        require(total > 0 and total >= Q(n*n*(n-5), 2*(n-1)**2), "slopes")
        print("Centered cube obstruction, n =", n, "sum =", total)


# Modular discriminant certificate. Polynomials are low-to-high lists.
def trim(a):
    while len(a) > 1 and not a[-1]:
        a.pop()
    return a


def remainder(a, b, p):
    a = a.copy()
    while a != [0] and len(a) >= len(b):
        c = a[-1] * pow(b[-1], -1, p) % p
        shift = len(a) - len(b)
        for i, v in enumerate(b):
            a[i+shift] = (a[i+shift] - c*v) % p
        trim(a)
    return a


def certificate(c, p=101):
    # f(w) = w^4 + b w^2 + c w + d. Reconstruct its discriminant
    # from 13 evaluations. Separately check the resultant via the
    # determinant of multiplication by f' on F_p[w]/(f).
    def value(z):
        b, d = 6*z*z, z**4 + c*z - 8
        disc = (256*d**3 - 128*b*b*d*d + 144*b*c*c*d
                - 27*c**4 + 16*b**4*d - 4*b**3*c*c) % p
        cols = []
        v = [c, 2*b, 0, 4]
        for _ in range(4):
            cols.append(v)
            v = [-d*v[3], v[0]-c*v[3], v[1]-b*v[3], v[2]]
        def determinant(rows):
            if len(rows) == 1:
                return rows[0][0]
            return sum((-1)**j * a * determinant([r[:j]+r[j+1:] for r in rows[1:]])
                       for j, a in enumerate(rows[0]))
        require(determinant(cols) % p == disc, "resultant")
        return disc

    coeff, basis = [0]*13, [1]
    for z in range(13):
        def evaluate(a):
            return sum(v * z**i for i, v in enumerate(a)) % p
        factor = (value(z) - evaluate(coeff)) * pow(evaluate(basis), -1, p)
        for i, v in enumerate(basis):
            coeff[i] = (coeff[i] + factor*v) % p
        basis = [(a - z*b) % p for a, b in zip([0]+basis, basis+[0])]
    f = trim(coeff)
    degree = len(f)-1
    g = trim([i*v % p for i, v in enumerate(f) if i])
    while g != [0]:
        f, g = g, remainder(f, g, p)
    return degree, len(f)-1


def ellipse(a, b, omega):
    # At parameter pi/4, differentiate the logarithmic potential
    # minus omega*|z|^2/2 using C = conjugate(z) - Q z.
    q = Q(a-b, a+b)
    return (b*b-a*a + q*(a*a+b*b))/4 - omega*Q(b*b-a*a, 2)


def main():
    for a, b in [(3, 1), (5, 2), (8, 7)]:
        require(ellipse(a, b, Q(a*b, (a+b)**2)) == 0, "Kirchhoff")
        require(ellipse(a, b, Q(a*b, a*a+b*b)) != 0, "wrong speed")
    require(all(ellipse(2, 2, s) == 0 for s in (-1, 0, Q(1, 2), 2)), "disk")
    print("Ellipse normalization: 3 speeds accepted, 3 wrong speeds rejected")
    print("Disk degeneracy: 4 speeds accepted")
    moment_tests()
    slope_tests()
    for c in [1, 0]:
        result = certificate(c)
        print("Quartic c =", c, "mod 101 (degree, gcd degree) =", result)
        require(result[0] == 12 and (result[1] == 0) == (c == 1), "quartic")
    print("PASS: auxiliary identities and controls only. No official checker.")


if __name__ == "__main__":
    main()
