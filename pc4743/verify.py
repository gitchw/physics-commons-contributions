"""Exact, local consistency tests for proof.md. No spectral theorem is certified."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def rank(matrix):
    rows = [list(map(F, row)) for row in matrix]
    r = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(r, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[pivot], rows[r] = rows[r], rows[pivot]
        p = rows[r][j]
        rows[r] = [x / p for x in rows[r]]
        for i in range(r + 1, len(rows)):
            t = rows[i][j]
            rows[i] = [x - t * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def metric():
    for d in range(2, 9):
        axes = [tuple(int(i == j) for j in range(d)) for i in range(d)]
        upper = list(combinations_with_replacement(range(d), 2))
        signs = [[tuple(x + s * y for x, y in zip(axes[i], axes[j]))
                  for i in range(d) for j in range(i + 1, d)] for s in (1, -1)]

        def proj(k):
            return [F(k[i] * k[j], sum(x*x for x in k)) for i, j in upper]

        full = list(map(proj, axes + signs[0] + signs[1]))
        check(rank(full[:len(upper)]) == len(upper), "missing matrix direction")
        check([sum(col) for col in zip(*full)] ==
              [d * (i == j) for i, j in upper], "signed waves lost isotropy")
        check(rank(full[:d]) < len(upper), "axes-only negative control")
    print("PASS 2  Projector span and isotropy in d=2..8. Axes alone fail.")


def cos_on_sine(q, n, i):
    # n cos(n x_i) on the normalized Dirichlet sine product on (0,pi)^D.
    out = {}
    for sign in (-1, 1):
        k = q[i] + sign * n
        if k:
            mode = q[:i] + (abs(k),) + q[i+1:]
            out[mode] = out.get(mode, 0) + F(n if k > 0 else -n, 2)
    return out


def oscillations():
    # Independently expand two resolvent insertions, retaining the kinetic
    # entries for two different coordinates. R=(-div A grad + 1)^(-1).
    q = (2, 3)
    diagonal = (F(3, 4), F(7, 8))

    def r(k):
        return 1 / (1 + sum(a * x*x for a, x in zip(diagonal, k)))

    errors = []
    for n in (16, 32, 64, 128, 256):
        waves = [cos_on_sine(q, n, i) for i in range(2)]
        for i, j in product(range(2), repeat=2):
            inner = sum(x * r(k) * waves[j].get(k, 0) for k, x in waves[i].items())
            if i != j:
                check(inner == 0, "cross-coordinate insertion")
                continue
            # Mixed derivative of <q,Rq> divided by R(q)^2.
            observed, predicted = 2 * inner, 1 / diagonal[i]
            err = abs(observed - predicted)
            # The leading and subleading errors can cancel at modest n.
            a, c = diagonal[i], 1 / r(q)
            exact = ((4*a*q[i]**2-c)*n*n-c*c/a)/((a*n*n+c)**2-4*a*a*n*n*q[i]**2)
            check(observed - predicted == exact, "rational remainder")
            if i == 0:
                errors.append(err)
            check(err < F(60, n*n), "frequency or sign mismatch")
            check(abs(inner - predicted) > F(1, 4), "one-ordering control")
            check(abs(observed + predicted) > 1, "wrong sign control")
    check(errors[-1] < errors[0]/100, "endpoint decay")
    print("PASS 6  Dirichlet sine products, n=16..256. Cross terms vanish.")
    print("        First-coordinate absolute errors at n=16 and 256:",
          errors[0], errors[-1])
    print("        Wrong sign and omission of one ordering both detected.")


def kernel_and_interpolation():
    # Finite sums check the cell algebra only. Probability weights are uniform.
    m, particles = 4, 4
    cells = range(m)
    g = (-2, -1, 1, 2)
    j = [[F(int(u == v)) for v in cells] for u in cells]
    k = [[F(1) for z in cells] for x in cells]
    codes = [particles**i for i in cells]
    center = F(sum(codes), m)
    f = [(x-center)/1000 for x in codes]
    check(sum(f) == sum(g) == 0, "marginals")
    beta = sum(g[u]*j[u][v]*g[v] for u, v in product(cells, repeat=2))/m**2

    def kernel(t):
        return [[k[x][z]+t*f[x]*g[z] for z in cells] for x in cells]

    def averaged(a, x, y):
        return sum(a[x][u]*j[u][v]*a[y][v]
                   for u, v in product(cells, repeat=2))/m**2

    def feature(a):
        return [sum(a[x][u]*j[u][v]*g[v]
                    for u, v in product(cells, repeat=2))/m**2 for x in cells]

    a = kernel(1)
    h = feature(a)
    check(all(min(row) > 0 and sum(row) == m for row in a + list(zip(*a))),
          "positive bistochastic density")
    check(h == [beta * x for x in f] and beta != 0, "feature derivative")
    for x, y in product(cells, repeat=2):
        diff = (averaged(kernel(2), x, y)-averaged(kernel(0), x, y))/2
        check(diff == f[x]*h[y]+f[y]*h[x], "pair derivative")
    rest = list(combinations_with_replacement(cells, particles-1))

    def nodes(v):
        return [sum(v[x] for x in r) for r in rest]

    z = nodes(h)
    check(len(set(z)) == len(rest), "collisions in test data")
    check(len(set(nodes(list(cells)))) < len(rest), "collision control")
    # Interpolate a prescribed, nonadditive symmetric function.
    configs = list(combinations_with_replacement(cells, particles))
    values = {q: F((i*i + 11) % 37) for i, q in enumerate(configs)}

    def divided_differences(y):
        coeff = y[:]
        for k in range(1, len(z)):
            for i in range(len(z)-1, k-1, -1):
                coeff[i] = (coeff[i]-coeff[i-1])/(z[i]-z[i-k])
        return coeff

    polynomials = [divided_differences(
        [values[tuple(sorted((i,)+r))]/particles for r in rest]) for i in cells]

    def evaluate(p, x):
        val = p[-1]
        for i in reversed(range(len(p)-1)):
            val = p[i]+(x-z[i])*val
        return val

    def reconstruct(q, exclude):
        total = sum(h[x] for x in q)
        return sum(evaluate(polynomials[x], total-exclude*h[x]) for x in q)

    check(all(reconstruct(q, 1) == values[q] for q in configs), "interpolation")
    check(any(reconstruct(q, 0) != values[q] for q in configs), "self-term control")
    print("PASS 7  Centered variations and two kernel derivatives.")
    print("        Reconstructed", len(configs), "symmetric values using", len(z),
          "distinct sums.")
    print("        Collisions and inclusion of the distinguished particle detected.")


if __name__ == "__main__":
    metric()
    oscillations()
    kernel_and_interpolation()
    print("Local consistency checks only. The continuum proof requires review.")
