"""Finite regressions for PC-91613. Standard library only. No official checker."""
from fractions import Fraction as Q
from itertools import product


def require(test):
    if not test:
        raise ArithmeticError("check failed")


def scalar_checks():
    # Compute the two traces by multiplicities, independent of the p formula.
    for s in (20, 21, 24, 64, 128, 1024, 2**20 + 1):
        plus = (19 - 1) * (s * (s + 1) // 2)
        minus = (19 + 1) * (s * (s - 1) // 2)
        p = Q(minus - plus, plus + minus)
        require(p == Q(s - 19, 19*s - 1))
        require(0 < p < Q(1, 19) < Q(496, 9313))
    require(20 < Q(9, 2)**2 and 40 < 7**2)
    require(3 * (Q(9, 2) * 8 + 12) == 12**2)
    require(20 + Q(1, 3) < 25)
    plus, minus = 36*41, 28*53
    require(Q(minus-plus, minus+plus) == Q(1, 370))
    require(371 < 20**2 and 742 < 28**2 and 44**2 - 3*44 > 3*20*29)
    for s in (371, 1024, 2**20+1):
        plus, minus = 369*(s+1), 371*(s-1)
        require(0 < Q(minus-plus, minus+plus) < Q(1, 370))
    print("Rectangular constant, alternative Werner seed and radius: PASS")
    print("Werner hypotheses (7 sizes), endpoint constants: PASS")


def example():
    # Build antisymmetric vectors e_ij-e_ji for i<j, one at a time.
    # Under PT the two cross terms map |jj> to |ii> and conversely.
    # Evaluate on the diagonal vector without storing a b^2 by b^2 array.
    b, d, den = 1024, 2**20, 384
    diagonal = [2*den] * b
    ranks = 0
    for i in range(b):
        for j in range(i+1, b):
            ranks += 1
            diagonal[i] -= 1
            diagonal[j] -= 1
    require(ranks == 523776)
    require(len(set(diagonal)) == 1)
    value = Q(diagonal[0], 2*den)
    require(value == -Q(85, 256))
    require(ranks * Q(1, den)**4 < Q(1, 12)**4)
    require(3*d + 1 > (2*den + 1)**2)
    print("Embedded example: rank", ranks, "unnormalized PT eigenvalue", value)
    print("Fourth moment inside, gap above scalar ceiling: PASS")
    # Borderline fourth moments at fixed scale a = unperturbed eigenvalue.
    for r in (1, 16, 81, 256):
        k = next(k for k in range(1, 5) if k**4 == r)
        for u in (-1, 0, 1):
            gap = Q(100 + u, 1200*k)
            require((r * gap**4 <= Q(1, 12)**4) == (u <= 0))
    print("Fourth-moment boundary and both sides (12 cases): PASS")


def two_copy():
    # Work with 2Z = 2I + g |01-10><01-10| on 3 x 3.
    # Build Z before PT. Use the same matrix in both positions.
    # Vector |00> + |11> on copy one times |22> on copy two.
    def entry(row, col, g):
        def psi(pair):
            return int(pair == (0, 1)) - int(pair == (1, 0))
        return 2*int(row == col) + g*psi(row)*psi(col)

    def pt(row, col, g):
        a, b = row
        c, d = col
        return entry((a, d), (c, b), g)

    values = []
    for g in (0, Q(1, 12), 2, 3):
        val = sum(pt((i, i), (j, j), g)*pt((2, 2), (2, 2), g)
                  for i, j in product(range(2), repeat=2))
        values.append(Q(val, 8))
    require(values == [1, Q(23, 24), 0, -Q(1, 2)])
    print("SR-2 two-copy controls (Z, unit vector):", *values)
    print("Negative control outside hypothesis: PASS")


def wick():
    # Exact quadrature. Real and imaginary parts of all samples are integers.
    # Radial squared values 0, 1, 4 with weights 1/4, 2/3, 1/12.
    # Four phases integrate each nonzero angular power of order <=3.
    # All intermediate Gaussian integer components stay below 2^53.
    phases = (1, 1j, -1, -1j)
    points = [(0, 12)] + [(z, 8) for z in phases] + [(2*z, 1) for z in phases]
    for p, expected in enumerate((1, 1, 2, 6)):
        require(sum(w*(z*z.conjugate()).real**p for z, w in points)
                == 48*expected)
    m, n = 2, 3
    dim = m*n
    ab = list(product(range(m), range(n)))
    def mat(h, f):
        return [[f(i, j) for j in range(h)] for i in range(h)]

    def square(a):
        h = len(a)
        return mat(h, lambda i, j: sum(a[i][k]*a[k][j] for k in range(h)))

    def tau(a):
        return [[a[k*n+j][i*n+l] for k, l in ab] for i, j in ab]

    def marginal(a, j, l):
        return sum(a[p*n+j][p*n+l] for p in range(m))

    z = mat(dim, lambda i, j: complex((3*i+j*j) % 7 - 3, (i*i+2*j) % 5 - 2))
    r = mat(dim, lambda i, j: z[i][j] + z[j][i].conjugate())
    rr, trr = square(r), tau(square(tau(r)))
    first, second = mat(dim, lambda i, j: 0), mat(dim, lambda i, j: 0)
    for (x, u), (y, v) in product(points, repeat=2):
        g = (x, y)
        def centered(j, l):
            return sum(g[i].conjugate()*g[k]*r[i*n+j][k*n+l]
                       for i, k in product(range(m), repeat=2)) - marginal(r, j, l)
        dr = mat(n, centered)
        dr2 = square(dr)
        for a, (i, j) in enumerate(ab):
            for b, (k, l) in enumerate(ab):
                w = u*v*g[i]*g[k].conjugate()
                first[a][b] += w*dr[j][l]
                second[a][b] += w*dr2[j][l]
    require(rr != trr)  # The crossed contribution is distinguishable.
    for a, (i, j) in enumerate(ab):
        for b, (k, l) in enumerate(ab):
            expected = (i == k)*marginal(rr, j, l) + rr[a][b] + trr[a][b]
            require(first[a][b] == 48**2*r[a][b])
            require(second[a][b] == 48**2*expected)
    print("Complex Wick quadrature (81 samples, two matrix identities): PASS")


if __name__ == "__main__":
    scalar_checks()
    example()
    two_copy()
    wick()
    print("All finite checks passed. No all-copy conclusion from sampling.")
