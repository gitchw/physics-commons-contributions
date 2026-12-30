"""Exact finite checks for PC-14345. The proof in proof.md is analytic."""
from fractions import Fraction as F
from math import gcd


def require(ok, label):
    if not ok:
        raise ValueError(label)


def reject(bad, label):
    try:
        bad()
    except ValueError:
        print("Rejected:", label)
        return
    raise RuntimeError("negative control accepted: " + label)


def grid_variance(q, beta):
    # In turns, the arc is centered at zero. Its endpoints and every
    # translated/reflected endpoint must lie on the partition boundaries.
    n = 8 * q
    endpoint = n * beta / 2
    require(endpoint.denominator == 1, "unresolved endpoint")
    bound = 2 * int(endpoint)
    total = F()
    for j in range(n):
        # Midpoints in units of 1/(2*n). Count all dihedral images.
        hits = 0
        for sign in (-1, 1):
            for k in range(q):
                x = (sign * (2 * j + 1) + (2 * n // q) * k) % (2 * n)
                hits += min(x, 2 * n - x) < bound
        total += (F(hits, 2 * q) - beta) ** 2
    return total / n


def check_grid(q, beta, value):
    require(grid_variance(q, beta) == value, "grid covariance")


def check_gap(q, p):
    # Test all nonzero residues using modular arithmetic.
    for m in range(1, q):
        residues = [(m * z) % q for z in p]
        require(max(min(r, q - r) for r in residues) >= 1, "gap")


# Integer pairs encode complex Gaussian integers without rounding.
def add(z, w):
    return z[0] + w[0], z[1] + w[1]


def mul(z, w):
    return z[0] * w[0] - z[1] * w[1], z[1] * w[0] + z[0] * w[1]


def scale(k, z):
    return k * z[0], k * z[1]


def dot(z, w):
    return z[0] * w[0] + z[1] * w[1]


def energy(m, lam, spectral_sign=1):
    # One periodic spatial Fourier mode exp(i*(6*x+8*y)).
    # P_+ and P_- have multipliers 4+3i and -4+3i respectively.
    coeff = {j: ((j * j + 2) % 7 - 3, (3 * j + 4) % 11 - 5)
             for j in range(-5, 6)}

    def v(j):
        return coeff.get(j, (0, 0))

    def up(j):
        return mul((4, 3), v(j))

    def ilam(j):
        return mul((0, lam), v(j))

    rhs = 0
    for j in range(m + 1, 7):
        a, b = up(j - 1), mul((-4, 3), v(j + 1))
        d = add(add(a, b), scale(-1, ilam(j)))
        rhs += 4 * dot(d, add(a, scale(-1, b)))
    rhs += spectral_sign * 4 * dot(ilam(m + 1), up(m))
    lhs = 100 * sum(dot(v(j), v(j)) for j in (m, m + 1))
    require(lhs == rhs, "energy identity")


def main():
    for q in (1, 2, 3, 4, 5, 6, 7, 8, 11, 13):
        check_grid(q, F(1, 2 * q), F(1, 4 * q * q))
        check_grid(q, F(1, 4), F((0, 3, 4, 3)[q % 4], 16 * q * q))
    print("Passed: exact arc variances, 10 denominators, 2 arcs each")
    for q, p in ((3, (0, 1, 2)), (6, (0, 2, 3)), (15, (0, 3, 5))):
        require(gcd(q, *p) == 1, "primitivity")
        check_gap(q, p)
    print("Passed: simultaneous gaps, including composite denominators")
    for m in range(-7, 8):
        for lam in (-31, 0, 2, 100003):
            energy(m, lam)
    print("Passed: equation (5), 15 cuts and 4 frequencies")
    require(-F(1, 8) + F(1, 24) == -F(1, 12), "Corollary 2")
    power = 4 + 3 * 15 + F(1, 2) - F(512, 8)
    require(power == -F(29, 2) and power < -13, "Corollary 3")
    print("Passed: exponents -1/12 and -29/2 before logarithmic losses")
    reject(lambda: check_grid(4, F(1, 4), F(3, 16 * 4**2)),
           "odd-denominator coefficient at q=4")
    reject(lambda: check_gap(6, (0, 2, 4)), "imprimitive grid at q=6")
    reject(lambda: energy(0, 2, -1), "reversed spectral sign")
    print("Finite checks only. No verification of infinite-time mixing.")


if __name__ == "__main__":
    main()
