"""Small exact algebra checks for PC-91356. Python 3 standard library only.

These checks do not verify the analytic argument or certify minimality.
The polynomial checks use more distinct values in each variable than
its separate degree. All computations use integers after clearing factors.
"""

from itertools import combinations, permutations, product


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def link(reverse_one=False):
    # Orient triangles as the boundary of [0,1,2,3].
    sites = range(4)
    pairs = list(combinations(sites, 2))
    incidence = {pair: [] for pair in pairs}
    for missing in sites:
        tri = tuple(j for j in sites if j != missing)
        sign = (-1) ** missing
        if reverse_one and missing == 0:
            sign *= -1
        for i, j in zip(tri, tri[1:] + tri[:1]):
            incidence[tuple(sorted((i, j)))].append(sign if i < j else -sign)
    return all(sorted(col) == [-1, 1] for col in incidence.values())


def characteristic(x, wrong=False):
    # det(x I - adjacency) by permutations. The two polynomials are
    # of degree <= 4, so five distinct input values determine equality.
    total = 0
    for p in permutations(range(4)):
        inversions = sum(p[i] > p[j] for i, j in combinations(range(4), 2))
        term = (-1) ** inversions
        for i, j in enumerate(p):
            term *= x if i == j else -1
        total += term
    return total == (x - 3) * (x + (-1 if wrong else 1)) ** 3


def polar(wrong=False):
    # U, P, H are u, u', u''.  q = 1/r and m = mu^2.
    # Compare squared Laplacian minus squared Hessian with q times
    # the radial derivative of the proposed endpoint expression.
    # Separate degrees in U, P, H, q, m are <= 2, 2, 2, 4, 2.
    vals = (-1, 0, 1)
    for U, P, H, q, m in product(vals, vals, vals, range(1, 6), (0, 1, 4)):
        trace = H + P*q - m*U*q*q
        norm2 = H*H + 2*m*(P*q - U*q*q)**2 + (P*q - m*U*q*q)**2
        sign = 1 if wrong else -1
        derivative = (
            2*P*H
            + sign*2*m*((P*P + H*U)*q - P*U*q*q)
            + m*(2*U*P*q*q - 2*U*U*q**3)
        )
        if trace**2 - norm2 != q*derivative:
            return False
    return True


def flux(wrong=False):
    # w = a + bp. Here bp=b.p, l=s.p and bs=b.s.
    # All separate degrees <= 1 in a, bp, l, bs.
    for a, bp, l, bs in product((1, 2), (0, 1), (0, 1), (0, 1)):
        w = a + bp
        div = -3*w*l - 2*(bs - bp*l)
        coef = w + (-2 if wrong else 2)*a
        if div != -coef*l - 2*bs:
            return False
        # Twice the f^2 coefficient after multiplying by w^3.
        if w - coef != -2*a:
            return False
    return True


def main():
    checks = (
        ("oriented link incidence", link),
        ("K4 characteristic polynomial",
         lambda wrong: all(characteristic(i, wrong) for i in range(5))),
        ("polar boundary identity", polar),
        ("flux and potential coefficient", flux),
    )
    for name, test in checks:
        require(test(False), name)
        require(not test(True), "negative control escaped for " + name)
        print("PASS", name, "| rejected altered sign")
    print("Auxiliary algebra only. No numerical threshold or theorem verdict.")


if __name__ == "__main__":
    main()
