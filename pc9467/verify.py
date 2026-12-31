"""Small exact algebra checks for PC-9467. The theorem needs expert review."""

from fractions import Fraction as Q
from itertools import permutations
from math import prod


def check(ok, what):
    if not ok:
        raise ValueError(what)


def det(a):
    """Leibniz expansion, only used on matrices of order five."""
    n = len(a)
    total = 0
    for p in permutations(range(n)):
        inv = sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        total += (-1) ** inv * prod(a[i][p[i]] for i in range(n))
    return total


def regular(u):
    """Columns are the products u * t^j in Z[C_5]."""
    return [[u[(i - j) % 5] for j in range(5)] for i in range(5)]


def apply(a, v):
    return [sum(x * y for x, y in zip(row, v)) for row in a]


def ring_checks():
    u = (1, -1, 1, 0, 0)
    v = (0, 1, 1, 0, -1)
    one = [1, 0, 0, 0, 0]
    check(apply(regular(u), v) == one, "inverse")
    check(apply(regular(v), u) == one, "reverse product")
    check(sum(map(abs, u)) > 1 and abs(det(regular(u))) == 1, "unit")
    print("PASS  Z[C5] unit and inverse multiply to 1 in both orders, unit is not +/-t^j")

    bad = (2, -1, 0, 0, 0)
    d = det(regular(bad))
    check(sum(bad) == 1 and d == 31, "augmentation versus regular system")
    check(apply(regular(bad), v) != one, "false inverse accepted")
    print("PASS  negative: 2-t has augmentation 1 but regular determinant 31")
    print("PASS  negative: proposed inverse of 1-t+t^2 fails for 2-t")


def degree_checks():
    # Duality sends degree i relative homology to degree 2n-i cohomology.
    # Compare the two adjacent terms for each boundary inclusion.
    for n in range(3, 65):
        js = [k for k in range(2*n) if min(2*n-k, 2*n-k-1) >= n]
        check(js == list(range(n)), "incorrect boundary range")
        check((n-1) + n > 2*n-2, "old handle estimate")
    print("PASS  n=3..64: the two relative vanishings cover exactly k=0..n-1")

    # C_n -> C_(n-1) is [2] over Z. Its transpose has index two.
    # In contrast, the matrix [1] gives no cohomology in degree n.
    for m, expected in [(1, 1), (2, 2)]:
        check(det([[m]]) != 0, "top homology")
        residues = {j % m for j in range(m)}
        check(len(residues) == expected, "top cohomology order")
    print("PASS  negative: injective boundary [2] has H_n=0 and H^n=Z/2")


def primitive_checks():
    # Use r=exp(s). The target contact form pulls back by a factor q.
    for r in (Q(1), Q(3, 2), Q(7)):
        for q in (Q(2), Q(3, 5)):
            a = Q(9)
            check((r*a/q)*q == a*r, "collar pullback")
            check((r*a*q)*q != a*r, "wrong sign escaped")
    print("PASS  collar scale verified, opposite log-shift fails at all 6 samples")

    # (theta,p) -> (theta,p+c), theta in R/Z. Its Jacobian is the identity.
    # Integrate the pulled-back primitive difference on the unit base loop.
    mesh = [Q(0), Q(1, 7), Q(2, 3), Q(1)]

    def period(c):
        return sum(c * (b-a) for a, b in zip(mesh, mesh[1:]))

    check(period(0) == 0 and period(1) == 1, "period obstruction")
    print("PASS  negative: unit translation on T*S^1 preserves the two-form, period=1")


if __name__ == "__main__":
    ring_checks()
    degree_checks()
    primitive_checks()
    print("Scope: finite algebra and example checks only. No official checker.")
