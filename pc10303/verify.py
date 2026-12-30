"""Exact finite checks for PC-10303. Standard library only, Python 3.10+."""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod


def require(test, message):
    if not test:
        raise ValueError(message)


def check_root(k, p, z):
    require(p > 1 and all(p % d for d in range(2, isqrt(p)+1)), "modulus")
    require(pow(z, k, p) == 1 and all(pow(z, d, p) != 1 for d in range(1, k)),
            "order")


def multipliers(k, p, z, r):
    check_root(k, p, z)
    require(0 < r < k and gcd(r, k) == 1, "angle")

    def cot(n):  # cot(nt)/i
        x = pow(z, r*n, p)
        return (x+1)*pow(x-1, -1, p) % p

    def d(n):
        return (cot(1)-n*cot(n)) % p

    return cot, d


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]])
               for j, x in enumerate(a[0]))


CASES = (
    (14, 29, 4, (1, 3, 5), 24),
    (16, 17, 3, (1, 3, 5), 1),
    (18, 19, 2, (1, 5, 7), 10),
    (20, 41, 2, (1, 3, 7), 35),
    (24, 73, 7, (1, 5, 7), 42),
    (30, 31, 3, (1, 7, 11), 2),
    (15, 31, 7, (1, 2), 5),
)


def certificate(k, p, z, indices, expected):
    size = 2 if k % 2 else 3
    require(len(indices) == size, "row count")
    rows = []
    for r in indices:
        _, d = multipliers(k, p, z, r)
        m = k//2
        x, y, w = [d(a)*d(k-a) % p for a in (m, m-1, m-2)]
        rows.append([x, y] if size == 2 else [x*y, x*w, y*w])
    result = det(rows) % p
    require(result != 0, "singular")
    require(result == expected, "determinant")
    return result


def small_cases():
    primes = (2, 3, 5, 7)
    ks = []
    for powers in product(range(5), range(3), range(2), range(2)):
        k = prod(p**e for p, e in zip(primes, powers))
        phi = prod((p-1)*p**(e-1) for p, e in zip(primes, powers) if e)
        if k >= 11 and phi <= 8:
            ks.append(k)
    require(sorted(ks) == sorted([12]+[row[0] for row in CASES]), "coverage")
    print("Small totients:", sorted(ks))
    for case in CASES:
        print("k=%d p=%d z=%d r=%s determinant=%d" %
              (*case[:4], certificate(*case)))


def controls():
    tests = [
        ((14, 29, 1, (1, 3, 5), 24), "order"),
        ((14, 29, 4, (1, 2, 5), 24), "angle"),
        ((14, 29, 4, (1, 3, 3), 24), "singular"),
        ((14, 29, 4, (1, 3, 5), 23), "determinant"),
        ((14, 27, 4, (1, 3, 5), 24), "modulus"),
    ]
    for test, reason in tests:
        try:
            certificate(*test)
        except ValueError as exc:
            require(str(exc) == reason, "wrong rejection")
        else:
            raise ValueError("bad witness accepted")
    print("Rejected:", ", ".join(reason for _, reason in tests))


def regression():
    require(-Fraction(1, 864)+Fraction(1, 1440) == -Fraction(1, 2160), "order five")
    # In (1), the quadratic part for the n=2 mode gives tan(t)^2 through t^4.
    require(Fraction(1, 6)+16*(-Fraction(4, 1920)+Fraction(72, 2160))
            == Fraction(2, 3), "order five vs mode 2")
    for a in range(2, 10):
        for b in range(2, 10):
            c = -a-b
            require(sum(Fraction(k*k, i*j) for i, j, k in
                        [(a, b, c), (b, c, a), (c, a, b)]) == 3, "pole four")
    print("Order-five coefficients and cyclic cubic identity passed")
    # At cutoff 9, compare the unsymmetrized forcing in section 4
    # with the convolution, for every ordered pair after adding its swap.
    count = 0
    for k, p, z in [(11, 23, 2), (12, 13, 2), (13, 53, 10),
                    (14, 29, 4), (15, 31, 7), (16, 17, 3)]:
        for r in range(1, k):
            if gcd(k, r) != 1:
                continue
            y, d = multipliers(k, p, z, r)
            for a in range(k-9, 10):
                b = k-a
                lhs = (b*d(a)*(y(1)+b*y(a))+a*d(b)*(y(1)+a*y(b)))
                require((lhs-k*d(a)*d(b)) % p == 0, "quartic forcing")
                count += 1
    print("Quartic forcing checks at N=9:", count)


def exploratory_rank():
    """Reproduce the discarded quadratic + cubic test in the work log."""
    p = 1000003
    require(all(p % j for j in range(2, isqrt(p)+1)), "test modulus")
    pivots = {}
    n = 8
    for c in range(1, 26):
        y = {1: c}
        for j in range(2, n+1):
            if (c+y[j-1]) % p == 0:
                break
            y[j] = (c*y[j-1]-1)*pow(c+y[j-1], -1, p) % p
        if n not in y:
            continue
        y.update({-i: -x for i, x in y.items()})
        d = {i: (c-i*x) % p for i, x in y.items()}
        row = [d[j]**2 % p for j in range(2, n+1)]
        # Symmetrized cubic columns, ignoring multiplicity scalings.
        for m in range(4, n+1):
            for a in range(2, m//2+1):
                b, l = m-a, -m
                x = -c*d[a]*d[b]*d[l]
                for i, j, k in ((a, b, l), (b, l, a), (l, a, b)):
                    x += d[i]*d[j]*(-1+c*k*(y[i]+y[j])+k*k*y[i]*y[j])
                row.append(x % p)
        for j in range(len(row)):
            if row[j] == 0:
                continue
            if j in pivots:
                row = [(a-row[j]*b) % p for a, b in zip(row, pivots[j])]
            else:
                pivots[j] = [x*pow(row[j], -1, p) % p for x in row]
                break
    require((len(pivots), len(row)) == (14, 16), "exploratory sample")
    print("Exploratory N=8 sample rank: 14/16 (unused in proof)")


if __name__ == "__main__":
    small_cases()
    controls()
    regression()
    exploratory_rank()
    print("PASS: finite arithmetic only")
