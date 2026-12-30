"""Small exact checks for formulas in proof.md. No spectral data are used."""

from fractions import Fraction as F
from math import gcd
from itertools import product


def require(test, name):
    if not test:
        raise ValueError(name)


def negative(test, name):
    try:
        require(test, name)
    except ValueError:
        print("Rejected:", name)
        return
    raise RuntimeError("Negative control accepted: " + name)


def indices(a, b):
    g = gcd(a, b)
    return sorted(a * b // (d * d) for d in range(1, g + 1) if g % d == 0)


def example(p):
    squares = {n * n % p for n in range(p)}
    return (2 not in squares and
            all((t*t-4) % p in squares - {0} for t in (-1, 0, 1)) and
            all((t*t-4-8*x*x) % p != 0
                for t, x in product((-1, 0, 1), range(p))))


def check_algebra():
    require(example(13), "modulo 13 obstruction")
    negative(example(7), "replacing 13 by split prime 7 in the obstruction")
    require(indices(25, 25) == [1, 25, 625], "prime square diagonal")
    require(indices(25, 49) == [1225], "distinct prime squares")
    P, Q = (5, 7), (11, 17)
    for p, q, u, v in product(P, Q, P, Q):
        shared = (p == u) + (q == v)
        expansion = indices(p*q, u*v)
        require(len(expansion) == 2**shared, "divisor count")
        root = (1 if p == u else p*u)*(1 if q == v else q*v)
        require(expansion[0] == root, "lowest index")
        require(expansion[-1] == p*q*u*v, "highest index")
    negative(indices(5*11, 5*17) == [5*11*5*17], "dropping shared prime")
    negative(indices(5*11, 11*5) == [5*11*11*5], "allowing reversed pairs")
    # The threshold is one half the number of primes in the block.
    for a in product((F(0), F(1, 2), F(-1), F(2)), repeat=3):
        s = sum(x*x for x in a)
        if s < F(len(a), 2):
            require(abs(sum(x*x-1 for x in a)) >= F(len(a), 2),
                    "common square sum")
    print("Passed: modular example, product indices and deficiency test")


def check_exponents():
    # With k=T^u, Y=T^y, every comparison on each branch is affine.
    # Checking both endpoints therefore certifies the whole interval.
    a, b = F(1, 7), F(1, 3)
    for lo, hi, branch in [(F(0), a, 1), (a, b, 2)]:
        for u in (lo, hi):
            y = (1-u)/6 if branch == 1 else (1+u)/8
            costs = (1-y, 1+u-2*y, (1+u)/2+2*y)
            first, second = (5+u)/6, 3*(1+u)/4
            target = first if branch == 1 else second
            require(a <= y <= F(1, 6), "prime scale")
            require(max(costs) == target == max(first, second), "envelope")
            require(costs[branch-1] == costs[2] == target, "balanced pair")
            require(target == 1-min(F(1, 9)+(b-u)/6, 3*(b-u)/4),
                    "saving for squared norm")
            print(f"Branch {branch}: u={u}, y={y}, squared exponent={target}")
    require(3*(1+F(1, 4))/8 == F(15, 32), "quarter case")
    require(F(3, 2)+b/2 == 2-b == F(5, 3), "fourth moment")
    negative(3*(1+b)/8 < F(1, 2), "strict gain at the endpoint")
    # At the threshold the second term of (16) also reaches degree one.
    negative(1 + b - 2*F(1, 6) < 1, "discarding the rank cost")
    print("Passed: affine exponents and moment arithmetic")


def check_projection():
    # A rank-two orthogonal projection I-uu*/(u*u), with mixed signs.
    u = (1, -2, 2)
    n, rank = len(u), len(u)-1
    den = sum(t*t for t in u)
    P = [[F(i == j) - F(x*y, den) for j, y in enumerate(u)]
         for i, x in enumerate(u)]
    for i, j in product(range(n), repeat=2):
        require(sum(P[i][k]*P[k][j] for k in range(n)) == P[i][j],
                "projection identity")
        require(2*abs(P[i][j]) <= P[i][i]+P[j][j], "positive bound")
    one = sum(abs(x) for row in P for x in row)
    require(sum(x*x for row in P for x in row) == rank, "squared HS norm")
    require(one**2 <= n*n*rank, "entrywise sum")
    negative(one <= n, "omitting the square-root rank in the entrywise sum")
    print("Passed: projection identities")


if __name__ == "__main__":
    check_algebra()
    check_exponents()
    check_projection()
    print("PASS for supplementary checks only. The analytic proof needs review.")
