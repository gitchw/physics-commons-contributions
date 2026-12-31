"""Cross-check the numerical certificate with alternative interval primitives.

The traversal and contraction schedule come from check.py. This file changes
the arithmetic and computes the gains with unrounded original-coordinate
Jacobian products. Run as a separate process with python -B audit.py.
"""
from math import isqrt
import check as C

D = 2**70
require = C.require


def product(x, y):
    terms = [a*b for a in x for b in y]
    return min(terms), max(terms)


def mul(x, y):
    a, b = product(x, y)
    return a // D, (b+D-1) // D


def scale(x, n, m):
    require(n > 0 and m > 0, "sign")
    return x[0]*n // m, (x[1]*n + m-1) // m


def div(x, y):
    require(y[0]*y[1] > 0, "zero divisor")
    data = [divmod(a*D, b) for a in x for b in y]
    return min(q for q, r in data), max(q+bool(r) for q, r in data)


def square(x):
    candidates = [n*n for n in x]
    if x[0] <= 0 <= x[1]:
        candidates.append(0)
    return min(candidates) // D, (max(candidates)+D-1) // D


def roots(x, y):
    if y[1] < 0:
        raise C.Empty
    lo, hi = isqrt(max(0, y[0])*D), isqrt(y[1]*D)+1
    options = [(max(x[0], l), min(x[1], h)) for l, h in ((-hi, -lo), (lo, hi))
               if max(x[0], l) <= min(x[1], h)]
    if not options:
        raise C.Empty
    return min(l for l, h in options), max(h for l, h in options)


def check_seed():
    x, u = C.seed()
    require(len(x) == len(u) == 34, "window")
    require(14*143**2 > 10*100**2 + 13*143*100, "orbit root")
    require(2*(11*11 + 30) < 28*11, "mark radius")
    for i in range(-11, 23):
        if i == 0:
            require(x[i] == (-D//2, D//2) and u[i] == (D, D), "mark")
            continue
        require(x[i][0]*100 <= -143*D and x[i][1]*100 >= 143*D, "orbit")
        require(u[i][0] == -u[i][1] and u[i][1] > 0, "radius")
        if i > 0:
            require(u[i][1]*10**i >= D*11**i, "future")
        else:
            require(u[i][1]**2 * 3**(-i) >= D**2 * 10**(-i), "past")


def mm(left, right):
    def entry(i, j):
        l, h = product(left[i][0], right[0][j])
        p, q = product(left[i][1], right[1][j])
        return l+p, h+q
    return [[entry(i, j) for j in (0, 1)] for i in (0, 1)]


def full_gain(x):
    # In the H coordinates the second basis vector maps to (1,0)
    # at step 1. Accumulate DH at step i on the left, starting at i=0.
    I, O = (1, 1), (0, 0)
    matrix = [[I, O], [O, I]]
    denominator, best = 1, 0
    for i in range(22):
        jac = [[(-28*x[i][1], -28*x[i][0]), (10*D, 10*D)],
               [(3*D, 3*D), O]]
        matrix = mm(jac, matrix)
        denominator *= 10*D
        l, h = matrix[0][1]
        best = max(best, max(l, -h)*D // denominator)
    return best


def check_identity():
    # Check both signs on nonsymmetric examples by direct matrix algebra.
    for a, b, c, d in ((2, -3, 1, -1), (-7, 4, 3, 6), (3, -12, 2, -5)):
        total = [0, 0]
        for sign in (-1, 1):
            # The first column of adj(I-sign*M) in original coordinates.
            v, w = 1-sign*d, sign*c
            det = 1-sign*(a+d)+a*d-b*c
            require((1-sign*a)*v-sign*b*w == det, "adjugate first row")
            require(-sign*c*v+(1-sign*d)*w == 0, "adjugate second row")
            total[0] += v
            total[1] += w
        require(total == [2, 0], "adjugate sum")


def main():
    check_seed()
    check_identity()
    C.mul, C.div, C.scale, C.square, C.roots = mul, div, scale, square, roots
    cells, nodes, removed = C.search()
    counts, area, gain = C.verify(cells, nodes, removed)
    require(area == 27348650715417190721896552482001991, "area replay")
    require(gain == 1350824836335738309545706, "impulse replay")
    for x, s, w in cells:
        require(full_gain(x) >= C.impulse(x), "Jacobian comparison")
        for j in range(1, 23):
            # At least one residue class has disjoint coordinate intervals.
            require(any(max(x[i][0] for i in range(k, 23, j)) >
                        min(x[i][1] for i in range(k, 23, j))
                        for k in range(-11, -11+j)), "periodic overlap")
    print("Alternative interval primitives matched the tree and totals")
    print("Original-coordinate Jacobian products and lag checks passed", len(cells))
    print("PASS (arithmetic cross-check with shared traversal)")


if __name__ == "__main__":
    main()
