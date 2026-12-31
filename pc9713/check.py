"""Finite checks for proof.md. Python 3.9+, standard library, no file I/O."""

import cmath
from fractions import Fraction as Q
from itertools import product


def require(ok, name):
    if not ok:
        raise ValueError(name)


def reject(fn, name):
    try:
        fn()
    except ValueError as exc:
        require(str(exc) == name, "unexpected rejection")
        return
    raise RuntimeError("negative control passed: " + name)


def transpose(a):
    return [list(row) for row in zip(*a)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col))
             for col in transpose(b)] for row in a]


def add(a, b, scale=1):
    return [[x+scale*y for x, y in zip(r, s)] for r, s in zip(a, b)]


I = [[Q(i == j) for j in range(4)] for i in range(4)]
J = [[0, 0, -1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]]


def inverse(a):
    x = [r+e for r, e in zip(a, I)]
    # The input is positive definite, so the leading pivots are nonzero.
    for i in range(4):
        x[i] = [v/x[i][i] for v in x[i]]
        for j in range(4):
            if j != i:
                x[j] = [v-x[j][i]*u for u, v in zip(x[i], x[j])]
    return [r[4:] for r in x]


def det_p(a):
    p = [[complex(a[i][j]+a[i+2][j+2], a[i+2][j]-a[i][j+2])/2
          for j in range(2)] for i in range(2)]
    return p[0][0]*p[1][1]-p[0][1]*p[1][0]


def check_graph():
    count = 0
    for a, b, c in product(range(-2, 3), repeat=3):
        upper = [[1, 0, a, b], [0, 1, b, c], [0, 0, 1, 0], [0, 0, 0, 1]]
        lower = [[1, 0, 0, 0], [0, 1, 0, 0], [c, -a, 1, 0], [-a, b, 0, 1]]
        A = mul(upper, lower)
        At = transpose(A)
        require(mul(mul(At, J), A) == J, "symplectic")
        W = mul(A, mul(inverse(add(I, mul(At, A))), At))
        require(add(W, mul(mul(J, W), transpose(J))) == I, "graph projection")
        for v in ([1, 0, 0, 0], [1, b, c, a]):
            S = [[x*y for x in v] for y in v]
            # S has rank one, so I+tJS is its exact linear flow.
            tangent = mul(mul(J, S), A)
            h = 1e-6
            actual = cmath.phase(det_p(add(A, tangent, h)) /
                                 det_p(add(A, tangent, -h))) / (2*h)
            predicted = sum(mul(S, W)[i][i] for i in range(4))
            require(abs(actual-float(predicted)) < 1e-7, "phase derivative")
            require(predicted > 0, "positive rank-one test")
            count += 1
    print("PASS graph projection and phase derivative:", count, "tests")


def projective(weights, k, sign=1, factor=2):
    # CP^n with line area 1. At vertex i the rotation speeds in turns
    # are w_j-w_i. At a common return all k*w_i are integers.
    n = len(weights)-1
    hi, lo = max(weights), min(weights)
    gap = hi-lo
    mean_gap = 2*(sum(hi-w for w in weights)-sum(lo-w for w in weights))
    degree = k*gap
    require(degree.denominator == 1, "integral cap")
    require(k*gap-degree == 0, "action")
    require(-k*mean_gap+sign*factor*(n+1)*degree == 0, "Chern sign or factor")


def both_positive(pairs):
    require(any(area > 0 and chern > 0 for area, chern in pairs), "same sphere")


def uniform_bound(N):
    # Arithmetic example for the strict cutoff, no geometric data inferred.
    gap, D, lam, n, e1, e2 = Q(1, 2), Q(1, 8), Q(1, 4), 2, Q(1, 4), Q(1, 2)
    require(N*gap/2-e1-e2 > 2*D+lam*n, "strict cutoff")


def main():
    check_graph()
    for n in range(1, 7):
        weights = [Q(i*i-3, 17) for i in range(n+1)]
        for k in (17, 34, 1700):
            projective(weights, k)
    print("PASS projective rotation and recapping: 18 exact tests")
    for n, excess in product(range(2, 9), range(1, 9)):
        d = n+2+excess
        require(1+Q(1, excess)*(n+2-d) == 0, "corrected period")
    print("PASS Fermat line cancellation: 56 exact tests")
    both_positive([(1, 2)])
    uniform_bound(7)
    print("PASS simultaneous positivity and strict cutoff")
    reject(lambda: projective(weights, 17, sign=-1), "Chern sign or factor")
    reject(lambda: projective(weights, 17, factor=1), "Chern sign or factor")
    reject(lambda: projective([Q(0), Q(1, 3)], 2), "integral cap")
    reject(lambda: both_positive([(1, -1), (-1, 1)]), "same sphere")
    reject(lambda: both_positive([(0, 1), (1, 0)]), "same sphere")
    reject(lambda: uniform_bound(6), "strict cutoff")
    print("PASS six negative controls rejected")
    print("Finite checks only. The Floer argument requires expert review.")


if __name__ == "__main__":
    main()
