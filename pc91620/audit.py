"""Check the two resonances by exact interpolation. Standard library only."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import subprocess
import sys


def matrix(entry):
    return [[entry(i, j) for j in range(8)] for i in range(8)]


def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col) if x and y) for col in cols]
            for row in a]


def add(a, b, scale=1):
    return matrix(lambda i, j: a[i][j] + scale*b[i][j])


def direct(a, d, f, c, u):
    """Diagonalize the free generator and solve the Frobenius gauge equations."""
    v = [0]*4 + [2, 2, -2, -2]
    zero = matrix(lambda i, j: 0)
    eye = matrix(lambda i, j: int(i == j))
    # V = [[I,I],[0,Z]], W = inverse of V.
    V = matrix(lambda i, j: int(i % 4 == j % 4) if i < 4 else v[i]*eye[i][j])
    W = matrix(lambda i, j: eye[i][j] if j < 4 else
               Q((1 if i >= 4 else -1)*int(i % 4 == j-4), v[j]))
    if mul(V, W) != eye:
        raise ArithmeticError("basis")
    H = [[a, 0, d, c], [0, Q(3, 2), c, f],
         [d, c, a, 0], [c, f, 0, Q(3, 2)]]
    S = matrix(lambda i, j: H[i-4][j] if i >= 4 > j else 0)
    R = mul(mul(W, S), V)
    Ginv = matrix(lambda i, j: (0 if j < 4 else -1) * int(j % 4 == (i ^ 2))
                  if i < 4 else (1 if j < 4 else -v[i])*int(j % 4 == ((i-4) ^ 2)))
    coeff = [0, 1, 1, 1-u, 1-2*u]
    P, N, L = [eye], [zero], [zero]
    result = []
    for n in range(1, 5):
        rhs = zero
        for k in range(1, n+1):
            rhs = add(rhs, mul(R, P[n-k]), coeff[k])
        for k in range(1, n):
            rhs = add(rhs, mul(P[n-k], N[k]), -1)
        gap = matrix(lambda i, j: n-v[i]+v[j])
        N.append(matrix(lambda i, j: 0 if gap[i][j] else rhs[i][j]))
        P.append(matrix(lambda i, j: Q(rhs[i][j], gap[i][j]) if gap[i][j] else 0))
        # L = P N P^{-1} in the free eigenbasis.
        value = N[n]
        for k in range(1, n):
            value = add(add(value, mul(P[n-k], N[k])), mul(L[k], P[n-k]), -1)
        L.append(value)
        tensor = mul(mul(V, value), mul(W, Ginv))
        if tensor != [list(row) for row in zip(*tensor)]:
            raise ArithmeticError("symmetry")
        if n == 2:
            result.extend(144*y for row in tensor for y in row)
        if n == 4:
            result.extend(144*tensor[i][j] for i in (4, 5) for j in (4, 5))
    return result


def run(executable):
    data = subprocess.check_output([str(Path(executable).resolve()), "--startup"],
                                   text=True).splitlines()
    nodes = {v for v in product(range(5), repeat=5) if sum(v) <= 4}
    if len(data) != len(nodes) or len(nodes) != 126:
        raise ArithmeticError("incomplete interpolation grid")
    for line in data:
        row = list(map(int, line.split()))
        point = tuple(row[:5])
        nodes.remove(point)
        reference = direct(*point)
        if row[5:] != reference:
            raise ArithmeticError(f"resonance mismatch at {point}")
    altered = row[5:]
    altered[-1] += 1
    if altered == reference:
        raise ArithmeticError("altered startup accepted")
    print("PASS exact Frobenius check: 126 nodes x 68 entries")
    print("PASS negative control: altered fourth-order coefficient rejected")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python -B audit.py PATH_TO_CHECK")
    run(sys.argv[1])
