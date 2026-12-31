"""Exact supporting checks for PC-91621. Run with python -B check.py."""

from fractions import Fraction as F
from itertools import product


def require(ok, label):
    if not ok:
        raise ValueError(label)


def face_matrix(params):
    # Rows and columns 0+1=2+3, diagonal zero. Five independent entries.
    p, q, b, c, d = params
    e = p + q - b - c - d
    return [[0, p, b, p-b], [q, 0, c, q-c],
            [d, e, 0, d+e], [q-d, p-e, b+c, 0]]


def tensor_value(a, b, sign=-1):
    # a[i][j] = x_i(a_j), b[i][j] = y_i(b_j).
    # Evaluate (1) on the four product terms of T, independently of (6).
    def value(i, j):
        z, w = a[i], b[j]
        return (z[1]*(w[0]+w[1]) + (z[2]-z[1])*w[0]
                + (z[3]-z[1])*w[2])
    return value(0, 2) + sign*value(2, 2) + value(2, 0) + value(1, 1)


def algebra(sign=-1):
    # The identity is bilinear in these two matrices, so bases suffice.
    basis = [face_matrix([int(i == j) for i in range(5)]) for j in range(5)]
    for a, m in product(basis, repeat=2):
        b = [[r[1], r[0], r[3], r[2]] for r in m]
        D = a[2][1] - a[0][3]
        expected = D * (b[2][0]-b[0][2])
        require(tensor_value(a, b, sign) == expected, "crossed sign")
        perm = [2, 3, 0, 1]
        swapped = [[a[i][j] for j in perm] for i in perm]
        require(tensor_value(swapped, b) == -expected, "pair swap")
        require(a[0][2]-a[0][1]-a[2][2]+a[2][1] == D, "derivative")
    # Independent coefficients on a0, a1, a2 and b0, b1, b2.
    for x, y in product(range(3), repeat=2):
        a = [int(i == x) for i in range(3)]
        b = [int(i == y) for i in range(3)]

        def expr(a, b):
            a0, a1, a2 = a
            b0, b1, b2 = b
            a3 = a0+a1-a2
            return a1*(b0+b1)+(a2-a1)*b0+(a3-a1)*b2
        require(expr(a, b) == expr(b, a), "flip")
    for r, s in product((0, 1), repeat=2):
        X = (r, 1-r, s, 1-s)
        vals = []
        for u, v in [(1, 1), (1, 0), (0, 1), (0, 0)]:
            vals.append(X[0]*v-X[2]*v+X[2]*u+X[1]*(1-u))
        require(vals == [X[i] for i in (0, 2, 3, 1)], "corner rule")


def tilt():
    count = 0
    grid = [F(i, 10) for i in range(1, 10)]
    for s, c, d in product(grid, repeat=3):
        if c >= d:
            continue
        t = (1-s)*c+s*d
        m = s*(1-d)/(1-t)
        n = s*d/t
        points = [(1, d), (0, c), (n, 1), (m, 0)]
        weights = [s, 1-s, t, 1-t]
        a = [[w*z for w, (x, y) in zip(weights, points)
              for z in [(1-x, x, 1-y, y)[i]]] for i in range(4)]
        require(a[2][1] == a[0][3], "symmetric convention")
        g = [w*(x-m+m*y/c) for w, (x, y) in zip(weights, points)]
        require(g[0] == g[2] > 0 and g[1] == g[3] == 0, "isolation")
        err = m/g[0]
        require(err == c*(1-d)/((1-s)*c*(1-c)+s*d*(1-d)), "error")
        require(err <= max((1-d)/(1-c), c/d), "uniform bound")
        count += 1
    return count


def disk_sections():
    # Lorentz base in coordinates (mass, horizontal, vertical) with
    # |vertical|^2 <= X(1-X), using X in [0,1]. The projected radius
    # for denominator 1-X+pX is 1/(2 sqrt(p)) at X=1/(1+p).
    for j in [2, 3, 5, 11, 101, 1009]:
        n = j*j
        L, U = F(1, 2*j), F(j, 2)
        k = L/U
        c, d = k/(k+1), k*n/(k*n+F(1, n))
        require(k == F(1, n) and max((1-d)/(1-c), c/d) == k, "disk")
        for p in [F(n), F(1, n)]:
            x = 1/(1+p)
            require(4*p*x*(1-x) == (1-x+p*x)**2, "contact")
    return k


def four_maps():
    # Coordinates of a, b and u in Section 5. Use unnormalized
    # probabilities on f with both signs of eta and both row orders.
    cases = 0
    for i, j, h in product(range(1, 8), range(1, 8), range(1, 8)):
        p, r, s = F(i, 8), F(j, 8), F(h, 8)
        q = 1-p
        eta = min(p*r, p*(1-r), q*s, q*(1-s))/2
        row = [0, 0, 0]
        col = [0, 0, 0]
        for swap, sign in product((0, 1), (1, -1)):
            # First adjusted row uses e or its complement.
            a, b = (0, q) if swap else (p, 0)
            v = [a, b, 0]
            if swap:
                v[0], v[1] = v[1], v[0]
            row = [x+F(y, 2) for x, y in zip(row, v)]
            # First adjusted column uses f or its complement.
            a, b = (p*r, q*s) if sign == 1 else (p*(1-r), q*(1-s))
            v = [a, b, sign*(eta if sign == 1 else -eta)]
            if swap:
                v[0], v[1] = v[1], v[0]
            col = [x+F(y, 2) for x, y in zip(col, v)]
        require(row == [1, 0, 0], "row scaling")
        require(col == [F(1, 2), F(1, 2), 2*eta], "column scaling")
        cases += 1
    return cases


def binary(e, f):
    for measurement in [e, f]:
        require(len(measurement) == 2, "third outcome")
        require(all(min(z) >= 0 for z in measurement), "negative effect")
        require(all(sum(values) == 1 for values in zip(*measurement)), "total")


def reject(label, func, *args):
    try:
        func(*args)
    except ValueError as exc:
        require(str(exc) == label, "wrong negative test")
        print("REJECTED", label)
    else:
        raise ValueError("invalid input passed")


def main():
    algebra()
    print("PASS 25 crossed basis pairs, swaps, derivative, 9 flips, 16 corners")
    print("PASS", tilt(), "rational tilted configurations")
    print("PASS 6 disk sections, final error bound", disk_sections())
    print("PASS", four_maps(), "four-map averages")
    yes = (0, 0, 1, 1)
    no = (1, 1, 0, 0)
    z = (0, 1, 0, 1)
    nz = (1, 0, 1, 0)
    binary([yes, no], [z, nz])
    print("PASS two unit-total binary tests on a square")
    half = [tuple(F(x, 2) for x in row) for row in [yes, no, z, nz]]
    failure = (F(1, 2),)*4
    reject("crossed sign", algebra, 1)
    reject("third outcome", binary, half[:2]+[failure], half[2:]+[failure])
    reject("total", binary, half[:2], half[2:])
    reject("negative effect", binary, [(-1,), (2,)], [z, nz])
    print("PASS supporting checks only. Expert review required.")


if __name__ == "__main__":
    main()
