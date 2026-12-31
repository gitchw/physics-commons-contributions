"""Exact finite consistency checks for PC-91521. Python 3, standard library."""
from fractions import Fraction as Q
from itertools import combinations, product


def require(ok, message):
    if not ok:
        raise ValueError(message)


def det(matrix):
    a = [list(map(Q, row)) for row in matrix]
    result = Q(1)
    for col in range(len(a)):
        pivot = next((i for i in range(col, len(a)) if a[i][col]), None)
        if pivot is None:
            return Q(0)
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            result *= -1
        b = a[col][col]
        result *= b
        for r in range(col + 1, len(a)):
            f = a[r][col] / b
            if f:
                for j in range(col, len(a)):
                    a[r][j] -= f * a[col][j]
    return result


# Axial coordinates in the triangular lattice, with a 60 degree basis.
def dot(u, v):
    x, y = u
    a, b = v
    return x * a + y * b + Q(x * b + y * a, 2)


def gram(points):
    rows = []
    edges = []
    for i, j in combinations(range(len(points)), 2):
        u = tuple(x - y for x, y in zip(points[i], points[j]))
        require(dot(u, u) >= 1, "overlap")
        if dot(u, u) == 1:
            rows.append({i: u, j: tuple(-t for t in u)})
            edges.append((i, j))
    g = [[sum((dot(r[k], s[k]) for k in r.keys() & s.keys()), Q(0))
          for s in rows] for r in rows]
    return edges, g


def minor(g, idx):
    return det([[g[i][j] for j in idx] for i in idx])


def volume_checks():
    # Two adjacent rows of a triangular strip, built from four triangular ears.
    points = [(i, j) for i in range(3) for j in range(2)]
    edges, g = gram(points)
    m = len(edges)
    require(m == 9 and det(g) >= Q(3, 4)**4, "ear minor")
    print("Triangular strip: 6 vertices, 9 rows, Gram determinant", det(g))
    eps = Q(1, 8 * len(points)**2)
    for i in range(m):
        g[i][i] += eps**2
    full = det(g)
    weights = [Q((i + 1)**2, 11) for i in range(m)]
    norm2 = sum(weights[i] * weights[j] * g[i][j]
                for i in range(m) for j in range(m))
    for mask in range(1 << m):
        keep = [i for i in range(m) if mask >> i & 1]
        d = m - len(keep)
        partial = minor(g, keep)
        missing = sum(weights[i] for i in range(m) if i not in keep)
        require(0 < full <= 4**d * partial, "volume ratio")
        # Use the smallest surrogate |W| allowed by (4).
        require(4 * missing**2 * full <= 16**(2*d) * norm2 * partial,
                "deletion inequality")
    print("Deletion inequality: all", 1 << m, "retained sets passed")
    ring = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    edges, wheel = gram([(0, 0)] + ring)
    require(len(edges) == 12 and det(wheel) == 0, "unregularized negative test")
    for i in range(12):
        wheel[i][i] += Q(1, 8 * 7**2)**2
    require(det(wheel) > 0, "regularization")
    print("Negative test: 7-center wheel has zero unpadded volume, positive after padding")
    return ring


def force2(directions, c):
    u = tuple(sum(x * v[j] for x, v in zip(c, directions)) for j in (0, 1))
    return dot(u, u)


def local_checks(ring):
    count = 0
    for directions in combinations(ring, 3):
        # Any triple either has an antipodal pair, is equilateral, or
        # consists of three consecutive rays. Only the last has delta > 0.
        dots = sorted(dot(u, v) for u, v in combinations(directions, 2))
        delta2 = Q(0) if dots[0] == -1 or dots[-1] < 0 else Q(1, 2)
        for c in product(range(-3, 4), repeat=3):
            a = tuple(map(abs, c))
            n2 = sum(x*x for x in c)
            require(force2(directions, a) >= delta2 * n2, "positive cone")
            require(force2(directions, a) <= 16**2 *
                    (force2(directions, c) + delta2*n2), "absolute force")
            count += 1
    print("Degree-three inequality:", count, "signed lattice cases passed")
    c = (1, -1, 1)
    require(force2(ring[:3], c) == 0 and force2(ring[:3], (1, 1, 1)) == 4,
            "signed kernel negative test")
    print("Negative test: without the local term, signed force squared 0 becomes 4")


def window_checks():
    trials = 0
    # Smaller analogues of the bracketing windows, with the same margins.
    for D in range(8, 14):
        M = 2**D
        for j in range(7, D + 1):
            width = M >> j
            w = 2 * width
            delta = [0] * (M // 8 + 2)
            for l in range(M // 32 + 1, 3 * M // 32 + 1):
                first = (l - 1) // width * width + 1
                require(1 <= l-w <= first-width and
                        first+2*width-1 <= l+w-1 <= M//8, "window containment")
                delta[l-w] += 1
                delta[l+w] -= 1
                trials += 1
            overlap = 0
            for change in delta:
                overlap += change
                require(overlap <= 2*w+2, "window overlap")
            require(2*(2*w+2) * 2**j <= 256 * (M//16), "window mean")
    print("Dyadic window containment and overlap:", trials, "slot/depth cases passed")


def grid_check():
    # Three free lines per row/column. Verify the exchanged-label word
    # and all separations between times using the smallest two grids.
    for h in (1, 2):
        times = []
        for r in range(6*h):
            a = 3*r + 1
            b = a + 1
            x = [Q(0), Q(a), Q(a+b)]
            v = [1, 0, -1]
            now = Q(0)
            for expected_pair, target in zip((0, 1, 0), (a, Q(a+b, 2), b)):
                options = sorted(((x[j+1]-x[j])/(v[j]-v[j+1]), j)
                                 for j in (0, 1) if v[j] > v[j+1])
                dt, i = options[0]
                require(dt > 0 and (len(options) == 1 or dt < options[1][0]),
                        "tie or nonpositive time")
                now += dt
                times.append(now)
                require(i == expected_pair and now == target, "cone word")
                x = [y+dt*w for y, w in zip(x, v)]
                v[i], v[i+1] = v[i+1], v[i]
            require(v == [-1, 0, 1], "final velocities")
        require(len(set(times)) == 18*h and 0 < min(times) < max(times) < 18*h,
                "grid endpoints and distinctness")
    print("Square-grid cone words: 18 and 36 distinct hits, respectively")


def constants():
    # Worst case of (4) at s=2, using sqrt(2) < 3/2.
    require((Q(6, 2**10)+Q(1, 32))*12 < 1, "impulse scale")
    require(Q(32, 16) < 3 and Q(1, 2**7) < Q(3, 4)**16, "depth and ratio")
    tail = 32 * 2 * Q(1, 2**14) * 4
    require(tail < 1, "geometric series")
    require(64**2 * 16**3 == 2**24, "grid scale")
    require(12 * Q(3, 2) + 18 == 36, "log volume")
    require(10*2**9 < 2**70 and Q(3, 2)**9 < 2**60, "central estimate")
    require(4*5*16*2 < 2**320, "tails")
    for edge_cost, repairs, base, extra in ((16, 1, 322, (112, 32)),
                                            (42, 7, 738, (784, 224))):
        require(16*edge_cost+64+2 == base, "base")
        require(tuple(16*repairs*x for x in (7, 2)) == extra, "deletion cost")
    print("Constants passed. Rational upper bound for the action series:", tail)


if __name__ == "__main__":
    constants()
    local_checks(volume_checks())
    window_checks()
    grid_check()
    print("PASS: auxiliary tests only. The theorem requires mathematical review.")
