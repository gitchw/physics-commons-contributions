"""Exact integrals for three sites on the unit flat torus. No floating point."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product


@lru_cache(maxsize=65536)
def segment(a, b, c, d):
    """Integral of the max of the lines with endpoint values (0,a,b), (0,c,d)."""
    left, right = (0, a, b), (0, c, d)
    p, q = max(left), max(right)
    i, j = left.index(p), right.index(q)
    chord = F(p + q, 2)
    if i == j:
        return chord
    A, B = q - right[i], p - left[j]
    if A * B == 0:
        return chord
    k = 3 - i - j
    C, D = p - left[k], q - right[k]
    Z = A * B - A * C - B * D
    answer = chord - F(A * B, 2 * (A + B))
    if Z > 0:
        answer += F(Z**2, 2 * (A + B) * (A + C - D) * (B + D - C))
    return answer


def positive_part(offset, widths):
    """Mean positive part of offset + sum(widths[i] * U_i), for unit uniforms."""
    degree = len(widths) + 1

    def diff(z, steps):
        if not steps:
            return max(0, z) ** degree
        h = steps[0]
        return (diff(z + h, steps[1:]) - diff(z, steps[1:])) / h

    return diff(offset, widths) / (1, 2, 6, 24)[len(widths)]


def rank_one(a, b, rows):
    """Upper envelope of three lines in one scalar random variable."""
    x, y = rows[0]
    slopes, offsets = (0, x, y), (0, a, b)
    steps = tuple(F(z, x) if x else F(t, y)
                  for z, t in rows if (z, t) != (0, 0))
    hull = []
    for j in sorted(range(3), key=lambda i: (slopes[i], offsets[i])):
        if hull and slopes[hull[-1][0]] == slopes[j]:
            hull.pop()
        while hull:
            i, start = hull[-1]
            cut = F(offsets[i] - offsets[j], slopes[j] - slopes[i])
            if start is None or cut > start:
                break
            hull.pop()
        hull.append((j, cut if hull else None))
    i = hull[0][0]
    result = offsets[i] + slopes[i] * sum(steps) / 2
    for j, cut in hull[1:]:
        result += (slopes[j] - slopes[i]) * positive_part(-cut, steps)
        i = j
    return result


def average(a, b, rows):
    """Cube mean of max(0, a+x.t, b+y.t), with rows[i]=(x_i,y_i)."""
    if a + sum(max(x, 0) for x, y in rows) <= 0 and b + sum(
            max(y, 0) for x, y in rows) <= 0:
        return F(0)
    if a + sum(min(x, 0) for x, y in rows) >= 0 and a - b + sum(
            min(x - y, 0) for x, y in rows) >= 0:
        return F(2 * a + sum(x for x, y in rows), 2)
    if b + sum(min(y, 0) for x, y in rows) >= 0 and b - a + sum(
            min(y - x, 0) for x, y in rows) >= 0:
        return F(2 * b + sum(y for x, y in rows), 2)
    n = len(rows)
    x, y = rows[0]
    if n == 1:
        return segment(a, b, a + x, b + y)
    if x == y == 0:
        return average(a, b, rows[1:])
    for j in range(1, n):
        z, t = rows[j]
        det = x * t - y * z
        if det:
            # Concurrent point has coordinates s/det, h/det, others zero.
            s, h = b * z - a * t, a * y - b * x
            rest = rows[:j] + rows[j + 1:]
            total = (s * average(a, b, rows[1:])
                     + (det - s) * average(a + x, b + y, rows[1:])
                     + h * average(a, b, rest)
                     + (det - h) * average(a + z, b + t, rest))
            if n == 3:
                xx, yy = rows[3 - j]
                total += det * average(a + xx, b + yy, (rows[0], rows[j]))
            return total / ((n + 1) * det)
    return rank_one(a, b, rows)


@lru_cache(maxsize=8192)
def sections(row):
    """Antipodal intervals. Values use a scale factor of 4*m**2."""
    m = sum(row)
    a, b, _ = row

    def at(x):
        def q(y):
            return (2 * (y % m) - m) ** 2
        return q(x) - q(x - a), q(x) - q(x - a - b)

    parts = []
    for s, t in ((0, a), (a, a + b), (a + b, m)):
        if t > s:
            x, y = at(s)
            X, Y = at(t)
            parts.append((t - s, x, y, (X - x, Y - y)))
    return parts


def validate(V):
    if len(V) != 3 or any(len(row) != 3 for row in V):
        raise ValueError("Expected three gap triples")
    if any(type(a) is not int or a < 0 for row in V for a in row):
        raise ValueError("Expected nonnegative integers")
    m = sum(V[0])
    if not m or any(sum(row) != m for row in V):
        raise ValueError("Expected a common positive denominator")
    return m


def energy(V):
    m = validate(V)
    gain = F(0)
    for (u, x, y, r), (v, z, t, s), (w, p, q, h) in product(
            *(sections(row) for row in V)):
        gain += u * v * w * average(x + z + p, y + t + q, (r, s, h))
    if type(gain) is not F:
        raise ArithmeticError("Loss of rational arithmetic")
    return F(1, 4) - gain / (4 * m**5)


def lower(V):
    """Optional fast lower bound by a diamond contained in the square."""
    m = validate(V)
    X, Y, H = sorted(V, key=min)
    if not min(H):
        return F(0)
    total = F(0)
    for j in range(3):
        x, y, u = X[j-1], Y[j-1], H[j-1]
        r, s, v = X[j], Y[j], H[j]
        M = u + v
        X0, Y0 = x * (m - x), y * (m - y)
        N = v * (X0 + Y0) + u * (r * (m - r) + s * (m - s)) - u * v * M
        L = v * (m - 2 * x) - u * (m - 2 * r)
        P = v * (m - 2 * y) - u * (m - 2 * s)
        R = m * M
        W = min(2 * N, m * (R - max(abs(L), abs(P))))
        total += F(u**4 + 2 * m*m * u*u - X0**2 - Y0**2, 12 * u)
        if W > 0:
            total += F(M * W**4, 192 * u * v * (R*R - L*L) * (R*R - P*P))
    return total / m**3
