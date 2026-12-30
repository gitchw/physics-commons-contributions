"""Integer certificate for the PC-91392 prefactor."""

import sys
from pathlib import Path
from fractions import Fraction as F
from math import comb, lcm, isqrt
from functools import lru_cache
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

N, M, K = 10, 10, 7
P0, J0 = -16, -14
D = 1 << 46
G = 1 << 33
U = 10**24


def need(test, reason):
    if not test:
        raise ValueError(reason)


def knots(p):
    end = min(2 * p - 1, -2)
    first = [0] + [G >> -j for j in range(end, 0)]
    return first + [G - x for x in first[-2::-1]]


def checked(c, p):
    need(
        c.dtype == np.int64 and c.shape == (len(knots(p)) - 1, K + 1, N + 1, M + 1),
        "shape",
    )
    need((c[0, :, 0] == 0).all() and (c[-1, :, -1] == 0).all(), "boundary")
    need(np.array_equal(c[:-1, :, -1], c[1:, :, 0]), "continuity")
    need((abs(c.astype(object)) <= 10 * D).all(), "coefficient overflow")
    return c.astype(object)


@lru_cache(None)
def gram(n):
    d = lcm(*(comb(2 * n, i) for i in range(2 * n + 1)))
    g = np.array(
        [
            [comb(n, i) * comb(n, j) * (d // comb(2 * n, i + j)) for i in range(n + 1)]
            for j in range(n + 1)
        ],
        dtype=object,
    )
    return g, (2 * n + 1) * d


def norms(r, scale):
    # exact integral of the square over the unit box of each cell
    z = r
    den = scale**2
    for ax in range(1, r.ndim):
        g, d = gram(r.shape[ax] - 1)
        z = np.moveaxis(np.moveaxis(z, ax, -1) @ g, -1, ax)
        den *= d
    s = (z * r).sum(axis=tuple(range(1, r.ndim)))
    need(all(type(t) is int and t >= 0 for t in s), "integer squared norms")
    return [F(isqrt(t * U * U // den) + 1, U) for t in s]


def mul(z, ax, a=1, b=1):
    # Multiply by a(1-u)+bu, returning coefficients times the new degree.
    n = z.shape[ax]
    w = np.moveaxis(z, ax, 0)
    y = np.zeros((n + 1,) + w.shape[1:], dtype=object)
    for i in range(n):
        y[i] += w[i] * ((n - i) * a)
        y[i + 1] += w[i] * ((i + 1) * b)
    return np.moveaxis(y, 0, ax)


def residual(p, j, c):
    # Numerator of (cell width) times the differential residual
    x = np.array(knots(p), dtype=object)[:, None, None, None]
    d = np.diff(x, axis=0)
    b = G >> -j
    a = G >> -p
    need(((a * a % d) == 0).all(), "nonintegral scale")
    dt = np.diff(c, axis=3) * M
    dx = np.diff(c, axis=2) * N
    dxx = np.diff(dx, axis=2) * (N - 1)
    t1 = d * mul(mul(dt, 3, 1, 2), 1) * (N * (N - 1))
    x1 = mul(x[:-1] * mul(dx, 2) + d * mul(dx, 2, 0, 1), 1)
    h1 = b * mul(mul(dx, 2), 1, 1, 2)
    low = t1 + (x1 - h1) * ((N - 1) * M)
    diff = mul(mul(mul(dxx, 2), 2), 1)
    num = mul(mul(low, 3), 3) - (a * a // d) * mul(mul(diff, 3, 1, 2), 3, 1, 2) * M
    return num, G * D * (K + 1) * N * (N - 1) * M * (M + 1) * (M + 2)


def weight(a, b, left, right):
    sep = max(b - right, left - 2 * b, 0)
    bound = 1 / (2 * a)
    if sep >= 64 * a:
        bound = min(bound, 16 * a / (sep * sep) + bound / 2**21)
    return bound


def half_split(t):
    # Both halves, scaled by 2**N
    v = t
    la = []
    ra = []
    for i in range(N + 1):
        la.append(v[:, 0] * (1 << (N - i)))
        ra.append(v[:, -1] * (1 << (N - i)))
        v = v[:, 1:] + v[:, :-1]
    return np.stack(la, axis=1), np.stack(ra[::-1], axis=1)


def restrict(t, p):
    # Split new cells to meet the preceding dyadic grid
    old = set(knots(p - 1))
    new = knots(p)
    need(set(new) <= old, "nested grid")

    def descend(z, u, v, i):
        if (u + v) // 2 in old and v - u > 1:
            need((u + v) % 2 == 0 and i > 0, "grid depth")
            a, b = half_split(z)
            yield from descend(a, u, (u + v) // 2, i - 1)
            yield from descend(b, (u + v) // 2, v, i - 1)
        else:
            yield z * (1 << (N * i))

    out = []
    for z, u, v in zip(t, new, new[1:]):
        out.extend(descend(z, u, v, 2))
    need(len(out) == len(old) - 1, "subdivision")
    return np.stack(out)


def l1(z):
    return F(abs(z).sum(), z.size)


def assess(c, p, j, prev):
    need((prev is None) == (p == P0), "missing or extra trace")
    a, b = F(2) ** p, F(2) ** j
    x = [F(u, G) for u in knots(p)]
    d = [y - x0 for x0, y in zip(x, x[1:])]
    mass = a * sum(w * F(v.sum(), D * v.size) for w, v in zip(d, c))
    # The cell width is incorporated into num/scale before taking its norm.
    num, scale = residual(p, j, c)
    bulk = sum(weight(a, b, u, v) * q for u, v, q in zip(x, x[1:], norms(num, scale)))
    grad = 0
    # The gradient term uses the average absolute Bernstein coefficients.
    for i in range(len(d) - 1):
        need((1 / d[i]).denominator == (1 / d[i + 1]).denominator == 1, "width")
        u = (c[i, :, -1] - c[i, :, -2]) * (1 / d[i]).numerator
        v = (c[i + 1, :, 1] - c[i + 1, :, 0]) * (1 / d[i + 1]).numerator
        grad += l1(u - v) * N * a / (2 * D)
    if prev is None:
        jump = sum(w * l1(z - D) for w, z in zip(d, c[:, :, :, 0])) / (2 * a * D)
    else:
        z = restrict(c[:, :, :, 0], p) - prev * (1 << (2 * N))
        jump = sum(
            q * F(w, G)
            for q, w in zip(
                norms(z, D << (2 * N)),
                [v - u for u, v in zip(knots(p - 1), knots(p - 1)[1:])],
            )
        ) / (2 * a)
    if p == 0:
        jump += sum(w * l1(z) for w, z in zip(d, c[:, :, :, -1])) / (4 * D)
    return np.array([mass, bulk, grad, jump], dtype=object) * F(2) * b


def run_one(j):
    from generate import propose

    prev = last = None
    total = np.zeros(4, dtype=object)
    for p in range(P0, 1):
        cc, prev = propose(p, j, N, M, K, D, prev)
        c = checked(cc, p)
        values = assess(c, p, j, last)
        need(all(type(z) is F for z in values), "exact fractions")
        total += values
        last = c[:, :, :, -1]
    return total


def limits(total):
    mass, bulk, grad, jump = total
    need(F(417710, 10**6) < mass < F(417730, 10**6), "integral budget")
    need(0 <= bulk < F(520, 10**6), "residual budget")
    need(0 <= grad < F(30, 10**6), "gradient budget")
    need(0 <= jump < F(170, 10**6), "jump budget")
    e = F(720, 10**6)
    t = F(2) ** P0
    log_cap = F(7, 10)
    low = F(417710, 10**6) - e - t * (1 - 2 * P0 * log_cap)
    high = F(417730, 10**6) + e + t + 3 * F(2) ** J0

    # 3.141 < pi < 3.142, verified by Machin bounds. Compare squares.
    def atan_bounds(b):
        x = F(1, b)
        y = sum((-1) ** i * x ** (2 * i + 1) / (2 * i + 1) for i in range(4))
        return y, y + x**9 / 9

    a0, a1 = atan_bounds(5)
    b0, b1 = atan_bounds(239)
    need(F(3141, 1000) < 16 * a0 - 4 * b1 < 16 * a1 - 4 * b0 < F(3142, 1000), "pi")
    need(low > 0 and 9 * low**2 > F(705, 1000) ** 2 * F(3142, 1000), "lower")
    need(high > low and 9 * high**2 < F(709, 1000) ** 2 * F(3141, 1000), "upper")


def show(values):
    # Exact decimal floors for reporting. All comparisons use the full fractions.
    return " ".join(str(v.numerator * 10**9 // v.denominator) for v in values)


def main():
    print("Each entry is floor(10^9 times the quantity).")
    print("j integral residual derivative_jumps scale_jumps")
    total = np.zeros(4, dtype=object)
    for j in range(-2, J0 - 1, -1):
        values = run_one(j)
        total += values
        print(j, show(values), flush=True)
    print("total", show(total))
    limits(total)
    print("PASS 0.705 < C < 0.709")


if __name__ == "__main__":
    main()
