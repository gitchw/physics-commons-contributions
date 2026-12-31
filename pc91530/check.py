"""PC-91530. Integer interval proof for one window, independent of the period.

python -B check.py             # verify assertions and negative controls
python -B check.py --cover     # after verification, emit just the cover as CSV
"""
from math import isqrt
import sys

D = 1 << 70
M, N = 11, 22
ONE = (D, D)
ZERO = (0, 0)
J = (-143 * D // 100, -(-143 * D // 100))
# Bounds for x_0 and x_{-1}, in thousandths.
GROUPS = ((-85, -83, 801, 804), (-70, -68, 922, 928),
          (-9, -5, -990, -983), (14, 22, -702, -663))


class Empty(Exception):
    """A mathematically empty enclosure. No other error discards a box."""


def require(test, message):
    if not test:
        raise ValueError(message)


def sym(h):
    return -h, h


def width(x):
    return x[1] - x[0]


def low(x):
    return max(0, x[0], -x[1])


def mid(x):
    h = sum(x) // 2
    return h, h


def meet(x, y):
    a, b = max(x[0], y[0]), min(x[1], y[1])
    if b < a:
        raise Empty
    return a, b


def neg(x):
    return -x[1], -x[0]


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def scale(x, n, m):
    # All scalar factors are positive.
    return x[0] * n // m, -(-x[1] * n // m)


def mul(x, y):
    a, b = x
    c, d = y
    p = a*c, a*d, b*c, b*d
    return min(p) // D, -(-max(p) // D)


def div(x, y):
    if y[1] < 0:
        x, y = neg(x), neg(y)
    require(y[0] > 0, "unsafe pivot")
    a, b = x
    c, d = y
    return a * D // (c if a < 0 else d), -(-b * D // (c if b > 0 else d))


def square(x):
    hi = max(-x[0], x[1])
    return low(x)**2 // D, -(-hi**2 // D)


def roots(x, y):
    # Intersect x with both possible signs of sqrt(y), taking the hull.
    if y[1] < 0:
        raise Empty
    lo = isqrt(max(0, y[0]) * D)
    hi = isqrt(y[1] * D) + 1
    if x[0] > -lo:
        return meet(x, (lo, hi))
    if x[1] < lo:
        return meet(x, (-hi, -lo))
    return meet(x, (-hi, hi))


def b(x):
    return scale(x, 3, 10)


def a(x):
    return scale(x, 7, 5)


def twice_a(x):
    return scale(x, 14, 5)


def image(v, x):
    return sub(add(ONE, b(v)), a(square(x)))


def center(v, x, y):
    return roots(x, scale(sub(add(ONE, b(v)), y), 5, 7))


def orbit(x):
    # The list is indexed directly by -M,...,-1,0,...,N via Python indexing.
    for i in range(-1, -M, -1):
        inv = scale(add(sub(x[i+1], ONE), a(square(x[i]))), 10, 3)
        x[i-1] = meet(x[i-1], inv)
        x[i] = center(x[i-1], x[i], x[i+1])
    for i in range(-M+1, 0):
        x[i] = center(x[i-1], x[i], x[i+1])
        x[i+1] = meet(x[i+1], image(x[i-1], x[i]))
    for i in range(N):
        x[i+1] = meet(x[i+1], image(x[i-1], x[i]))


def past(x):
    # Before step i, x_{i-1} belongs to s*x_i + w.
    s, w = ZERO, x[-M]
    for i in range(-M+1, 0):
        h = mid(x[i])
        pivot = sub(twice_a(h), b(s))
        if not low(pivot) or width(x[i]) > D // 2:
            s, w = ZERO, x[i]
            continue
        t = sub(add(ONE, b(add(mul(s, h), w))),
                a(add(square(h), square(sub(x[i], h)))))
        v = div(neg(ONE), pivot)
        s = mid(v)
        w = add(h, add(div(t, pivot), mul(sub(v, s), x[i+1])))
        enclosure = add(mul(s, x[i+1]), w)
        x[i] = meet(x[i], enclosure)
        if width(enclosure) > 2 * width(x[i]):
            s, w = ZERO, x[i]
    return s, w


def affine(x):
    # Carry the same displacement through consecutive coordinates.
    s, w = past(x)
    h = mid(x[0])
    delta = sub(x[0], h)
    p, v = s, add(mul(s, h), w)
    q, z = ONE, h
    for i in range(N):
        t = mid(x[i])
        slope = sub(b(p), twice_a(mul(t, q)))
        constant = sub(add(ONE, b(v)),
                       a(add(mul(t, sub(scale(z, 2, 1), t)), square(sub(x[i], t)))))
        p, v = q, z
        q = mid(slope)
        z = add(constant, mul(sub(slope, q), delta))
        enclosure = add(mul(q, delta), z)
        x[i+1] = meet(x[i+1], enclosure)
        if width(enclosure) > 2 * width(x[i+1]):
            q, z = ZERO, x[i+1]
        if width(x[i+1]) > D // 2:
            break


def side(x, u, indices):
    # u_{i-step} in A*u_i + z. Eliminate toward the mark.
    step = indices.step
    A, z = ZERO, u[indices.start-step]
    for i in indices:
        c = twice_a(x[i])
        pivot = sub(c, b(A)) if step == 1 else add(c, A)
        if not low(pivot):
            A, z = ZERO, u[i]
            continue
        if step == 1:
            A, z = neg(div(ONE, pivot)), div(b(z), pivot)
        else:
            A, z = div(b(ONE), pivot), neg(div(z, pivot))
        enclosure = add(mul(A, u[i+step]), z)
        u[i] = meet(u[i], enclosure)
        if width(enclosure) > 2 * width(u[i]):
            A, z = ZERO, u[i]
    return u[-step]


def tangent(x, u):
    left = side(x, u, range(-M+1, 0))
    right = side(x, u, range(N-1, 0, -1))
    x[0] = meet(x[0], scale(sub(b(left), right), 5, 14))
    for i in range(N):
        u[i+1] = meet(u[i+1], sub(b(u[i-1]), mul(twice_a(x[i]), u[i])))
    for i in range(0, -M+1, -1):
        z = add(u[i+1], mul(twice_a(x[i]), u[i]))
        u[i-1] = meet(u[i-1], scale(z, 10, 3))


def seed():
    x = [J] * (M + N + 1)
    x[0] = sym(D // 2)
    u = [ONE]
    u.extend(sym(-(-D * 11**i // 10**i)) for i in range(1, N+1))
    u.extend(sym(isqrt(D**2 * 10**i // 3**i) + 1) for i in range(M, 0, -1))
    return x, u


def branch(x, u, i, cut):
    lo, hi = x[i]
    require(lo < cut < hi, "bad cut")
    for part in ((lo, cut), (cut, hi)):
        y = x.copy()
        y[i] = part
        yield y, u.copy()


def search():
    stack = [(*seed(), 0)]
    cells = []
    nodes = removed = 0
    while stack:
        x, u, level = stack.pop()
        nodes += 1
        require(nodes <= 2000, "node budget")
        try:
            for _ in range(3):
                orbit(x)
                if level or width(x[0]) < D // 20:
                    affine(x)
                tangent(x, u)
            if not level:
                j = next((i for i in range(-1, -M, -1)
                          if x[i][0] < 0 < x[i][1]), None)
                k = -j if j is not None else M
                if width(x[0]) > D // (16 if k < 4 else 128 if k < 7 else 1024):
                    j = 0
                if j is not None:
                    cut = 0 if j else sum(x[0]) // 2
                    stack.extend((y, v, 0) for y, v in branch(x, u, j, cut))
                    continue
            slope, w = past(x.copy())
        except Empty:
            removed += 1
            continue
        if level < 4 and width(x[0]) * width(w) * 10**10 >= 3 * D**2:
            j = next((i for i in range(-1, -7, -1)
                      if width(x[i]) > D // 50 and low(x[i]) < D // 4), 0)
            cut = sum(x[j]) // 2
            stack.extend((y, v, level+1) for y, v in branch(x, u, j, cut))
        else:
            cells.append((x, slope[0], w))
    require(nodes == 2 * (removed + len(cells)) - 1, "incomplete tree")
    return cells, nodes, removed


def group(x):
    for i, (l, h, v, w) in enumerate(GROUPS):
        if (l*D < 1000*x[0][0] <= 1000*x[0][1] < h*D and
                v*D < 1000*x[-1][0] <= 1000*x[-1][1] < w*D):
            return i
    raise ValueError("outside four boxes")


def separated(x, delay):
    return any(x[i][0] > x[i-delay][1] or x[i][1] < x[i-delay][0]
               for i in range(-M+delay, N+1))


def impulse(x):
    prev, cur = ZERO, ONE
    best = D
    for i in range(1, N):
        prev, cur = cur, sub(b(prev), mul(twice_a(x[i]), cur))
        best = max(best, low(cur))
    return best


def area_check(numerator):
    require(0 < numerator and numerator * 10**8 < 2 * D**2, "area bound")


def gain_check(value):
    require(value > 1144 * D, "impulse bound")


def verify(cells, nodes, removed):
    counts = [0] * len(GROUPS)
    numerator = 0
    gains = []
    for x, s, w in cells:
        counts[group(x)] += 1
        numerator += (width(x[0])+2) * (width(w)+2)
        require(all(separated(x, j) for j in range(1, N+1)), "short return")
        gains.append(impulse(x))
    area_check(numerator)
    gain_check(min(gains))
    require((nodes, removed, counts) == (1515, 441, [56, 74, 101, 86]),
            "unexpected tree")
    require(1144 * 10**23 > 1143 * (10**23 + 3**23), "response constant")
    return counts, numerator, min(gains)


def negative_tests():
    tests = (
        (div, (ONE, sym(1)), "unsafe pivot"),
        (area_check, ((2 * D**2 + 10**8 - 1) // 10**8,), "area bound"),
        (gain_check, (1144 * D,), "impulse bound"),
        (group, ([ZERO, ZERO],), "outside four boxes"),
    )
    for f, args, message in tests:
        try:
            f(*args)
        except ValueError as error:
            require(str(error) == message, "wrong rejection")
        else:
            raise ValueError("negative control accepted")
    require(not separated([ONE] * (M+N+1), 1), "constant return")
    return len(tests)+1


def main():
    require(sys.argv[1:] in ([], ["--cover"]), "usage: check.py [--cover]")
    cells, nodes, removed = search()
    counts, area, gain = verify(cells, nodes, removed)
    controls = negative_tests()
    if sys.argv[1:]:
        print("x_lo,x_hi,slope,w_lo,w_hi")
        for x, s, w in cells:
            print(x[0][0]-1, x[0][1]+1, s, w[0]-1, w[1]+1, sep=",")
        return
    print("Grid denominator", D)
    print("Window", -M, N)
    print("Tree nodes, empty leaves, retained leaves", nodes, removed, len(cells))
    print("Counts by coarse box", *counts)
    print("Padded area sum", f"{area}/{D**2}", "< 2/100000000")
    print("Excluded return lags 1 through", N)
    print("Minimum certified impulse bound", f"{gain}/{D}", "> 1144")
    print("Negative controls passed", controls)
    print("PASS (local mathematical certificate)")


if __name__ == "__main__":
    main()
