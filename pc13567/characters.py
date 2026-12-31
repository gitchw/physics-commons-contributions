"""Independent character-ring calculation using Newton recursion."""
from collections import Counter
from itertools import product
from functools import lru_cache

# degree, twice H, x, y, z. Specialized separately from eq. (12).
FACTORS = [
    (6, 0, 0, 0, 2), (2, 0, 1, 1, 1),
    (1, -1, 0, 1, 1), (2, 1, 1, 1, 0),
    (6, -1, 0, 0, 1), (0, 3, 0, 0, 1),
    (9, -2, 0, 1, 0), (7, 2, 0, 1, 0),
    (7, 1, 1, 0, 0), (1, -3, 1, 0, 0),
    (8, 2, 0, 0, 0), (6, -2, 0, 0, 0),
    (0, 2, 0, 0, 0), (0, -2, 0, 0, 0),
]


def adams(j, k):
    # Character of the spin-j/2 representation at the k-th power.
    if j == 0:
        return [(0, 1)]
    out = [(j*k, 1)]
    if j*k >= 2:
        out.append((j*k-2, -1))
    if j == 2:
        out.append((0, 1))
    return out


def derivative(limit):
    # Coefficients of u d/du log(product), in the SU(2)^3 character ring.
    b = [Counter() for _ in range(limit+1)]
    for k in range(1, limit+1):
        for d, h, x, y, z in FACTORS:
            for a, e, sign in [(d, h, 1), (10-d, -h, -1)]:
                for n in range(a, limit//k+1, 2):
                    if not n:
                        continue
                    mult = n*sign*(1+(n-a)//8)
                    for (i, f), (j, g), (l, t) in product(
                            adams(x, k), adams(y, k), adams(z, k)):
                        b[k*n][i, j, l, e*k] += mult*f*g*t
        for step in [2, 8]:
            for n in range(step, limit//k+1, step):
                for slot in range(3):
                    for high, sign in adams(2, k):
                        key = [0]*4
                        key[slot] = high
                        b[n*k][tuple(key)] -= n*sign
                for h in [-4*k, 0, 4*k]:
                    b[n*k][0, 0, 0, h] -= n
    return [{k: v for k, v in row.items() if v} for row in b]


@lru_cache(None)
def cg(i, j):
    return range(abs(i-j), i+j+1, 2)


def compute(limit):
    b = derivative(limit)
    series = [{(0, 0, 0, 0): 1}]
    for n in range(1, limit+1):
        r = Counter()
        for m in range(1, n+1):
            for (i, j, l, h), c in b[m].items():
                for (x, y, z, a), f in series[n-m].items():
                    if abs(i-x) > limit-n or abs(j-y) > limit-n:
                        continue
                    for xx in cg(i, x):
                        if xx > limit-n:
                            break
                        for yy in cg(j, y):
                            if yy > limit-n:
                                break
                            for zz in cg(l, z):
                                r[xx, yy, zz, h+a] += c*f
        assert all(v % n == 0 for v in r.values())
        series.append({k: v//n for k, v in r.items() if v})
    out = []
    for row in series:
        s = Counter()
        for (x, y, z, h), c in row.items():
            if not x and not y:
                s[h+3*z] += c
        out.append({k: v for k, v in s.items() if v})
    return out


def outer(row):
    # Pair the remaining representation against the sum of all irreps.
    assert all(h % 2 == 0 and row.get(-h) == c for h, c in row.items())
    top = max(row, default=0)//2
    return sum(row.get(2*j, 0) - row.get(2*j+4, 0) for j in range(top+1))
