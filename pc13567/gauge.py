"""Truncated torus calculation for Jiang's proposed gauging. Python 3, stdlib."""
from collections import Counter
from itertools import product

# Jiang 2610.09504 Table 1. Columns are SU(2) highest weights for z,y,x,
# followed by 3R, 2V, 2H in the original N=1 conventions.
ROWS = {
    "J":  (2, 0, 0, 2, -4, 0),
    "Q":  (1, 1, 1, 2, 2, 0),
    "X":  (1, 1, 0, 1, 1, -1),
    "Y":  (0, 1, 1, 0, -3, 1),
    "L+": (1, 0, 0, 4, 1, -1),
    "L-": (1, 0, 0, 2, 5, 3),
    "C+": (0, 1, 0, 3, -6, -2),
    "C-": (0, 1, 0, 5, 2, 2),
    "R+": (0, 0, 1, 3, -3, 1),
    "R-": (0, 0, 1, 1, 1, -3),
    "M":  (0, 0, 0, 4, -2, 2),
    "N":  (0, 0, 0, 6, 6, -2),
}
MAX = 20
X, Y, Z, H = (256**i for i in range(4))  # H digit counts twice the charge


def digit(key, unit):
    # Lower digits have absolute value <128 and cannot affect rounding.
    return ((key + unit//2)//unit + 128) % 256 - 128


def letters():
    # Positive multiplicity means a denominator. Expand the two nomes
    # p=u^2 and q=u^8, skipping only the two degree-zero lowest modes.
    exps = Counter()
    removed = []
    for name, (z, y, x, r, v, h) in ROWS.items():
        degree, rem = divmod(5*r - 2*v, 3)
        assert not rem
        for a, b, c in product(*(range(-j, j+1, 2) for j in (z, y, x))):
            key = a*Z + b*Y + c*X + h*H
            if degree == 0:
                removed.append((name, key))
            add_chiral(exps, degree, key)
    assert removed == [("L-", -Z+3*H), ("L-", Z+3*H)]
    for w in [-2*H, 2*H]:
        add_chiral(exps, 0, w)
    for unit in [X, Y, Z, 2*H]:
        for step in [2, 8]:
            for d in range(step, MAX+1, step):
                for w in [-2*unit, 0, 2*unit]:
                    exps[d, w] -= 1
    return {pair: e for pair, e in exps.items() if e}


def add_chiral(exps, degree, key):
    for offset in range(0, MAX+1, 8):
        for k in range(offset, MAX+1, 2):
            if 0 < k+degree <= MAX:
                exps[k+degree, key] += 1
            if k+10-degree <= MAX:
                exps[k+10-degree, -key] -= 1


def apply(rows, d, w, e):
    # Geometric denominator in increasing order, numerator in reverse.
    order = range(d, MAX+1) if e > 0 else range(MAX, d-1, -1)
    sign = 1 if e > 0 else -1
    for _ in range(abs(e)):
        for n in order:
            dest = rows[n]
            for key, coeff in rows[n-d].items():
                k = key+w
                a = dest.get(k, 0) + sign*coeff
                if a:
                    dest[k] = a
                else:
                    dest.pop(k, None)


def simple_haar(row, unit):
    # Constant term after multiplication by 1-x^2.
    result = {}
    for k, c in row.items():
        a = digit(k, unit)
        if a in (0, -2):
            g = k - a*unit
            result[g] = result.get(g, 0) + (c if a == 0 else -c)
    return {k: v for k, v in result.items() if v}


def project_z(row):
    result = Counter()
    for key, c in row.items():
        z = digit(key, Z)
        h = digit(key, H)
        assert key == z*Z+h*H
        # CT (1-z^2) z^a chi_k(z) = [k=a] - [k=-a-2]
        if z >= 0:
            result[h+3*z] += c
        if z <= -2:
            result[h+3*(-z-2)] -= c
    return {k: c for k, c in result.items() if c}


def project_outer(row):
    assert all(h % 2 == 0 and row.get(-h) == c for h, c in row.items())
    # Sum over every symmetric power of the last doublet.
    return sum(c if h >= 0 else -c if h <= -4 else 0 for h, c in row.items())


def compute():
    rows = [{0: 1}]+[{} for _ in range(MAX)]
    todo = letters()
    for unit in [X, Y, None]:
        for d, w in sorted(list(todo), reverse=True):
            if unit is None or digit(w, unit):
                apply(rows, d, w, todo.pop((d, w)))
        if unit:
            rows = [simple_haar(r, unit) for r in rows]
    return [project_z(row) for row in rows]
