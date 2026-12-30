"""Optional independent integer check of Zhang (3.6). Reads only pinned JSON data."""
from collections import defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import sys

HASH = '02b892e9870358d75be4831f0ac8c35daeaa50d8f4b18118cc9aa0b7dfa5c25c'
D = 409600000000
DIR = ((1, 0), (-1, 0), (0, 1), (0, -1))
STRIDE = 19


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


# Balanced base 32. At most 16 signed crossings per face, in fact
# at most 8 per face on any of the closed walks being compared.
def face(x, y):
    return 1 << (5 * (x + 8 + STRIDE * (y + 8)))


def decode(value):
    while value:
        idx = ((value & -value).bit_length() - 1) // 5
        digit = (((value >> (5 * idx)) + 16) % 32) - 16
        require(abs(digit) <= 8, 'digit overflow')
        yield idx % STRIDE - 8, idx // STRIDE - 8, digit
        value -= digit << (5 * idx)


def walk(word):
    x = y = key = 0
    for i in word:
        dx, dy = DIR[i]
        if dy:
            line = sum(face(j, min(y, y + dy)) for j in range(min(0, x), max(0, x)))
            key += dy * (line if x >= 0 else -line)
        x += dx
        y += dy
    return (x, y), key


def word_poly(n):
    return {p: 1 for p in product(range(4), repeat=n)}


def add_terms(*pairs):
    out = defaultdict(int)
    for factor, poly in pairs:
        for k, v in poly.items():
            out[k] += factor * v
    return {k: v for k, v in out.items() if v}


def multiply(a, b):
    out = defaultdict(int)
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] += x * y
    return {k: v for k, v in out.items() if v}


def grouped(poly):
    out = defaultdict(lambda: defaultdict(int))
    for word, v in poly.items():
        pt, key = walk(word)
        out[pt][key] += v
    return out


def inner(out, fac, p, q):
    for k in p.keys() & q.keys():
        for x, a in p[k].items():
            for y, b in q[k].items():
                out[x-y] += fac*a*b


def source():
    unit = word_poly(0)
    T = {(j,) * 4: 1 for j in range(4)}
    R = add_terms((1, word_poly(4)), (-8, word_poly(2)), (4, unit), (-1, T))
    U = add_terms((1, word_poly(2)), (-8, unit))
    UR = multiply(U, R)
    A, B, C, E = map(grouped, (R, UR, multiply(U, UR), multiply(R, T)))
    out = defaultdict(int)
    a, b, c = [face(j, 0) for j in range(3)]
    out[0] = (21190 - 550)*D
    out[2*a] = -550*D
    out[a+b] = 21190*D
    out[a+b+c] = -1920*D
    out[a] = -5760*D
    pieces = [(3267, 1, A, A), (8692, 8, A, B), (-12549, 64, B, B),
              (7273, 512, B, C), (-1813, 4096, C, C), (-4541, 4, A, E),
              (-3078, 32, B, E), (3134, 256, C, E), (3468, 16, E, E)]
    for p, scale, left, right in pieces:
        require(D % (100*scale) == 0, 'denominator')
        inner(out, -p*D//(100*scale), left, right)
    return out


def pivots(rows):
    # A lower bound on each Schur complement via rounding down
    # and subtracting the remaining dimension on its diagonal.
    a = [r.copy() for r in rows]
    n = len(a)
    for k in range(n):
        pivot = a[k][k]
        require(pivot > 0, 'nonpositive pivot')
        for i in range(k+1, n):
            row, t = a[i], a[i][k]
            for j in range(k+1, i+1):
                row[j] -= t*a[j][k]//pivot
            row[i] -= n-k-1


def gram(blocks):
    paths = defaultdict(dict)
    for rev in product(range(4), repeat=8):
        (x, y), chi = walk(reversed(rev))
        if 0 <= y <= x < 8:
            paths[x, y][chi] = None
    require(len(paths) == len(blocks) == 14, 'block count')
    out = defaultdict(int)
    for pt, rows in zip(sorted(paths), blocks):
        entries, representatives = [], {}
        for key in paths[pt]:
            deg = sum(w for x, y, w in decode(key))
            if deg % 2 not in representatives:
                representatives[deg % 2] = (key, deg)
            else:
                old, prev = representatives[deg % 2]
                entries.append((key, old, 1 if (deg-prev) % 4 == 0 else -1))
        require(len(entries) == len(rows), 'basis size')
        for i, row in enumerate(rows):
            require(len(row) == i+1, 'triangle')
            x, u, a = entries[i]
            for j, coeff in enumerate(row):
                y, v, b = entries[j]
                w = coeff if i == j else 2*coeff
                out[x-y] += w
                out[x-v] -= w*b
                out[u-y] -= w*a
                out[u-v] += w*a*b
        pivots(rows)
    return out


def reduce_orbits(raw):
    # Remove translations by shifting the lowest occupied base-32 slot
    # to slot 0. Cache all rotations, reflections and both signs.
    def shift(val):
        return 0 if val == 0 else val >> (5*(((val & -val).bit_length()-1)//5))
    labels = {0: 0}
    coeffs = defaultdict(int)
    for val, w in raw.items():
        if w == 0:
            continue
        key = shift(val)
        if key not in labels:
            cells = list(decode(val))
            images = []
            for sx, sy in product((-1, 1), repeat=2):
                for perm in (False, True):
                    image = sum(d*face(sx*a, sy*b) for x, y, d in cells
                                for a, b in [(y, x) if perm else (x, y)])
                    images.append(abs(shift(image)))
            label = min(images)
            for j in images:
                labels[j] = labels[-j] = label
        coeffs[labels[key]] += w
    return {k: v for k, v in coeffs.items() if v}


def run(path):
    data = Path(path).read_bytes()
    require(sha256(data).hexdigest() == HASH, 'unexpected external data')
    obj = json.loads(data)
    require(obj['denominator'] == D, 'scale')
    left = reduce_orbits(source())
    right = reduce_orbits(gram(obj['blocks']))
    print('classes',len(left),len(right), 'disagreements',sum(left.get(k)!=right.get(k) for k in left.keys()|right.keys()))
    require(left == right, 'polynomial mismatch')
    print('PASS Zhang Eq. (3.6), 14 positive blocks, exact coefficient match')


if __name__ == '__main__':
    run(sys.argv[1])
