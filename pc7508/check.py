"""Exact finite checks accompanying the analytical proof. Python 3.10+, no packages."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import total_ordering
from dataclasses import dataclass
from itertools import combinations
from sys import argv


def require(ok, message):
    if not ok:
        raise ValueError(message)


@total_ordering
@dataclass(frozen=True, eq=False)
class K:
    # a + b*phi, phi^2 = phi + 1
    a: Q = Q(0)
    b: Q = Q(0)

    def __hash__(self):
        return hash((self.a, self.b)) if self.b else hash(self.a)

    def __eq__(self, other):
        z = field(other)
        return self.a == z.a and self.b == z.b

    def __lt__(self, other):
        z = self - other
        x, y = 2*z.a + z.b, z.b  # twice z = x + y sqrt(5)
        if x >= 0:
            return y < 0 and x*x < 5*y*y
        return y <= 0 or x*x > 5*y*y

    def __neg__(self):
        return K(-self.a, -self.b)

    def __add__(self, other):
        z = field(other)
        return K(self.a + z.a, self.b + z.b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, K):
            return K(self.a*other.a + self.b*other.b,
                     self.a*other.b + self.b*(other.a + other.b))
        return K(self.a*other, self.b*other)

    __rmul__ = __mul__

    def __truediv__(self, other):
        z = field(other)
        norm = z.a*(z.a+z.b) - z.b*z.b
        return self * K((z.a+z.b)/norm, -z.b/norm)


def field(z):
    return z if isinstance(z, K) else K(Q(z))


Z, ONE, P = K(), K(Q(1)), K(Q(0), Q(1))
S2 = (3-P)/4  # sin(36 degrees)^2
INV = P-1
BASE = {'A': INV, 'O': P}


def between(a, b, t):
    return tuple(x + t*(y-x) for x, y in zip(a, b))


def det(t, b, c):
    return (b[0]-t[0])*(c[1]-t[1]) - (b[1]-t[1])*(c[0]-t[0])


def sqdist(a, b):
    x, y = (u-v for u, v in zip(a, b))
    return x*x + S2*y*y


def initial(kind, sign, scale):
    # Physical Cartesian coordinates (x, sin(36 degrees)*Y).
    length = BASE[kind]*scale
    return (kind, sign, (length/2, sign*scale*(P if kind == 'A' else ONE)),
            (Z, Z), (length, Z))


def split(tile):
    k, s, t, b, c = tile
    if k == 'A':
        x = between(t, c, INV)
        return [('A', s, b, c, x), ('O', -s, x, b, t)]
    x, y = between(t, b, INV*INV), between(b, c, INV)
    return [('O', -s, x, y, b), ('A', s, y, t, x), ('O', s, y, c, t)]


def sides(tile):
    k, _, t, b, c = tile
    if k == 'A':
        return [('S', b, c), ('U', t, b), ('V', t, c)]
    return [('L', b, c), ('U', t, c), ('V', b, t)]


def key(a, b):
    return tuple(sorted((a, b)))


def audit(tiles, outer):
    boundary = defaultdict(list)
    total = Z
    for tile in tiles:
        k, s, t, b, c = tile
        require(s*det(t, b, c) > 0, 'handedness')
        require(sqdist(t, b) == sqdist(t, c) == 1, 'legs')
        require(sqdist(b, c) == BASE[k]*BASE[k], 'base')
        total += s*det(t, b, c)
        for label, a, d in sides(tile):
            boundary[key(a, d)].append((label, a, d))
    require(total == outer[1]*det(*outer[2:]), 'total area')
    for edge, data in boundary.items():
        if len(data) == 1:
            require(any(det(a, b, edge[0]) == det(a, b, edge[1]) == 0
                        for _, a, b in sides(outer)), 'unmatched interior side')
        else:
            require(len(data) == 2 and data[0] == data[1], 'seam')
    return boundary


def word_audit(words):
    for k in ('A', 'O'):
        for sign in (1, -1):
            parent = initial(k, sign, P)
            children = split(parent)
            edges = audit(children, parent)
            for label, a, b in sides(parent):
                here = a
                for token in words[label]:
                    direction, name = token
                    candidates = []
                    for data in edges.values():
                        if len(data) != 1:
                            continue
                        kind, u, v = data[0]
                        if direction == '-':
                            u, v = v, u
                        if kind == name and u == here and det(a, b, v) == 0:
                            candidates.append(v)
                    require(len(candidates) == 1, 'boundary word')
                    here = candidates[0]
                require(here == b, 'word endpoint')


def quadratic_inverse(mat, active, rhs):
    """Return the two diagonal values of rhs^T mat^{-1} rhs by Schur elimination."""
    rows = {i: {j: v for j, v in mat[i].items() if j in active} for i in active}
    f = {i: list(rhs[i]) for i in active}
    out = [Z, Z]
    while rows:
        i = min(rows, key=lambda j: len(rows[j]))
        row = rows.pop(i)
        pivot = row.pop(i)
        require(pivot > 0, 'nonpositive pivot')
        for l in range(2):
            out[l] += (f[i][l]*f[i][l])*(1/pivot)
        for j, a in row.items():
            factor = a/pivot
            del rows[j][i]
            for k, b in row.items():
                rows[j][k] = rows[j].get(k, Q(0)) - factor*b
            for l in range(2):
                f[j][l] -= f[i][l]*factor
    return out


def response(kind, n, sign=1, alternate=False):
    scale = ONE
    for _ in range(n):
        scale *= P
    outer = initial(kind, sign, scale)
    tiles = [outer]
    for _ in range(n):
        tiles = [sub for tile in tiles for sub in split(tile)]
    edges = audit(tiles, outer)
    edge_list = list(edges)
    if alternate:
        edge_list.reverse()
    index = {e: i for i, e in enumerate(edge_list)}
    fixed = {index[e] for e, data in edges.items() if len(data) == 1}
    a = [defaultdict(Q) for _ in edges]
    flux = [[Z, Z] for _ in edges]
    for _, s, t, b, c in tiles:
        ids = []
        for u, v in ((t, b), (b, c), (c, t)):
            i = index[key(u, v)]
            ids.append(i)
            flux[i][0] += s*(v[1]-u[1])
            flux[i][1] -= s*(v[0]-u[0])
        for i, j in combinations(ids, 2):
            a[i][i] += Q(2, 3)
            a[j][j] += Q(2, 3)
            a[i][j] -= Q(2, 3)
            a[j][i] -= Q(2, 3)
    all_ids = set(range(len(edges)))
    require(all(sum(row.values()) == 0 for row in a), 'row sum')
    require(all(sum(f[l] for f in flux) == 0 for l in range(2)), 'net flux')
    require(all(flux[i] == [Z, Z] for i in all_ids-fixed), 'interior flux')
    coords = [between(u, v, Q(1, 2)) for u, v in edge_list]
    rhs = [[sum((coords[j][l]*v for j, v in row.items() if j in fixed), Z)
            for l in range(2)] for row in a]
    cost = [sum(coords[i][l]*rhs[i][l] for i in fixed) for l in range(2)]
    gain = quadratic_inverse(a, all_ids-fixed, rhs)
    dual = quadratic_inverse(a, all_ids-{0}, flux)
    area2 = sign*det(*outer[2:])  # twice the area divided by sin(36 degrees)
    d = ((cost[0]-gain[0]) + S2*(cost[1]-gain[1]))/area2
    b = (S2*dual[0] + dual[1])/area2
    require(d*b >= S2, 'inverted cell bracket')
    return d, b, len(tiles)


def floor_sqrt_scaled(x, places=6):
    require(x > 0, 'expected positive number')
    target = x * (10**(2*places))
    lo, hi = 0, 1
    while hi*hi <= target:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid*mid <= target:
            lo = mid
        else:
            hi = mid
    return lo


def decimal(n):
    return f'{n//1000000}.{n%1000000:06d}'


def test_reject(name, expected, func):
    try:
        func()
    except ValueError as exc:
        require(str(exc) == expected, 'wrong failure reason')
        print('negative test:', name, 'rejected')
    else:
        raise ValueError('failed to detect ' + name)


def certify(d, b, lo, hi):
    # d = sin(36 degrees)*d_n, b = sin(36 degrees)*b_n, positive.
    require(d > 0 and b > 0 and 0 < lo < hi, 'invalid endpoints')
    require(lo*lo*d*d <= S2 and b*b <= hi*hi*S2, 'failed enclosure')


def main():
    require(argv[1:] in ([], ['--mirror']), 'usage: check.py [--mirror]')
    mirror = bool(argv[1:])
    baseline = (-1, True) if mirror else (1, False)
    opposite = (1, False) if mirror else (-1, True)
    words = {'S': ['+U'], 'L': ['-L', '-V'], 'U': ['-L'], 'V': ['-U', '-S']}
    word_audit(words)
    print('all four substitutions: lengths, orientation, seams and directed words PASS')
    test_reject('reversed split', 'boundary word',
                lambda: word_audit(dict(words, V=['-S', '-U'])))
    outer = initial('A', 1, P)
    t, u = split(outer)
    test_reject('wrong child handedness', 'handedness',
                lambda: audit([(t[0], -t[1], *t[2:]), u], outer))
    test_reject('singular ungauged system', 'nonpositive pivot',
                lambda: quadratic_inverse(
                    [{j: Q(4 if i == j else -2, 3) for j in range(3)}
                     for i in range(3)], set(range(3)), [[Z, Z] for _ in range(3)]))
    require(P*P == P+1 and P*INV == 1 and 1 < P < 2, 'field')
    prev = None
    print('n   A tiles   O tiles   enclosure of 4*pi times the edge slope')
    for n in range(9):
        da, ba, na = response('A', n, *baseline)
        do, bo, no = response('O', n, *baseline)
        if n <= 5:
            require((da, ba, na) == response('A', n, *opposite), 'mirror A')
            require((do, bo, no) == response('O', n, *opposite), 'mirror O')
        if n == 0:
            require(ba == 3*da and bo == 3*do, 'one-tile determinant')
        d, b = ((u + P*P*v)/(1+P*P) for u, v in ((da, do), (ba, bo)))
        require(d*b >= S2 and d > 0 and b > 0, 'invalid bracket')
        if prev:
            require(d <= prev[0] and b <= prev[1], 'monotonicity')
            require((na, no) == (prev[2]+prev[3], prev[2]+2*prev[3]), 'counts')
        prev = d, b, na, no
        lo = floor_sqrt_scaled(S2/(d*d))
        hi = floor_sqrt_scaled((b*b)/S2)+1
        print(f'{n} {na:9} {no:9}   [{decimal(lo)}, {decimal(hi)}]')
    print('reflected cells, reversed edge order and changed gauge through n=5 PASS')
    certify(d, b, Q(2046415, 10**6), Q(2084038, 10**6))
    test_reject('lower bound rounded inward', 'failed enclosure',
                lambda: certify(d, b, Q(2046416, 10**6), Q(2084038, 10**6)))
    test_reject('upper bound rounded inward', 'failed enclosure',
                lambda: certify(d, b, Q(2046415, 10**6), Q(2084037, 10**6)))
    print('exact finite cell checks PASS')


if __name__ == '__main__':
    main()
