"""Exact PC-91589 map and polynomial certificate. Python standard library."""
from collections import Counter
from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

D = 10**10
UNIT = D * D
PAIRS = list(combinations(range(3), 2))
ONE = ('p', 0, 0)


def require(condition, why):
    if not condition:
        raise ValueError(why)


def flip(a):
    return 3 * (a % 3) + a // 3


def pt(a, b):
    return 3 * (a // 3) + b % 3, 3 * (b // 3) + a % 3


def monomial(i, j):
    return ('p', min(i, j), max(i, j))


def fkey(a):
    return monomial(a // 3 + 1, a % 3 + 1)


def gram(factor, n):
    require(len(factor) == n and all(len(row) == n for row in factor)
            and all(type(x) is int for row in factor for x in row), 'factor')
    return [[sum(x*y for x, y in zip(s, t)) for t in factor] for s in factor]


def antisymmetric(a):
    i, j = PAIRS[a]
    return [(3*i+j, 1), (3*j+i, -1)]


def source(k, p, q):
    """Entry (p,q) as a linear form, before swap averaging."""
    if k in ('H', 'E'):
        yield (k, p, q), 1
    elif k in ('Q', 'B'):
        if p == q:
            yield ONE, 1
        if flip(p) == q:
            yield fkey(p), -1
        yield ('H', *pt(p, q)), (-1 if k == 'Q' else 1)
        yield ('E', *pt(p, q)), -1
    elif k == 'S':
        for a, x in antisymmetric(p):
            for b, y in antisymmetric(q):
                if a == b:
                    yield ONE, x*y
                if flip(a) == b:
                    yield fkey(a), x*y
                for label in ('H', 'E'):
                    yield (label, *pt(a, b)), x*y
    else:
        raise ValueError('source')


def layout_check(layout):
    for k, rows in layout:
        require(k in ('H', 'E', 'Q', 'B', 'S') and rows, 'layout')
        for row in rows:
            for p, a, sign in row:
                require(all(type(x) is int for x in (p, a, sign))
                        and 0 <= p < (3 if k == 'S' else 9)
                        and 0 <= a < 9 and abs(sign) == 1, 'index')


def residual(layout, r):
    """Expand twice the residual times UNIT in all directed matrix units."""
    beta, gamma = r['beta'], r['gamma']
    R = [[Counter() for _ in range(9)] for _ in range(9)]
    for i in range(9):
        R[i][i][ONE] += 2*UNIT
        R[i][flip(i)][fkey(i)] -= 2*D*beta
        for j in range(9):
            R[i][j]['H', *pt(i, j)] += 2*UNIT
            R[i][j]['E', *pt(i, j)] -= 2*D*gamma

    for (k, rows), factor in zip(layout, r['grams'][9:]):
        G = gram(factor, len(rows))
        for u, left in enumerate(rows):
            for v, right in enumerate(rows):
                for p, a, x in left:
                    for q, b, y in right:
                        for (tag, i, j), h in source(k, p, q):
                            coeff = h*x*y*G[u][v]
                            R[a][b][tag, i, j] -= coeff
                            other = (tag, i, j) if tag == 'p' else (tag, flip(j), flip(i))
                            R[flip(a)][flip(b)][other] -= coeff

    error = max(sum(abs(val) for col in row for (tag, _, _), val in col.items()
                    if tag != 'p') for row in R)
    return R, F(error, 2*UNIT)


def polynomials(box):
    l, u, a, b, m = box
    forms = [(-l, 1, 0, 0), (u, -1, 0, 0), (0, 1, -1, 0),
             (0, 0, 1, -1), (-a, 0, 0, 1), (b, 0, 0, -1), (-m, 0, 1, 0)]
    yield {ONE: -2, ('p', 1, 1): 1, ('p', 2, 2): 1, ('p', 3, 3): 1}
    for i, f in enumerate(forms):
        for g in forms[:i]:
            poly = Counter()
            for j in range(4):
                for k in range(4):
                    poly[monomial(j, k)] += f[j]*g[k]
            yield poly


def check_region(layout, r):
    box = list(map(F, r['box']))
    l, u, a, b, m = box
    require(0 <= l < u <= 1 and 0 < a < b <= 1 and 0 <= m <= 1
            and (m <= a or m*m <= 2-u*u-b*b), 'box')
    beta, gamma = r['beta'], r['gamma']
    require(type(beta) is type(gamma) is int and -D <= gamma <= beta <= D
            and (D+beta)*(2*u*u+b*b) <= 4*D, 'spectral cap')
    require(len(r['grams']) == len(layout)+9 and len(r['weights']) == 9, 'count')
    R, err = residual(layout, r)
    # Orthogonal basis with squared lengths one or two.
    basis = [[(4*i, 1)] for i in range(3)]
    basis += [[(3*i+j, 1), (3*j+i, s)] for s in (1, -1) for i, j in PAIRS]
    polys = list(polynomials(box))
    bounds = []
    for h, row in enumerate(basis):
        for k, col in enumerate(basis):
            coeff = Counter()
            for i, x in row:
                for j, y in col:
                    for key, v in R[i][j].items():
                        if key[0] == 'p':
                            coeff[key] += x*y*v
            if h != k:
                require(not any(coeff.values()), 'constant part not diagonal')
                continue
            rem = Counter({key: F(v, 2*len(row)) for key, v in coeff.items()})
            G = gram(r['grams'][h], 4)
            for i in range(4):
                for j in range(4):
                    rem[monomial(i, j)] -= G[i][j]
            weights = r['weights'][h]
            require(len(weights) == len(polys), 'weights')
            for w, poly in zip(weights, polys):
                require(type(w) is int and w >= 0, 'negative multiplier')
                for key, v in poly.items():
                    rem[key] -= w*v
            constant = rem.pop(ONE, 0)
            bounds.append((F(constant) - sum(map(abs, rem.values())))/UNIT)
    gap = min(bounds)-err
    require(gap > 0, 'insufficient margin')
    return gap, err


def cover(regions):
    boxes = [list(map(F, r['box'])) for r in regions]
    lo = F(1, 640)
    left = F(81, 100)
    require(3*left**2 < 2, 'domain')
    cuts = sorted({lo, F(1)} | {q for _, _, a, b, _ in boxes for q in (a, b)
                                 if lo < q < 1})
    for a, b in zip(cuts, cuts[1:]):
        end = left
        for l, u, p, q, _ in sorted(boxes):
            if p <= a and b <= q and l <= end:
                end = max(end, u)
        require(end >= 1, 'uncovered strip')


def reject(label, reason, fn):
    try:
        fn()
    except ValueError as exc:
        require(str(exc) == reason, 'unexpected failure')
        print('REJECT', label, '-', reason)
        return
    raise ValueError('negative test accepted')


def main():
    data = json.loads(Path(__file__).with_name('certificate.json').read_text('ascii'))
    layout, regions = data['layout'], data['regions']
    layout_check(layout)
    cover(regions)
    print('PASS coverage [81/100,1] x [1/640,1],', len(regions), 'boxes,',
          len(layout), 'map blocks per box')
    results = []
    for r in regions:
        gap, err = check_region(layout, r)
        results.append((gap, err))
        print('PASS', *r['box'][:4], 'floor(10^9 * margin) =', int(10**9*gap))
    low = min(g for g, _ in results)
    high = max(e for _, e in results)
    print('Minimum certified margin >=', int(10**9*low), '/ 10^9')
    print('Maximum matrix error <=', -(-10**9*high // 1), '/ 10^9')
    reject('remove first region', 'uncovered strip', lambda: cover(regions[1:]))
    bad = deepcopy(regions[-1])
    bad['beta'] = D
    reject('increase beta', 'spectral cap', lambda: check_region(layout, bad))
    bad = deepcopy(regions[0])
    bad['weights'][0][0] = -1
    reject('change weight sign', 'negative multiplier', lambda: check_region(layout, bad))
    bad = deepcopy(regions[0])
    bad['grams'][0][0][0] += 10*D
    reject('corrupt scalar Gram factor', 'insufficient margin', lambda: check_region(layout, bad))
    bad = deepcopy(regions[0])
    bad['grams'][9][0][0] += 10*D
    reject('corrupt map factor', 'insufficient margin', lambda: check_region(layout, bad))
    print('PASS exact finite certificate and negative tests')


if __name__ == '__main__':
    main()
