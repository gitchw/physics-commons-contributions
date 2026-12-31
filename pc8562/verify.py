"""Small exact witnesses for PC-8562. Python 3.9+, standard library only."""
from itertools import combinations, permutations
from math import isqrt, prod
from fractions import Fraction as Q

P = 7001
# Affine reductions of the minor zeros in Kuprel, N12, section 9.3.
AFF = [(87, 5352), (700, 562), (769, 1324), (1667, 5586),
       (2567, 2095), (2835, 5155), (3581, 4671), (4033, 1631),
       (5965, 6480), (6320, 3079), (6467, 6065)]
INF = [(0, 1, 0), (1, 0, 0), (1, -1, 0), (1, 1, 0)]
LINES = [(1, 0, 1, 132), (0, 1, 1, 318), (1, 1, 3, 2960), (1, -1, 2, 2637)]
W = [t[-1] for t in LINES] + [1, 1]


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def pencil(z):
    u, v, w = z
    return [[u+w, 0, 0, 0, w], [0, v+w, 0, 0, w],
            [0, 0, u+v+3*w, 0, w], [0, 0, 0, u-v+2*w, w],
            [132*w, 0, 2960*w, 2637*w, u], [0, 318*w, 2960*w, -2637*w, v]]


def check_pencil(weights):
    basis = [pencil(z) for z in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    for x, y in combinations(basis, 2):
        for i in range(5):
            for j in range(5):
                check(sum(w*(r[i]*s[j]-s[i]*r[j])
                          for r, s, w in zip(x, y, weights)) == 0, 'PPT identity')


def affine_root(u, v):
    f, g, h, j, t = u, v, 1, 0, 1
    for a, b, d, c in LINES:
        z = pow(a*u+b*v+d, -1, P)
        f -= a*c*z
        g -= b*c*z
        h += a*a*c*z*z
        j += a*b*c*z*z
        t += b*b*c*z*z
    check(f % P == g % P == 0, 'root equations')
    delta = (h*t-j*j) % P
    check(delta != 0, 'singular root')
    check(rank(pencil((u, v, 1))) == 4, 'rank at affine zero')
    return delta


def pivots(rows):
    basis = {}
    for row in rows:
        v = [a % P for a in row]
        for i in range(len(v)):
            a = v[i]
            if a == 0:
                continue
            if i in basis:
                v = [(b-a*c) % P for b, c in zip(v, basis[i])]
            else:
                inv = pow(a, -1, P)
                basis[i] = [(b*inv) % P for b in v]
                break
    return basis


def rank(rows):
    return len(pivots(rows))


def null_line(rows):
    d = len(rows[0])
    mat = pivots(rows)
    check(len(mat) == len(rows) == d-1, 'nullity one')
    x = [0]*d
    for i in reversed(range(d)):
        x[i] = -sum(a*b for a, b in zip(mat[i], x)) % P if i in mat else 1
    check(any(x) and all(sum(a*b for a, b in zip(row, x)) % P == 0
                         for row in rows), 'null vector')
    return x


def mons(z, k):
    u, v, w = z
    return [u**i*v**j*w**(k-i-j) for i in range(k+1) for j in range(k-i+1)]


def tensor(x, y):
    return [a*b for a in x for b in y]


def all_independent(rows, size, extra=()):
    count = 0
    for sub in combinations(rows, size):
        check(rank(sub+extra) == size+len(extra), 'dependent subset')
        count += 1
    return count


def sign(s):
    return (-1)**sum(i > j for k, i in enumerate(s) for j in s[k+1:])


TERMS = [(s, sign(s)) for s in permutations(range(5))]


def det(m):
    return sum(sg*prod(row[c] for row, c in zip(m, pm)) for pm, sg in TERMS)


def grid(k):
    z = [(u, v, 1) for u in range(k+1) for v in range(k+1-u)]
    check(rank([mons(q, k) for q in z]) == len(z), 'unisolvent grid')
    return [pencil(q) for q in z]


def evaluations():
    xs, ys = grid(2), grid(3)
    for r in combinations(range(6), 2):
        for s in combinations(range(6), 3):
            yield [det([x[i] for i in r]+[y[i] for i in s])
                   for x in xs for y in ys]


def verify_geometry():
    check(all(P % d for d in range(2, isqrt(P)+1)), 'prime')
    check_pencil(W)
    print('Prime and integer PPT identity OK')
    for z in INF:
        check(all(det([row for j, row in enumerate(pencil(z)) if j != skip]) == 0
                  for skip in range(6)), 'minor at infinity')
    check(len(set(AFF)) == 11, 'distinct roots')
    print('Jacobian determinants mod 7001:', [affine_root(*z) for z in AFF])
    pts = INF+[(u, v, 1) for u, v in AFF]
    a = [mons(z, 2) for z in pts]
    b = [mons(z, 3) for z in pts]
    check(rank([tensor(x, y) for x, y in zip(a, b)]) == 15, 'kernel rank')
    aa, bb = a[:1]+a[2:], b[:1]+b[2:]
    print('Alice six-subsets:', all_independent(aa, 6))
    print('Bob nine-subsets with anchor:', all_independent(bb, 9, (b[1],)))
    x0, y0 = pencil(INF[1]), pencil((-1, -1, -1))
    check(det([x0[0], x0[2], y0[0], y0[1], y0[3]]) == 4, 'anchor mass')
    check(rank(evaluations()) == 45, 'range lower bound')
    print('Anchor determinant 4. Kernel rank >= 15 and range rank >= 45')
    # The part with a quadratic divisible by the last coordinate.
    x = [mons(z, 1) for z in pts[4:]]
    y = b[4:]
    check(rank(b[:4]) == 4 and rank(x) == 3, 'local ranks')
    check(all_independent(y, 10) == 11, 'affine cubic evaluations')
    check(rank([tensor(s, t) for s, t in zip(x, y)]) == 11, 'affine constraints')
    products = []
    for pair in combinations(range(11), 2):
        l = null_line([x[i] for i in pair])
        h = null_line([y[i] for i in range(11) if i not in pair])
        products.append(tensor(l, h))
    check(rank(products) == 19, 'product span')
    print('Affine constraints 11. Product span 19. Infinity cubic rank 4')


def verify_controls():
    def rejected(func, message):
        try:
            func()
        except ValueError as err:
            check(str(err) == message, 'unexpected rejection')
        else:
            raise ValueError('accepted a negative control')
    rejected(lambda: check_pencil([133]+W[1:]), 'PPT identity')
    rejected(lambda: affine_root(88, 5352), 'root equations')
    rejected(lambda: all_independent([(1, 2), (2, 4)], 2), 'dependent subset')
    check(rank([[1, 2, 1], [2, 4, 2], [0, 1, 1]]) == 2, 'pivot regression')
    # A single lifted column (1,1) has compression 1 but norm squared 2.
    m, t = 1, Q(1, 8)
    check(1+1 > 1 and (1+t*t)/(1+t*m)**2 <= 1, 'lift norm')
    # Explicit deterministic enumeration for two binary list choices:
    # each player can be forced to output either label. Bob may also fail.
    for anchor in (0, 1):
        for fail in range(4):
            failures = sum(anchor*((fail >> y) & 1) for y in range(2))
            collisions = sum(x == y and not (fail >> y) & 1
                             for x in range(2) for y in range(2))
            check(anchor <= failures+collisions, 'failure accounting')
    print('Controls OK: wrong weight, nonroot, duplicate ray, pivot, lift, failure accounting')


if __name__ == '__main__':
    verify_geometry()
    verify_controls()
    print('PASS (finite certificate only)')
