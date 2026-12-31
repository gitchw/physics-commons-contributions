"""Finite integer checks for the proof. Run with Python 3.10+ and -B."""
from fractions import Fraction as F
from itertools import product

# Pair of integers (real part, imaginary part). Matrices below are realified.
def z(a=0, b=0):
    return (a, b)


def neg(x):
    return (-x[0], -x[1])


def mul(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d, b*c+a*d)


def inner(row, v):
    parts = [mul((a, -b), x) for (a, b), x in zip(row, v)]
    return tuple(map(sum, zip(*parts)))


def norm(x):
    return x[0]**2 + x[1]**2


def tr(m):
    return list(map(list, zip(*m)))


def mm(m, n):
    cols = tr(n)
    return [[sum(a*b for a, b in zip(row, col)) for col in cols] for row in m]


def sub(m, n):
    return [[a-b for a, b in zip(x, y)] for x, y in zip(m, n)]


def scale(k, m):
    return [[k*a for a in row] for row in m]


def eye(n, k=1):
    return [[k*int(i == j) for i in range(n)] for j in range(n)]


def realify(m, complex_input=True):
    out = []
    for row in m:
        a, b = map(list, zip(*row))
        if complex_input:
            out.extend([a+[-x for x in b], b+a])
        else:
            out.extend([a, b])
    return out


def check(ok, label):
    if not ok:
        raise ValueError(label)


def bases(p):
    """Each outer list contains the four columns, scaled by two."""
    a, b, c, d, e = p
    h, m = z(1), z(-1)
    return [[[z(x) for x in row] for row in eye(4, 2)],
            [[h, h, h, h], [h, h, m, m],
             [h, m, a, neg(a)], [h, m, neg(a), a]],
            [[h, b, m, b], [h, neg(b), m, neg(b)],
             [h, c, h, neg(c)], [h, neg(c), h, c]],
            [[h, d, d, m], [h, neg(d), neg(d), m],
             [h, e, neg(e), h], [h, neg(e), e, h]]]


V = [[z(x) for x in row] for row in
     [[1, -1, -1, -1], [1, 1, -1, 1], [1, 1, 1, -1], [1, -1, 1, 1]]]
# Indices of J and K angles incident to A,B,C,D, with a at index 0.
inc = [(1, 3), (1, 4), (2, 3), (2, 4)]


def cases():
    for i, pair in enumerate(inc):
        yield 'vertex', V[i], pair, [[12, 0], [0, 12]]
    for s in (1, -1):
        for i, j, k, l in [(0, 1, 3, 4), (2, 3, 3, 4),
                           (0, 2, 1, 2), (1, 3, 1, 2)]:
            r = [(x[0]+s*y[0], 0) for x, y in zip(V[i], V[j])]
            yield 'side', r, (0, k, l), [[7, -2*s, -2*s],
                                          [-2*s, 8, 0], [-2*s, 0, 8]]
        for i, j, k, l in [(0, 3, 4, 3), (1, 2, 3, 4)]:
            r = [(x[0]+s*y[0], 0) for x, y in zip(V[i], V[j])]
            yield 'diagonal', r, (1, k, 2, l), [[8, -4*s, 0, 0],
                                                 [-4*s, 8, 0, 0],
                                                 [0, 0, 8, -4*s],
                                                 [0, 0, -4*s, 8]]
        yield 'twist', [z(1), z(-1), z(0, s), z(0, -s)], tuple(range(5)), [
            [16, 0, 0, 0, 0], [0, 7, -1, 2, -2], [0, -1, 7, -2, 2],
            [0, 2, -2, 7, -1], [0, -2, 2, -1, 7]]


def certificate(case, phases):
    kind, r, pins, expected = case
    s = sum(map(norm, r))
    bs = bases(phases)
    # Subtract the matrix with one phase zero to isolate its linear term.
    masks = [bases([z() if j == k else p for j, p in enumerate(phases)])
             for k in pins]
    m, n, supports = [], [], []
    for i, b in enumerate(bs):
        values = [inner(row, r) for row in b]
        supp = tuple(k for k, x in enumerate(values) if norm(x))
        supports.append(supp)
        check(all(norm(values[k])*len(supp) == 4*s for k in supp), 'uniform')
        for k, row in enumerate(b):
            if k in supp:
                continue
            m.append([(x, -y) for x, y in row])
            # At a zero, -i times the phase-dependent part equals
            # +i times the remaining part of the amplitude.
            n.append([mul(z(0, 1), inner(mask[i][k], r)) for mask in masks])
    sizes = {'vertex': (4, 4, 1, 1), 'side': (2, 2, 2, 2),
             'diagonal': (2, 2, 2, 2), 'twist': (4, 1, 2, 2)}
    check(tuple(map(len, supports)) == sizes[kind], 'sizes')
    m, n = realify(m), realify(n, False)
    g = mm(tr(m), m)
    rr = tr(realify([[(x, -y) for x, y in r]]))
    poly = mm(sub(g, eye(8, 8)), sub(g, eye(8, 12)))
    check(scale(s, poly) == scale(96, mm(rr, tr(rr))), 'Gram polynomial')
    total = {'vertex': 6, 'side': 8, 'diagonal': 8, 'twist': 7}[kind]
    check(sum(g[j][j] for j in range(8)) == 8*total, 'trace')
    u = mm(tr(m), n)
    red = sub(scale(96, mm(tr(n), n)), mm(tr(u), mm(sub(eye(8, 20), g), u)))
    check(red == scale(4*s, expected), 'quadratic form')
    diag = [12 if kind == 'vertex' or (kind == 'twist' and j == 0)
            else 6 for j in range(len(pins))]
    check(scale(12, mm(tr(n), n)) == scale(s, [[d*int(i == j)
          for i in range(len(pins))] for j, d in enumerate(diag)]), 'normal lengths')
    return tuple(supports)


def overlaps(bs, i, j):
    return [[norm(inner(x, y)) for y in bs[j]] for x in bs[i]]


def negative(label, test, expected):
    try:
        test()
    except ValueError as exc:
        check(str(exc) == expected, 'unexpected rejection')
        print('PASS rejected', label)
        return
    raise RuntimeError('negative test failed')


def main():
    phases = [z(1), z(-1), z(0, 1), z(0, -1)]
    for a in phases:
        cols = bases([a]+[z(1)]*4)[1]
        frame = [[inner(col, vertex) for vertex in V] for col in cols]
        c = (a[0], -a[1])
        expected = [[z(-1), z(1), z(1), z(1)], [z(1), z(1), z(1), z(-1)],
                    [z(1), neg(c), c, z(1)], [z(1), c, neg(c), z(1)]]
        check(frame == [[mul(z(2), x) for x in row] for row in expected], 'F signs')
    print('PASS signed F adjoint in vertex coordinates, all four rows')
    for p in product(phases, repeat=5):
        bs = bases(p)
        for i in range(4):
            check(overlaps(bs, i, i) == eye(4, 16), 'orthogonality')
            if i:
                check(overlaps(bs, 0, i) == [[4]*4]*4, 'unbiased I')
        for j, k in [(2, 1), (3, 3)]:
            kappa = abs(p[0][1])*max(abs(p[k][1]), abs(p[k+1][1]))
            check(max(map(max, overlaps(bs, 1, j))) == 4*(1+kappa), 'overlap')
    print('PASS 1024 fourth-root tuples, including real and all-i overlap limits')
    full = list(cases())
    supports = set()
    for case in full:
        kind, r, pins, _ = case
        p = [phases[2 if kind == 'twist' else 0]]*5
        supports.add(certificate(case, p))
        for free in product((z(1), z(0, 1)), repeat=5-len(pins)):
            it = iter(free)
            certificate(case, [p[k] if k in pins else next(it) for k in range(5)])
    check(len(full) == 18, 'ray count')
    check(len(supports) == 18, 'support distinction')
    print('PASS 18 rays, distinct supports, Gram identities and all reduced forms')
    for a, b, c, d, t in [(F(693, 100), F(693, 100), -6, 1, F(3, 10)),
                           (F(1089, 100), F(1089, 100), F(-3711, 100), F(1889, 100), F(3, 4))]:
        check((c+3*a*t*t)**2 < 4*b*(d-2*a*t**3), 'cubic')
    check(2*(F(1, 3)+F(1, 81)) > F(20, 29), 'log bound')
    print('PASS two rational tangent discriminants and log lower bound')
    # Bounds used in (13)-(15), using pi^2 < 10.
    check(2*368 == 736 and F(40*101, 11) < 368, 'bias budget')
    check(368+2*(3+20)**2 < 2**14 and (28+85)**2 < 2**14, 'rounding')
    check(725**2 >= 1+32*2**14 and (725+256)**2 <= 2**20, 'stacked residual')
    check(2**14+20*2**20 < 2**25 and 20*2**20 < 6*2**22, 'displacements')
    check(4*270 < 2**11 and 8*(1+32*2**14) < 2**26, 'absorption')
    check(44*2**36 < 2**42 and 38 > 16*F(7, 10)+16, 'critical radius')
    print('PASS rational bounds for localization and the critical segment')
    bad = list(full[0])
    bad[3] = [[11, 0], [0, 12]]
    negative('altered vertex coefficient', lambda: certificate(bad, [z(1)]*5),
             'quadratic form')
    twist = next(x for x in full if x[0] == 'twist')
    negative('real a at a twisted equality', lambda: certificate(
        twist, [z(1)]+[z(0, 1)]*4), 'sizes')
    print('PASS finite checks only. The uniform bounds are proved in proof.md.')


if __name__ == '__main__':
    main()
