"""Exact, standard-library checks for PC-91602. See proof.md for the argument."""
from fractions import Fraction as Q
from pathlib import Path

D = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1),
     (0, 0), (2, -1), (-2, 1))
P = Q(83, 100)
SCALE = 100000


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def add(u, v):
    return u[0] + v[0], u[1] + v[1]


def sub(u, v):
    return u[0] - v[0], u[1] - v[1]


def rotate(u):
    return -u[0] - u[1], u[0]


def height(u):
    return -u[0] - 2*u[1]


def points(tag):
    require(tag and tag == ''.join(sorted(set(tag))) and set(tag) <= set('012345678'),
            'bad patch label')
    return tuple(D[int(i)] for i in tag)


def shape(tag):
    sites = points(tag)
    return sorted(sub(x, min(sites)) for x in sites)


def factor(tag):
    return Q(2)**height(min(points(tag)))


def load(rows):
    potential, corrections = [], []
    for row in rows:
        key, val = row.split()
        if key.startswith('F'):
            sites = points(key[1:])
            for x in sites:
                shifted = [sub(y, x) for y in sites]
                require(set(shifted) <= set(D), 'incomplete patch')
                labels = set(D.index(y) for y in shifted) - {6}
                weight = int(val) * Q(2)**height(min(shifted))
                potential.append((labels, weight, len(sites)))
        else:
            left, right = key.split('|')
            require(shape(left) == shape(right), 'unequal shapes')
            for tag, sign in ((left, 1), (right, -1)):
                corrections.append((set(map(int, tag)), sign * int(val) * factor(tag)))
    return potential, corrections


def reset(positive, p, parity=0):
    k = len(positive)
    if k <= 1:
        return Q(0)
    if k == 2:
        return 1-p
    if k == 3 and any(positive == {(j+i) % 6 for i in range(3)}
                      for j in range(parity, 6, 2)):
        return Q(0)
    return Q(1)


def check(rows, p=P, parity=0):
    potential, corrections = load(rows)
    fs, gs, margins = [], [], []
    for mask in range(512):
        A = {i for i in range(9) if mask & (1 << i)}
        N = A & set(range(6))
        s = int(6 in A)
        g = sum(w for B, w, _ in potential if B <= A) / SCALE
        f = s * sum(w / size for B, w, size in potential if B <= A) / SCALE
        d = sum((w for B, w in corrections if B <= A), Q(0)) / SCALE
        require(Q(9, 100)*s <= f <= Q(6, 5)*s, 'mass')
        if s:
            fs.append(f)
        if len(N) == 2:
            require(g >= 0, 'increment')
            gs.append(g)
        margin = -(reset(N, p, parity)-s)*g - d - Q(s, 1000)
        require(margin >= 0, 'drift')
        if mask:
            margins.append(margin)
    return min(fs), max(fs), min(gs), min(margins)


def check_geometry():
    diamond = {(0, 0), (1, 0), (0, 1), (1, 1)}
    neighbours = {add(x, v) for x in diamond for v in D[:6]} - diamond
    require(len(diamond) + len(neighbours) == 14, 'initial count')
    for i in range(6):
        require(rotate(D[i]) == D[(i+2) % 6], 'rotation')
    W = Q(0)
    for _ in range(3):
        W += sum(Q(2)**height(x) for x in diamond)
        diamond = {rotate(x) for x in diamond}
    require(W == Q(171, 8) and W*Q(6, 5)/Q(9, 100) == 285, 'prefactor')
    for r in range(21):
        count = sum(max(-x-2*y, y-x, 2*x+y) <= r
                    for x in range(-r-1, r+2) for y in range(-r-1, r+2))
        require(count == 1 + 3*r*(r+1)//2, 'triangle')
    for mask in range(64):
        N = {i for i in range(6) if mask & (1 << i)}
        require(reset(N, P) == reset({(i+2) % 6 for i in N}, P), 'parity')
        require(reset(N, P) == reset({(i+1) % 6 for i in N}, P, 1), '60 degrees')


def check_arms():
    def near(A, x):
        return {i for i, d in enumerate(D[:6]) if add(x, d) in A}

    A = {(0, 0), (1, 0), (0, 1), (1, 1)}
    require(near(A | {(2, 0), (0, 2), (1, 2)}, (2, 1)) == {2, 3, 4},
            'order control')
    for m in range(2, 33):
        pins = {(0, 0), (m-1, 0), (m-1, 1), (0, m-1), (1, m-1)}
        require(all(len(near(A, x)) >= 4 for x in A - pins), 'arm core')
        for i, x in enumerate(((m, 0), (m, 1), (0, m), (1, m))):
            N = near(A, x)
            expected = ({2, 3}, {3, 4}, {4, 5}, {3, 4})[i]
            if m == 2 and i == 3:
                expected = {3, 4, 5}
            require(N == expected and reset(N, P) >= 1-P, 'arm order')
            A.add(x)
        require(sum(Q(2)**(max(x)-m+1) for x in A) < 16, 'source weight')
        require((m+1, 0) not in A and near(A, (m+1, 0)) == {2, 3},
                'next extension must be exterior')
        require(all(max(add(x, d)) >= m-1 for x in A if max(x) == m
                    for d in D[:6]), 'exterior cutoff')
        target = {(x, y) for x in range(m+1) for y in range(m+1) if x+y <= m+1}
        require(len(target) == (m+2)*(m+3)//2 - 2, 'area')
        for x, y in target - A:
            for i in (3, 4, 5):
                u, v = add((x, y), D[i])
                require((u, v) in target and u + 2*v < x + 2*y <= 2*m, 'fill order')
    for mask in range(64):
        N = {i for i in range(6) if mask & (1 << i)}
        if {3, 4, 5} <= N:
            require(reset(N, P) == 1, 'permanent fill')
    dt = Q(1, 1024)
    added = Q(33, 2)*12*dt/(1-12*dt)
    require(added == Q(99, 506) < Q(1, 4), 'exterior')
    require(4*36*Q(2, 5)**8 < Q(1, 4), 'path bound')
    return added


def reject(label, fn, expected):
    try:
        fn()
    except ValueError as error:
        require(str(error) == expected, 'unexpected rejection')
        print('REJECT', label, '(%s)' % error)
        return
    raise ValueError('negative test accepted: ' + label)


def main():
    rows = Path(__file__).with_name('certificate.txt').read_text(encoding='ascii').splitlines()
    n = sum(row.startswith('F') for row in rows)
    require((n, len(rows)-n) == (10, 93), 'table length')
    print('PC-91602 local checks | exact arithmetic | 10 potential terms, 93 differences')
    small, large, inc, gap = check(rows)
    print('PASS 512 masks at p = 83/100 | f on occupied centres:', small, 'to', large)
    print('PASS min g at k = 2:', inc, '| min excess drift margin on nonempty masks:', gap)
    check(rows, p=Q(1))
    print('PASS p = 1 endpoint check (algebra only)')
    check_geometry()
    print('PASS initial N = 14, rotations, weight sum = 171/8, prefactor = 285, triangles r = 0..20')
    print('PASS arms m = 2..32, order and exterior controls, fill ranks, added weight bound =', check_arms())
    reject('reverse drive alone', lambda: check(rows, parity=1), 'drift')
    reject('reuse this certificate at p = 4/5', lambda: check(rows, p=Q(4, 5)), 'drift')
    reject('remove all correction terms', lambda: check(rows[:n]), 'drift')
    reject('invalid translation', lambda: load(['01|02 1']), 'unequal shapes')
    reject('wrong singleton sign', lambda: check(['F6 -100000'] + rows[1:]), 'increment')
    print('PASS all local checks and negative controls. The probability arguments are in proof.md.')


if __name__ == '__main__':
    main()
