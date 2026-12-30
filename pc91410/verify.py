"""Small exact checks for PC-91410. Standard library only. No file writes."""

from collections import Counter, deque
from itertools import product
from math import gcd


def require(test, what):
    if not test:
        raise AssertionError(what)


def face_shifts(m, q):
    """Solve the central cochain equation on q by q periodic cells."""
    # Triangle nodes L (lower right) and U (upper left).
    # Each incidence list gives the triangle with +1 then the one with -1.
    incidence = {}
    for x, y in product(range(q), repeat=2):
        incidence[x, y, 'H'] = (('L', x, y), ('U', x, (y-1) % q))
        incidence[x, y, 'V'] = (('L', (x-1) % q, y), ('U', x, y))
        incidence[x, y, 'T'] = (('U', x, y), ('L', x, y))
    graph = {}
    for edge, (pos, neg) in incidence.items():
        graph.setdefault(pos, []).append((neg, edge, 1))
        graph.setdefault(neg, []).append((pos, edge, -1))
    root = ('U', 0, 0)
    order, parent = [root], {root: None}
    for node in order:
        for other, edge, sign in graph[node]:
            if other not in parent:
                parent[other] = (node, edge, -sign)
                order.append(other)
    require(len(order) == 2*q*q, 'dual tree')
    demand = {node: int(node[0] == 'L') for node in graph}
    shift = dict.fromkeys(incidence, 0)
    for node in reversed(order[1:]):
        up, edge, sign = parent[node]
        shift[edge] = (sign * demand[node]) % m
        demand[up] += demand[node]
    if demand[root] % m:
        return None
    return shift


def correct_curl(m, q, t):
    for x, y in product(range(q), repeat=2):
        lower = t[x, y, 'H'] + t[(x+1) % q, y, 'V'] - t[x, y, 'T']
        upper = t[x, y, 'T'] - t[x, y, 'V'] - t[x, (y+1) % q, 'H']
        if lower % m != 1 or upper % m:
            return False
    return True


def group_check(m):
    group = list(product(range(m), repeat=3))
    one, x, y, z = (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)

    def mul(g, h):
        a, b, c = g
        u, v, w = h
        return ((a+u) % m, (b+v) % m, (c+w+a*v) % m)

    def inv(g):
        a, b, c = g
        return (-a % m, -b % m, (a*b-c) % m)

    def conjugate(g, h):
        return mul(mul(g, h), inv(g))

    def comm(g, h):
        return mul(conjugate(g, h), inv(h))

    require(comm(x, y) == z, 'sign of commutator')
    require(all(mul(g, z) == mul(z, g) and mul(g, inv(g)) == one
                for g in group), 'centrality or inverse')
    if m > 2:
        require(comm(y, x) != z, 'reversed sign must fail')

    # Partition all pairs by a direct simultaneous conjugation action.
    # x,y generate the group since the third generator is their commutator.
    labels, counts, flat = {}, Counter(), []
    for pair in product(group, repeat=2):
        if pair in labels:
            continue
        delta = comm(*pair)
        require(delta[:2] == (0, 0), 'noncentral commutator')
        counts[delta[2]] += 1
        if delta == one:
            flat.append(pair)
        labels[pair] = pair
        queue = deque([pair])
        while queue:
            a, b = queue.popleft()
            require(comm(a, b) == delta, 'flux changed in orbit')
            for g in (x, y):
                target = conjugate(g, a), conjugate(g, b)
                if target not in labels:
                    labels[target] = pair
                    queue.append(target)
                require(labels[target] == pair, 'overlapping orbits')
    require(len(labels) == len(group)**2, 'pair coverage')

    # Independently predict all curvature counts from the flat set alone.
    fixed = []
    for j in range(m):
        t = (0, 0, j)
        fixed.append(sum(labels[k, mul(t, a)] == (k, a) for k, a in flat))
    require(fixed == [counts[i] for i in range(m)], 'fixed-point formula')
    require(min(fixed) > 0 and max(fixed[1:]) < fixed[0], 'exact saturation')
    if m == 2:
        require(fixed == [22, 6], 'order-eight example')
    # The false common-label rule would give full rank here.
    require(fixed[1] < fixed[(1*m) % m] == fixed[(m*1) % m], 'mixed sizes')
    for k, t in product(range(1, 2*m+1), repeat=2):
        require(fixed[k % m] <= fixed[(k*t) % m], 'cover monotonicity')
        require(fixed[k % m] == fixed[gcd(k, m) % m], 'gcd reduction')

    q0 = next(n for n in range(1, m+1) if n*n % m == 0)
    for q in range(1, 2*m+1):
        t = face_shifts(m, q)
        require((t is not None) == (q % q0 == 0), 'period')
        if t is None:
            require(fixed[(q*q) % m] < fixed[0], 'missing obstruction')
            continue
        require(correct_curl(m, q, t), 'triangle curls')
        t[0, 0, 'T'] = (t[0, 0, 'T'] + 1) % m
        require(not correct_curl(m, q, t), 'corrupt diagonal accepted')
    print(f'm={m}  pairs={len(labels)}  ranks_by_area_residue={fixed}  '
          f'least_square_factor={q0}')

    if m != 2:
        return
    # Exhaust the local change of variables and four corner actions.
    def coupon(h, v, t):
        return inv(v), h, mul(inv(v), t), mul(inv(t), h)

    seen = set()
    for h, v, t in product(group, repeat=3):
        a, b, c, d = coupon(h, v, t)
        seen.add((a, b, c, d))
        require(mul(a, b) == mul(c, d), 'illegal coupon')
        for g in group:
            gi = inv(g)
            checks = [
                (coupon(mul(g, h), mul(g, v), mul(g, t)),
                 (mul(a, gi), mul(g, b), c, d)),
                (coupon(mul(h, gi), v, t), (a, mul(b, gi), c, mul(d, gi))),
                (coupon(h, v, mul(t, gi)), (a, b, mul(c, gi), mul(g, d))),
                (coupon(h, mul(v, gi), t), (mul(g, a), b, mul(g, c), d)),
            ]
            require(all(left == right for left, right in checks), 'corner')
            require((d == inv(g)) == (mul(h, g) == t), 'right match')
            require((c == g) == (mul(v, g) == t), 'top match')
    require(len(seen) == len(group)**3, 'coupon map not bijective')
    print(f'order-eight coupons={len(seen)}  corner_checks={4*len(seen)*len(group)}')


def path_check():
    # A return-only permutation, plus a one-way edge to another cycle.
    a = ((0, 1, 1), (1, 0, 0), (0, 0, 1))
    p = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for k in range(1, 9):
        p = tuple(tuple(sum(row[j]*a[j][i] for j in range(3))
                        for i in range(3)) for row in p)
        require(sum(p[i][i] for i in range(3)) == 1+2*(k % 2 == 0),
                'transient edge contributed to trace')
    require(p[0][2] > 1, 'whole matrix incorrectly treated as permutation')
    print('one-way edge test passed')


if __name__ == '__main__':
    for modulus in (2, 3, 4):
        group_check(modulus)
    path_check()
    print('PASS: finite diagnostics only')
