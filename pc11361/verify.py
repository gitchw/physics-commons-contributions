"""Exact finite cross-checks for the proof. Requires only Python 3.8+."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt


def require(ok, why):
    if not ok:
        raise AssertionError(why)


def rank(rows):
    a = [list(map(F, row)) for row in rows]
    h = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(h, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[pivot], a[h] = a[h], a[pivot]
        s = a[h][j]
        a[h] = [x / s for x in a[h]]
        for i in range(h + 1, len(a)):
            t = a[i][j]
            a[i] = [x - t * y for x, y in zip(a[i], a[h])]
        h += 1
    return h


def endpoint_returns():
    # X=(10 +/- sqrt(2) +/- sqrt(3))/80. Four distinct rays, rank three.
    # Enclose all mean indices with exact rational endpoints.
    signs = list(product((-1, 1), repeat=2))
    cols = [(10, a, b) for a, b in signs]
    require(rank(cols) == 3, "rank")
    S = 10 ** 20
    r2, r3 = (isqrt(i * S * S) for i in (2, 3))
    # Each coordinate numerator differs from 80*S*X by less than 2.
    nums = [10 * S + a * r2 + b * r3 for a, b in signs]
    low, high = set(), set()
    times = []
    for t in range(1, 150001):
        u = (t * r2 + S // 2) // S
        v = (t * r3 + S // 2) // S
        if max(abs(r2*t-u*S), abs(r3*t-v*S)) * 200 > S:
            continue
        d = 320 * t
        ks = [4 * (10 * t + a * u + b * v) for a, b in signs]
        intervals = [(F(80*S*k, x+2), F(80*S*k, x-2))
                     for k, x in zip(ks, nums)]
        if not all(2*d-1 < 2*l <= 2*h < 2*d+1 for l, h in intervals):
            continue
        order = sorted(range(4), key=intervals.__getitem__)
        require(all(intervals[i][1] < intervals[j][0]
                    for i, j in zip(order, order[1:])), "unresolved tie")
        if order[0] in low and order[-1] in high:
            continue
        # Independent ellipsoid count via floors of k_i X_j/X_i.
        for pos, i in enumerate(order):
            total = ks[i]
            for j in range(4):
                if i == j:
                    continue
                left = ks[i] * (nums[j]-2) // (nums[i]+2)
                right = ks[i] * (nums[j]+2) // (nums[i]-2)
                require(left == right, "floor enclosure failed")
                total += left
            require(3 + 2*total == d-3+2*pos, "wrong slot")
        times.append(t)
        low.add(order[0])
        high.add(order[-1])
        if len(low) == len(high) == 4:
            break
    require(len(low) == len(high) == 4, "missing endpoint")
    print("PASS rank-three ellipsoid, all four top and bottom slots, t =", times)


def divisors(n):
    return [d for d in range(1, n+1) if n % d == 0]


def coeffs(N, w):
    c = {}
    for d in divisors(N):
        c[d] = w[d] - sum(c[e] for e in c if d % e == 0)
    return c


def profiles():
    tested = 0
    for N in (2, 4, 6, 8, 12, 18, 24, 30, 36, 60):
        ds = divisors(N)
        for bits in product((0, 1), repeat=len(ds)):
            w = dict(zip(ds, bits))
            c = coeffs(N, w)
            direct = 0
            for a in range(1, N+1):
                direct += w[gcd(a, N)]
                require(direct == sum(v * (a//d) for d, v in c.items()),
                        "divisor expansion")
            rho = sum(F(v, d) for d, v in c.items())
            require(sum(c.values()) == w[N] and rho == F(direct, N),
                    "moment or sign")
            require((rho > 0) == any(bits), "density")
            tested += 1
    print("PASS divisor expansion and densities for", tested, "binary profiles")


def coordinate_moments():
    checked = 0
    for n in range(3, 7):
        for a in product((-2, -1, 0, 1, 2), repeat=n):
            # Positive evaluation on the input column, signed coordinates allowed.
            val = sum((j+1) * x for j, x in enumerate(a))
            if val <= 0:
                continue
            s = sum(x != 0 for x in a)
            total = sum((j+1)*x for j, x in enumerate(a)
                        for k, y in enumerate(a) if j != k and x*y != 0)
            require(total == (s-1)*val, "ordered-pair identity")
            require((total == 0) == (s == 1), "off-axis mass")
            checked += 1
    print("PASS signed-coordinate identity on", checked, "positive columns")


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def times(k, x):
    return tuple(k*a for a in x)


def multiple(x, z):
    i = next(i for i, a in enumerate(z) if a)
    k = F(x[i], z[i])
    return bool(k and k.denominator == 1 and times(k, z) == x)


def one_alt(xs, y):
    # CGG2 (I),(P) with one alternating entry, in a rational basis.
    full = xs + [y]
    for a, b in combinations(full, 2):
        if rank([a, b]) < 2:
            return False
    for z in full:
        pool = [x for x in full if x != z]
        if z != y:
            pool.append(times(F(-1, 2), y))
        if not any(multiple(plus(u, v), z) for u, v in combinations(pool, 2)):
            return False
    return True


def sharpness(r):
    basis = [tuple(int(i == j) for j in range(r)) for i in range(r)]
    b, a = basis[:2]
    xs = [a, plus(a, b), plus(a, times(2, b)), plus(b, times(-1, a))]
    for u in basis[2:]:
        xs += [u, plus(b, times(-1, u))]
    return xs, times(2, b)


def negatives():
    # A false shortcut would discard a nonvirtual row because its sign sum is 0.
    c = coeffs(2, {1: 1, 2: 0})
    require(sum(c.values()) == 0 and sum(F(v, d) for d, v in c.items()) == F(1, 2),
            "zero net sign does not imply zero density")
    # A full progression plus odd multiples at half the period looks like one
    # denser progression. Frequency matching alone cannot reject this example.
    for k in range(1, 41):
        t = F(k, 7)
        count = int(t) + sum(v * int(2*t/d) for d, v in c.items())
        require(count == int(2*t), "subdivision countertest")
    require(2 * F(1, 2) == 1, "prime dilation hits the old level")
    xs, y = sharpness(4)
    require(not one_alt(xs[:-1], y), "unpaired direction was accepted")
    require(not one_alt(xs + [times(3, xs[0])], y), "rational tie was accepted")
    require(not multiple((1, 0), (2, 0)), "half-integral match was accepted")
    print("PASS negative controls for density, subdivision, missing partner,"
          " rational tie and half-integral match")


if __name__ == "__main__":
    endpoint_returns()
    profiles()
    coordinate_moments()
    for r in range(2, 13):
        xs, y = sharpness(r)
        require(len(xs) == 2*r and rank(xs+[y]) == r and one_alt(xs, y),
                "formal sharpness family")
    print("PASS formal q=1 matching at n=2r for r=2,...,12")
    negatives()
    print("Finite checks only. No Floer-theoretic or dynamical verification.")
