"""Finite checks for PC-10769. Only integer arithmetic is trusted for certificates."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import perm


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rejects(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise RuntimeError("negative case was accepted")


def assignments(d, target, length, k):
    """Compressed graph. Vertices 0,...,k-1 are marked critical labels."""
    size = len(target)
    require(d >= 2 and k == 2*d-2 and k <= size and len(length) == size, "size")
    require(all(0 <= v < size for v in target), "target")
    require(all(b > 0 for b in length), "length")
    indeg = Counter(target)
    total = d ** (sum(length) - size)
    for v in range(size):
        b = indeg[v]
        require((v < k or b >= 2) and b <= d, "capacity or redundant junction")
        total *= perm(d, b)
        w = v
        for _ in range(size):
            w = target[w]
            if w < k:
                break
        else:
            raise ValueError("cycle without a critical point")
    return total


def brute(d, target, length, k):
    """Enumerate independent words on leaves. Compare ALL common prefix lengths."""
    roots, paths = [], []
    for i in range(k):
        path = []
        u = i
        while True:
            path.extend((u, j) for j in range(length[u]))
            u = target[u]
            if u < k:
                break
        roots.append(u)
        paths.append(path[::-1])
    pairs = []
    for i, j in combinations(range(k), 2):
        if roots[i] == roots[j]:
            shared = len(set(paths[i]) & set(paths[j]))
            pairs.append((i, j, shared))
    ans = 0
    words = [list(product(range(d), repeat=len(path))) for path in paths]
    for w in product(*words):
        if all(w[i][:s] == w[j][:s] and w[i][s] != w[j][s] for i, j, s in pairs):
            ans += 1
    return ans


def tree_checks():
    cases = 0
    for d, k, t in [(2, 2, (0, 0)), (2, 2, (1, 0)), (2, 2, (2, 2, 0)),
                    (3, 4, (4, 4, 0, 2, 0)), (3, 4, (4, 4, 4, 1, 2)),
                    (3, 4, (4, 4, 5, 1, 5, 0)), (3, 4, (4, 4, 5, 5, 1, 1))]:
        for L in product((1, 2), repeat=len(t)):
            if sum(L) > 7 and d == 3:
                continue
            require(assignments(d, t, L, k) == brute(d, t, L, k), "inverse count")
            cases += 1
    rejects(assignments, 3, (0, 0, 0, 0), (2, 2, 2, 2), 4)
    rejects(assignments, 2, (2, 3, 3, 2), (1, 1, 1, 1), 2)
    rejects(assignments, 2, (2, 1, 0), (1, 1, 1), 2)
    rejects(assignments, 2, (0, 1), (0, 2), 2)
    require(brute(2, (2, 2, 0), (2, 2, 2), 2) == 32, "merger factor")
    require(brute(2, (0, 0), (4, 4), 2) == 128, "no premature merger")
    print("PASS inverse-tree count vs leaf words:", cases, "cases")
    print("PASS degree 2: two residual paths of length 4, exact shared tail 2 -> 32, tail 0 -> 128")
    print("PASS rejected excess indegree, regular cycle, unary junction, zero length")
    for B, H, extra in product(range(1, 13), range(1, 10), range(60)):
        L = H + 1 + 7 + 3 + extra
        q, s = divmod(L - 1 - 7 - 3 - H, B)
        h = H + s
        require(H <= h < H + B and q >= 0 and L == 7 + 1 + h + q*B + 3, "block")
    print("PASS long-arrow accounting: 6480 cases")


# Closed real intervals [lo/S, hi/S]. Every non-integral endpoint is rounded out.
S = 10**100
RAD = S // 10**36


class I:
    def __init__(self, lo, hi=None):
        self.l = lo
        self.h = lo if hi is None else hi
        require(self.l <= self.h, "empty interval")

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, y):
        return I(self.l + y.l, self.h + y.h)

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        vals = (self.l*y.l, self.l*y.h, self.h*y.l, self.h*y.h)
        return I(min(vals)//S, -((-max(vals))//S))

    def reciprocal(self):
        require(self.l > 0, "denominator not separated from zero")
        return I(S*S//self.h, -((-S*S)//self.l))

    def widthbox(self, r):
        return I(self.l-r, self.h+r)

    def mid(self):
        return I((self.l+self.h)//2)

    def separated(self, y):
        return self.h < y.l or y.h < self.l

    def mag(self):
        return max(abs(self.l), abs(self.h))


def rounding_checks():
    # Compare the interval endpoints with exact rational extrema.
    xs = [-2*S-17, -S, -1, 0, 1, 3, S+9, 2*S]
    count = 0
    for (a, b), (c, d) in product(combinations_with_replacement(xs, 2), repeat=2):
        u, v = I(a, b), I(c, d)
        checks = [(u*v, [Fraction(x*y, S) for x in (a, b) for y in (c, d)]),
                  (u-v, [x-y for x in (a, b) for y in (c, d)])]
        if c > 0:
            checks.append((v.reciprocal(), [Fraction(S*S, d), Fraction(S*S, c)]))
        for result, vals in checks:
            require(0 <= min(vals)-result.l < 1 and 0 <= result.h-max(vals) < 1, "rounding")
            count += 1
    print("PASS interval operations vs rational endpoints:", count, "cases")


class Z:
    def __init__(self, x, y):
        self.x, self.y = x, y

    def __add__(self, z):
        return Z(self.x+z.x, self.y+z.y)

    def __neg__(self):
        return Z(-self.x, -self.y)

    def __sub__(self, z):
        return self + (-z)

    def __mul__(self, z):
        return Z(self.x*z.x-self.y*z.y, self.x*z.y+self.y*z.x)

    def inv(self):
        q = (self.x*self.x + self.y*self.y).reciprocal()
        return Z(self.x*q, -self.y*q)

    def norm(self):
        # Upper bound times S for the induced real infinity norm of multiplication.
        return self.x.mag() + self.y.mag()

    def mid(self):
        return Z(self.x.mid(), self.y.mid())

    def box(self):
        return Z(self.x.widthbox(RAD), self.y.widthbox(RAD))

    def apart(self, z):
        return self.x.separated(z.x) or self.y.separated(z.y)


def z(re, im):
    return Z(I(int(Fraction(re)*S)), I(int(Fraction(im)*S)))


ZERO, ONE, J = z(0, 0), z(1, 0), z(0, 1)


def paths(a, b, n, m):
    # g(z)=(z^2+a)/(z^2+b). Store the image and its two parameter derivatives.
    def follow(start, count):
        w, u, v = start
        orbit = [(w, u, v)]
        for _ in range(1, count):
            t = w*w
            r = (t+b).inv()
            y = (t+a)*r
            c = (w+w)*(ONE-y)*r
            w, u, v = y, c*u+r, c*v-y*r
            orbit.append((w, u, v))
        return orbit

    s = b.inv()
    left = follow((a*s, s, -a*s*s), n+1)
    right = follow((ONE, ZERO, ZERO), m+1)
    # Opposite immediate predecessors force exactly the same next point.
    first = tuple(x+y for x, y in zip(left[n-2], right[m-2]))
    second = left[n]
    regular = [row[0] for row in left[:n] + right[:m-1]]
    return (first, second), regular


def inverse(rows):
    (_, a, b), (_, c, d) = rows
    t = (a*d-b*c).inv()
    return ((d*t, -b*t), (-c*t, a*t))


def step(rows):
    return [x*rows[0][0] + y*rows[1][0] for x, y in inverse(rows)]


def certify(n, m, seed, bound):
    a, b = z(*seed[:2]), z(*seed[2:])
    for _ in range(5):
        da, db = step(paths(a, b, n, m)[0])
        a, b = (a-da).mid(), (b-db).mid()
    center = paths(a, b, n, m)[0]
    A, B = a.box(), b.box()
    require(A.apart(B), "degree drop")
    require(max((A-J).norm(), (B+J).norm())*bound < S, "distance bound")
    rows, pts = paths(A, B, n, m)
    # The exact complex matrix inverse at the center is enclosed by inverse(center).
    require(2 * max(u.norm() for u in step(center)) < RAD, "residual")
    for i, (x, y) in enumerate(inverse(center)):
        norm = 0
        for j in range(2):
            e = ONE if i == j else ZERO
            norm += (e - x*rows[0][j+1] - y*rows[1][j+1]).norm()
        require(2 * norm < S, "contraction")
    require(all(u.apart(v) for u, v in combinations(pts+[ZERO], 2)), "early collision")
    return A, B


def orbit_checks():
    # Decimal centers found by numerical Newton iteration. Certification uses no floats.
    samples = [
        (12, 12, "0.005608759231414416 1.0018470567617241 -0.0022855336719896746 -1.0018598806426482", 100),
        (16, 15, "0.00005922533113393145 1.000163796497224 -0.000006433845650912355 -0.999927882404095", 4000),
        (18, 20, "0.00003729338748367036 1.0000471166666056 -0.00002417890034943008 -1.0000290892102668", 10000),
        (22, 22, "-0.000005532350757927722 0.9999981558610868 0.000002253920210461792 -0.9999981558735941", 100000),
        (22, 22, "-0.000008810072191522126 0.9999866809050589 0.000005532021596011429 -0.9999932379290352", 40000),
    ]
    boxes = []
    for n, m, seed, bound in samples:
        A, B = certify(n, m, seed.split(), bound)
        require(all(A.apart(x) or B.apart(y) for x, y in boxes), "repeated certificate")
        boxes.append((A, B))
        print(f"PASS certified (n,m,h)=({n},{m},1), period {n+1}, max coefficient distance < 1/{bound}")
    rejects(certify, 22, 22, samples[-1][2].split(), 10**9)
    rejects(certify, 12, 12, ["0", "1", "0", "1"], 100)
    rejects(I(-1, 1).reciprocal)
    print("PASS rejected false distance, degenerate seed and unresolved denominator")
    print("Finite tests only. The general theorems require expert review.")


if __name__ == "__main__":
    tree_checks()
    rounding_checks()
    orbit_checks()
