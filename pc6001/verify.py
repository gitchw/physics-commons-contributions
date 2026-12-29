"""PC-6001. Exact finite checks for proof.md. Python 3.9+, standard library."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt

D = 10**15
BEST = (56, 146, 92, 6, 30)
SECOND = (56, 136, 96, 12, 24)
WINNERS = (((3, 3, 3, 5), 7), ((3, 3, 4, 4), 6))
RUNNERS = (((2, 3, 4, 7), 7), ((2, 4, 4, 6), 6))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def atan_bounds(x):
    """Consecutive partial sums, first with 32 terms, then with 33."""
    require(0 < x < 1, "arctangent domain")
    lo = sum((-1)**i * x**(2*i+1) / (2*i+1) for i in range(32))
    return lo, lo + x**65 / 65


def constants():
    # An entry c encloses the corresponding constant in [c,c+1]/D.
    r, t = (isqrt(i*D*D) for i in (2, 3))
    half, third = atan_bounds(F(1, 2)), atan_bounds(F(1, 3))
    pi = [4*(x+y) for x, y in zip(half, third)]
    # alpha = pi/2 - atan(sqrt(2)/4). Use a tighter root internally.
    d = D*D
    b = isqrt(2*d*d)
    alpha = (pi[0]/2 - atan_bounds(F(b+1, 4*d))[1],
             pi[1]/2 - atan_bounds(F(b, 4*d))[0])

    def grid(interval):
        a, b = interval
        f = (a*D).__floor__()
        require(f <= a*D <= b*D <= f+1, "increase working precision")
        return f

    return r, t, grid(pi), grid(alpha)


C = constants()


def bounds(data):
    """Lower and upper numerators of W, common denominator 3D."""
    _, v, a, p, q = data
    coeffs = (2*v, 3*a, 3*p+4, 3*(q-p))
    base = sum(k*c for k, c in zip(coeffs, C))
    return (base + sum(min(0, k) for k in coeffs),
            base + sum(max(0, k) for k in coeffs))


def render(data):
    l, h = bounds(data)
    scale = 10**10
    lo, hi = l*scale//(3*D), -(-h*scale//(3*D))

    def fmt(n):
        return f"{n//scale}.{n%scale:010d}"

    return f"[{fmt(lo)}, {fmt(hi)}]"


def inclusion(widths, s, power):
    """Truncated powers for volume/area, or bounded compositions for count."""
    total = 0
    for j in range(len(widths)+1):
        for sub in combinations(widths, j):
            t = s - sum(sub)
            term = max(t, 0)**power if power else comb(max(t-j+3, 0), 3)
            total += (-1)**j * term
    return total


def box(u, s):
    n = inclusion(u, s, 0)
    v = inclusion(u, s, 3)
    area = sum(inclusion(u[:i]+u[i+1:], s-b, 2)
               for i in range(4) for b in (0, u[i]))
    length = [0, 0]
    for i, j in combinations(range(4), 2):
        c, d = (u[k] for k in range(4) if k not in (i, j))
        for x, y in product(range(2), repeat=2):
            r = s - x*u[i] - y*u[j]
            length[x ^ y] += max(0, min(c, r)-max(0, r-d))
    return (n, v, area, *length)


def twin(m, h, k):
    # Seam deletion. The last two entries are formal angle coefficients.
    left, right = (box((z, m, m, m), m) for z in (h, k))
    seam = (comb(m+2, 2), 0, 2*m*m, 3*m, 3*m)
    return tuple(x+y-z for x, y, z in zip(left, right, seam))


def check_cutoffs():
    # The excluded cases grow monotonically. The triangular base alone at
    # m=9 has mean term 27*pi. The box at m=15 contains the indicated rod.
    require(bounds((0, 0, 162, 27, 27))[0] > 352*3*D, "twin cutoff")
    require(bounds((0, 6*13, 4*27, 30, 30))[0] > 352*3*D, "box cutoff")


def enumerate_all():
    check_cutoffs()
    nums = [0, 0]
    eligible = [0, 0]
    short = {}

    def consider(family, key, data):
        nums[family] += 1
        if data[0] < 56:
            return
        eligible[family] += 1
        lo, hi = bounds(data)
        if lo <= 352*3*D:
            require(hi < 352*3*D, "unresolved comparison")
            short[key] = data

    for u in combinations_with_replacement(range(1, 15), 4):
        for s in range(u[-1], sum(u)//2+1):
            consider(0, (u, s), box(u, s))
    for m in range(1, 9):
        for h, k in combinations_with_replacement(range(1, m+1), 2):
            consider(1, ("twin", m, h, k), twin(m, h, k))
    expected = {key: BEST for key in WINNERS}
    expected.update({key: SECOND for key in RUNNERS})
    require(short == expected, "unexpected sub-352 list")
    require(bounds(BEST)[1] < bounds(SECOND)[0], "overlapping enclosures")
    print("boxes, twins considered:", *nums)
    print("boxes, twins with >=56 sites:", *eligible)
    for key in WINNERS + RUNNERS:
        print("below 352:", key, short[key], render(short[key]))


def points(u, s):
    return [x for x in product(*(range(w+1) for w in u)) if sum(x) == s]


def xyz(x):
    a, b, c, d = x
    return a+b, a+c, a+d


def distances(X):
    require(len(X) == 56 and len(set(X)) == 56, "wrong number of distinct points")
    require(all(len(x) == 4 and all(type(v) is int for v in x) for x in X),
            "expected integer quadruples")
    require(len(set(map(sum, X))) == 1, "points in different slices")
    Y = list(map(xyz, X))
    contacts = []
    diam2 = 0
    for i, j in combinations(range(56), 2):
        v = tuple(a-b for a, b in zip(Y[i], Y[j]))
        sq = 2*sum(t*t for t in v)
        require(sq == 2*sum((a-b)**2 for a, b in zip(X[i], X[j])) and sq >= 4,
                "distance error")
        if sq == 4:
            contacts.append((i, j, v))
        diam2 = max(diam2, sq)
    return contacts, diam2


def rigid_rows(X):
    # Coordinate translations and rotations about the origin.
    Y = list(map(xyz, X))
    for k in range(3):
        yield {3*i+k: 1 for i in range(len(X))}
    for j, k in combinations(range(3), 2):
        row = {}
        for i, y in enumerate(Y):
            row[3*i+j], row[3*i+k] = -y[k], y[j]
        yield row


def extended_rows(X, edges):
    rows = []
    for i, j, v in edges:
        row = {3*i+k: x for k, x in enumerate(v) if x}
        row.update({3*j+k: -x for k, x in enumerate(v) if x})
        rows.append(row)
    rows.extend(rigid_rows(X))
    return rows


def solve_integer(rows):
    """Return N,D for the left inverse (N/D) of the augmented matrix."""
    n = 168
    width = n+len(rows)
    a = [[0]*width for _ in range(n)]
    for col, sparse in enumerate(rows):
        for i, x in sparse.items():
            a[i][n+col] = x
            for j, y in sparse.items():
                a[i][j] += x*y
    # Bareiss elimination on [M^T M | M^T], then back-substitution.
    prev = 1
    for k, pivot in enumerate(a):
        h = pivot[k]
        require(h > 0, "singular augmented Gram matrix")
        for i in range(k+1, n):
            row = a[i]
            t = row[k]
            for j in range(k+1, width):
                row[j], rem = divmod(h*row[j]-t*pivot[j], prev)
                require(rem == 0, "non-exact forward division")
        prev = h
    den = prev
    num = [None]*n
    for k in reversed(range(n)):
        row = a[k]
        rhs = [den*x for x in row[n:]]
        for j in range(k+1, n):
            t = row[j]
            if t:
                rhs = [x-t*y for x, y in zip(rhs, num[j])]
        for i, x in enumerate(rhs):
            rhs[i], rem = divmod(x, row[k])
            require(rem == 0, "non-exact back division")
        num[k] = rhs
    return num, den


def check_inverse(rows, edges, num, den):
    """Verify a left-inverse identity and two bounds, without trusting the solve."""
    require(den > 0 and len(num) == 168, "bad inverse scale or dimension")
    require(len(rows) == len(edges)+6, "unexpected augmented rows")
    for k, line in enumerate(num):
        require(len(line) == len(rows), "wrong row length")
        diff = [0]*168
        diff[k] = -den
        for t, sparse in zip(line, rows):
            for j, x in sparse.items():
                diff[j] += t*x
        require(not any(diff), "left inverse identity failed")

    max_q = max_lq = 0
    for col in range(len(edges)):
        q = [line[col] for line in num]
        lq = [0]*168
        for i, j, _ in edges:
            for k in range(3):
                diff = q[3*i+k]-q[3*j+k]
                lq[3*i+k] += diff
                lq[3*j+k] -= diff
        max_q = max(max_q, sum(t*t for t in q))
        max_lq = max(max_lq, sum(t*t for t in lq))
    require(9*max_q <= 4*den**2, "contact column norm")
    require(25*max_lq <= 441*den**2, "Laplacian column norm")
    return tuple(isqrt(10**12*w)//den+1 for w in (max_q, max_lq))


def check_stability_constants():
    root2, root3, pi, alpha = C
    # Units here are 1/(12D). For each edge, bound the linear weight
    # from both sides and the quadratic remainder from above.
    for t, o, b, a, h in [(2, 2, 0, 0, 0), (1, 1, 2, 0, 0),
                          (1, 0, 2, 1, -1), (0, 1, 2, 0, 1)]:
        def weight(r, g, p, z):
            return (t+2*o)*r + 2*b*g + 3*(a*p+h*z)
        lo = weight(root2, root3, pi, alpha+(h < 0))
        hi = weight(root2+1, root3+1, pi+1, alpha+(h > 0))
        require(10*lo >= 7*12*D and 5*hi <= 6*12*D, "linear weights")
        require(41*(t+2*o)*(root2+1) + 40*b*(root3+1) <= 40*9*D,
                "quadratic weights")
    require(3*root3 > 5*D, "cubic determinant estimate")
    require(3*root2 > 4*D and 15*root2 > 21*D, "column estimates")
    require(F(7, 10) - F(17, 10)*3*F(1, 8) == F(1, 16), "local slope")


def main():
    print("constant lower numerators, denominator", D, ":", *C)
    enumerate_all()
    for key, diam in zip(WINNERS, (88, 80)):
        X = points(*key)
        edges, diam2 = distances(X)
        require(diam2 == diam and len(edges) == 222, "contact geometry")
        print(key, "pairs 1540, contacts", len(edges), "diameter^2", diam2)
        rows = extended_rows(X, edges)
        num, den = solve_integer(rows)
        upper = check_inverse(rows, edges, num, den)
        print("norm upper bounds for Q, LQ columns (millionths):", *upper)
    check_stability_constants()
    print("PASS: finite comparisons, distances, left inverses and stability constants")


if __name__ == "__main__":
    main()
