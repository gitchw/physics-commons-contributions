"""Supplementary checks for PC-91612. Only Python's standard library is used."""

from fractions import Fraction as F
from math import comb


def require(test, what):
    if not test:
        raise ValueError(what)


def sums(K, W, x, removed, interior=False):
    """Sum W^d (K^(d+1-removed) - 1) x^j, j=floor(d/2), d>=2.
    For the interior use max(j,2). Return sum and two weighted moments.
    """
    def part(c):
        t = x * (W*c)**2
        require(0 < t < 1, "geometric ratio")
        mass, moment = t/(1-t), t/(1-t)**2
        if interior:
            mass += (x-1)*t
            moment += (x-1)*t
        total = degree = power = F(0)
        for b in (0, 1):
            # d = 2j+b. The first pair in the interior has power 2.
            weight = c**(1-removed)*(W*c)**b
            total += weight * mass
            degree += weight * (2*moment + b*mass)
            power += weight * (moment + (x*t if interior else 0))
        return total, degree, power

    return tuple(a-b for a, b in zip(part(K), part(F(1))))


def constants(Q=512, report=False):
    r, E, B, K, W = F(1, 64), F("1.12"), F("1.08"), F("1.26"), F("1.15")
    x, y = 1/(Q*r), r*E*B
    require((1+y)**4 < B, "branch recursion")
    require(E*(r+(1+2*r)*(B-1)) < 2*(E-1)/(E+1), "rooted cluster")
    require(4*y < 1 and (E*B)**2 < K*K*(1-4*y), "marked tree")
    require(2*x < 1, "power moment")
    a, b, c = sums(K, W, x, 2, True)
    for d, linear in ((2, 2), (3, 1)):
        term = linear * W**d / Q
        a, b, c = a+term, b+d*term, c+term
    side = W*x*(K-1) + sums(K, W, x, 1)[0]
    whole = W*x*(K*K-1) + sums(K, W, x, 0)[0]
    values = a, b/W, c/W, side, whole
    for name, v, bound in zip(("interior", "w derivative", "z derivative",
                               "side", "whole"),
                              values, ("0.14", "0.60", "0.28", "0.49", "0.76")):
        if report:
            print(f"{name:13} {float(v):.9f} < {bound} (exact comparison)")
        require(v < F(bound), name)
    require(F(".49")/W < F(".43"), "side factor")
    require((F(".86")*F(".57"))**2/F("1.60") > F(".14"), "lower amplitude")
    require((F("1.14")*F("1.43"))**2/F(".40") < 7, "upper amplitude")
    require(W + F(".76") + ((W+F(".49"))**2+7)/F(".01") < 1000, "pole")
    require(1000*W/F(".14") < 10000, "relative error")
    require(10000 * F(114, 115)**2000 < F(".001"), "width 2000")


def edge_sets(m, n):
    """Enumerate spanning subgraphs of the grid with all sites present."""
    N = m*n
    edges = [(i, i+1) for i in range(N) if (i+1) % m]
    edges += [(i, i+m) for i in range(N-m)]
    for mask in range(1 << len(edges)):
        labels = list(range(N))
        active = mask
        while active:
            a, b = edges[(active & -active).bit_length()-1]
            v, w = labels[a], labels[b]
            if v != w:
                labels = [v if t == w else t for t in labels]
            active &= active-1
        yield labels, (-1)**mask.bit_count()


def sectors(m, n):
    """Compute both sector polynomials after dividing by q^(mn)."""
    N = m*n
    weights = {}
    for labels, sign in edge_sets(m, n):
        left, right = set(labels[::m]), set(labels[m-1::m])
        key = N-len(set(labels)), len(left | right), len(left & right)
        weights[key] = weights.get(key, 0) + sign

    out = []
    for unequal in (False, True):
        coeff = [0]*(N+1)
        for (p, t, u), count in weights.items():
            both = u if unequal else 0
            for i in range(t-both+1):
                for j in range(both+1):
                    coeff[p+i+j] += (count * comb(t-both, i) * (-1)**i
                                     * comb(both, j) * (-2)**j)
        out.append(coeff)
    return out


def log_coeff(a, k):
    """Use a' = a (log a)' as a formal identity."""
    require(a[0] == 1, "nonunit")
    b = [F(0)]
    for j in range(1, k+1):
        v = sum(i*b[i]*a[j-i] for i in range(1, j))
        b.append(a[j] - F(v, j))
    return b


def pin_count(m, n, q, right):
    """Independent integer check by assigning actual colors, left pin 0."""
    row = []

    def fill():
        i = len(row)
        if i == m*n:
            return 1
        total = 0
        for c in range(q):
            if c == (row[-1] if i % m else 0):
                continue
            if (i >= m and c == row[i-m]) or ((i+1) % m == 0 and c == right):
                continue
            row.append(c)
            total += fill()
            row.pop()
        return total

    return fill()


def grid_test(sign=1, ends=True, report=False):
    count = 0
    for m, ns in ((2, (2, 3, 4)), (3, (2, 3)), (4, (2, 3)), (5, (2,))):
        last = None
        for n in ns:
            ab = sectors(m, n)
            for right, a in enumerate(ab):
                got = sum(v*4**(m*n-i) for i, v in enumerate(a))
                require(got == pin_count(m, n, 4, right), "pin count")
            u, v = (log_coeff(a, m+2) for a in ab)
            D = [sign*(-1)**(m+1)*(a-b) for a, b in zip(u, v)]
            require(D[:m] == [0]*m and D[m] == n, "leading sign")
            require(D[m+1] == n*(5-m) + (2*m-4 if ends else 0), "row ends")
            if last is not None:
                # Taking the length difference eliminates all end terms
                # through order m+2 once the shorter strip has >=2 rows.
                slope = D[m+2]-last
                expect = F((5-m)**2 - 11*m + 17, 2)
                if m == 2:
                    expect += F(3, 2)
                require(slope == expect, "second coefficient")
                if report:
                    print(f"m={m} n={n-1}->{n} normalized order-two slope = {slope}")
            last = D[m+2]
            count += 1
    if report:
        print(f"{count} grids, two pinned counts each, signs and row-end terms passed")


def connected_pairs(m, n):
    """Count ordered left/right pairs in a common edge component.
    Divide by the unmarked sum and normalize by (-z)^(m-1).
    """
    num, den = [0]*3, [0]*3
    for labels, sign in edge_sets(m, n):
        power = m*n-len(set(labels))
        if power <= 2:
            den[power] += sign
        i = power-(m-1)
        if 0 <= i <= 2:
            pairs = sum(a == b for a in labels[::m] for b in labels[m-1::m])
            num[i] += (-1)**(m-1)*sign*pairs
    require(den[0] == 1, "denominator")
    for k in (1, 2):
        num[k] -= sum(den[i]*num[k-i] for i in range(1, k+1))
    return num


def renewal(report=False, skip_cut=False):
    # General clean-ended crossings U are obtained from the smaller
    # unpinned grid. Invert U = J + JU in the step variable.
    U, J = {1: [1, 0, 0]}, {1: [1, 0, 0]}
    for d in range(2, 6):
        lo, hi = (connected_pairs(d-1, n) for n in (2, 3))
        U[d] = [b-a for a, b in zip(lo, hi)]
        J[d] = U[d].copy()
        for i in range(1, d):
            if skip_cut and i == 1:
                continue
            for k in range(3):
                J[d][k] -= sum(J[i][j]*U[d-i][k-j] for j in range(k+1))
        require(J[d][0] == 0, "straight row cut")
        require(J[d][1] == {2: -2, 3: 1}.get(d, 0), "linear interior")
    # J(w0,z)=1 with w0=1+z+c*z^2. Terms d>=6 start at order 3.
    c = -sum(J[d][2]+d*J[d][1] for d in range(2, 6))
    require(c == 6, "pole curvature")
    if report:
        print("interior quadratic coefficients d=2..5:", [J[d][2] for d in range(2, 6)])
        print("unpinned component test: w0 = 1 + z + 6 z^2 + O(z^3)")


def angles(half_step=False):
    for m in range(2, 102):
        # Exact angles in units of pi. Our selected direction should
        # give positive real leading splitting, and the ray pi negative.
        theta = 1-F(1, 2*m if half_step else m)
        require((m-1-m*theta) % 2 == 0, "extremal phase")
        require((m-1-m) % 2 == 1, "axis phase")


def negative(name, test, expected):
    try:
        test()
    except ValueError as exc:
        require(str(exc) == expected, "wrong reason")
        print(f"rejected {name} ({exc})")
    else:
        raise ValueError("missed mutation: " + name)


if __name__ == "__main__":
    constants(report=True)
    grid_test(report=True)
    renewal(report=True)
    angles()
    print("extremal phase and negative axis passed for m=2..101")
    negative("same bounds with Q=480", lambda: constants(480), "interior")
    negative("reversed splitting", lambda: grid_test(-1), "leading sign")
    negative("omitted row-end term", lambda: grid_test(ends=False), "row ends")
    negative("skipped join", lambda: renewal(skip_cut=True), "straight row cut")
    negative("half-angle shift", lambda: angles(True), "extremal phase")
    print("PASS: supplementary arithmetic and finite-graph tests only")
