"""Exact, single-process checks for PC-91331. Python 3.9+ standard library."""
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from math import isqrt

SIZES = range(65, 72)
R = range(3)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def translate(a, p):
    return min(tuple(sorted((x-y) % p for x in a)) for y in a)


def canonical(a, b, p):
    return min(tuple(sorted(translate([i*k for i in t], p) for t in (a, b)))
               for k in range(1, p))


def adj(a, p):
    return [sum((i-j) % p == k for i in a for j in a)-(k == 0) for k in range(p)]


def counts(a, b, p):
    u, v = adj(a, p), adj(b, p)
    return tuple(sum(u[i]*v[(i-j) % p] for i in range(p))+(j == 0) for j in range(p))


def small_tests():
    # k counts the gates, not the orbits, with the larger B.
    for n in SIZES:
        f = n-64
        require(all((2*k-64)**2*Q(72-n, 8) != (4*(Q(n, 3)-f)-64)**2
                    for k in range(65)), "involution root count")
    print("PASS order 2: all seven saturated cases excluded by integer counts")
    for n in SIZES:
        for f in range(n % 3, n+1, 3):
            m = (n-f)//3
            if m < 20 or m+f < 25 or (n > 65 and f and m+f == 25) or 9*f > n:
                continue
            # Outward rounding to a larger interval on a rational grid.
            scale = 1000
            l = Q(isqrt((72-n)*scale**2//72), scale)
            u = Q(1+isqrt((n-51)*scale**2//144), scale)
            mean = (Q(n, 3)-f)/(n-f)
            second = (Q(n, 6)-f)/(n-f)
            delta = second-(l+u)*mean+l*u
            require((delta <= 0) == ((n, f) == (70, 7)), "third-order interval")
            print(f"p=3 repeated spectra N={n} f={f} outer [{l},{u}] residual {delta}")


def spectra():
    # Include both proper factors only. Pure translations are discussed separately.
    expected = [
        [(), (2,), (0,), (), ()],
        [(0,), (0, 3), (), (), ()],
        [(1,), (), (), (), ()],
        [(0, 2), (2,), (), (), ()],
        [(1, 3), (0, 3), (), (), ()],
        [(0, 2, 4), (1, 4, 7), (0,), (0,), ()],
        [(1, 3, 5), (2,), (), (), ()],
    ]
    out = {n: [] for n in SIZES}
    free = set()
    intermediate = set()
    for p in (2, 3, 5, 7, 11, 13):
        types = {translate((0, x, y), p) for x, y in combinations_with_replacement(range(p), 2)
                 if y}
        pairs = {canonical(a, b, p) for a, b in combinations_with_replacement(types, 2)}
        for n in SIZES:
            left = set()
            for a, b in sorted(pairs):
                A = counts(a, b, p)
                for f in range(n % p, n+1, p):
                    m = (n-f)//p
                    if (f and a != b) or m < max(A[1:]) or m+f < A[0]:
                        continue
                    if f and n > 65 and m+f == A[0]:
                        continue
                    if f and f*(17 if len(set(a)) == 3 else 9) > n:
                        continue
                    if p == 2 and m == 32:
                        continue
                    if p == 3 and len(set(a)) == len(set(b)) == 2 and (n, f) != (70, 7):
                        continue
                    if p >= 5:
                        intermediate.add((p, n, f, a, b, A))
                        print(f"pre-certificate p={p} N={n} f={f} {a} {b} A={A}")
                        if f:
                            require((p, n, f, a, A) in [
                                (5, k, k-65, (0, 1, 2), (15, 13, 12, 12, 13))
                                for k in (68, 69)] + [
                                (7, k, k-63, (0, 1, 3), (11, 9, 9, 9, 9, 9, 9))
                                for k in (65, 66)], "unexpected fixed spectrum")
                            continue
                        if p == 13:
                            require(n == 65 and (a, b) == canonical((0, 1, 4), (0, 2, 7), p)
                                    and A == (5,)*13, "order 13")
                            continue
                        if min(len(set(a)), len(set(b))) == 2:
                            require(n == 70 and (p, a, b, A) in (
                                (5, (0, 0, 1), (0, 1, 3), (13, 12, 14, 14, 12)),
                                (7, (0, 0, 1), (0, 2, 4), (9, 8, 10, 10, 10, 10, 8))),
                                "unexpected mixed spectrum")
                            require((2*m) % 3 != 0, "half-valued row")
                            continue
                        free.add((p, a, b))
                    left.add(f)
            if p == 11:
                require(not left, "order 11")
            else:
                out[n].append(tuple(sorted(left)))
    # Bidirectional check of every row of the intermediate table in Section 3.
    rows = [
        (5, "012", "012", [(68, 3), (69, 4)], (15, 13, 12)),
        (5, "001", "013", [(70, 0)], (13, 12, 14)),
        (5, "012", "013", [(65, 0), (70, 0)], (13, 13, 13)),
        (7, "013", "013", [(65, 2), (66, 3)], (11, 9, 9, 9)),
        (7, "001", "024", [(70, 0)], (9, 8, 10, 10)),
        (7, "012", "014", [(70, 0)], (9, 9, 10, 9)),
        (13, "014", "027", [(65, 0)], (5,)*7),
    ]
    listed = {(p, n, f, tuple(map(int, a)), tuple(map(int, b)), A+A[:0:-1])
              for p, a, b, cases, A in rows for n, f in cases}
    require(intermediate == listed, "intermediate table")
    d = [Q(n-3*f, 63) for p, n, f, a, b, A in intermediate if p == 7 and f]
    require(min(d) == Q(57, 63) > Q(4, 7), "free diagonal mean")
    print("PASS intermediate table: 10 cases, minimum free D for fixed p=7 is 57/63")
    require(len(listed) == 10, "number of cases")
    require(list(out.values()) == expected, "remaining fixed counts")
    require(free == {(5, (0, 1, 2), (0, 1, 3)), (7, (0, 1, 2), (0, 1, 4))}, "remaining free types")
    print("PASS table for two nonidentity factors, columns p=2,3,5,7,13")
    for n, row in out.items():
        print(n, *row)


def correlations(P, a, b, p):
    h = [0]*p
    for i, j in product(R, repeat=2):
        h[(a[i]-b[j]) % p] += P[i][j]
    return [sum(h[i]*h[i-k] for i in range(p)) for k in range(p)]


def affine(x, y, z, w):
    return ((x, y, 1-x-y), (z, w, 1-z-w),
            (1-x-z, 1-y-w, x+y+z+w-1))


MULT = (
    (-437, 526, -941, 115, 786),
    (-430, -964, 630, 213, 895),
    (-1589, 1822, 475, 2179, 1146),
    (-1016, 694, -41, 1255, 1110),
    (206, 995, -450, -24, -1397),
    (458, -265, -141, -462, 268),
)


def cubic(P, coeff):
    corr = correlations(P, (0, 1, 4), (0, 2, 7), 13)
    (x, y, _), (z, w, _), _ = P
    return sum((8*c-5)*sum(d*v for d, v in zip(row, (1, x, y, z, w)))
               for c, row in zip(corr[1:7], coeff)) - 1548*(y-z)


def point5(t, c, r2):
    return (6*t-4*t*t-2*t*c+c*c-5*r2, 6*c-4*c*c-2*t*c+t*t,
            -20*t+64*c+9*t*t-120*c*c-5*t*c)


def identities():
    # Four evaluations per variable prove each identity of individual degree <= 3.
    for x, y, z, w in product(range(4), repeat=4):
        P = affine(x, y, z, w)
        require(cubic(P, MULT) == 0, "cubic identity")
        t = 1-w
        c = Q(P[0][2]+P[2][0], 2)
        r = Q(P[0][2]-P[2][0], 2)
        require(tuple(correlations(P, R, R, 5)[1:3]) == point5(t, c, r*r)[:2],
                "order 5 reduction")
        X, Y, Z = P[2]
        require(correlations(P, (0, 0, 1), (0, 1, 3), 5)[2] == 2-Z*Z-X*Y,
                "mixed order 5")
        require(correlations(P, (0, 0, 1), (0, 2, 4), 7)[3] == 1+X*Z+Y*Y,
                "mixed order 7")
    print("PASS order 5, 7 and 13 polynomial identities on 4^4 interpolation grid")
    bad = ((-436,)+MULT[0][1:],)+MULT[1:]
    require(cubic(affine(0, 0, 0, 0), bad) != 0, "mutated multiplier survived")
    print("PASS negative: one changed coefficient fails the cubic identity")

def boxes(n):
    # All lower/upper endpoints have common denominator L. F and the
    # correlations below use denominator L^2, except 200*r^2.
    L = 4096
    goal = -Q(145, 24)*Q(n, 65)
    stack = [(0, 0, L)]
    leaves = [0]*4
    depth = 0
    area = 0
    while stack:
        t, c, h = stack.pop()
        depth = max(depth, L.bit_length()-h.bit_length())
        T, C = t+h, c+h
        low = max(0, 40*(6*t*L-4*T*T-2*T*C+c*c)-n*L*L)
        high = min(200*C*C, 50*T*T, 40*(6*T*L-4*t*t-2*t*c+C*C)-n*L*L)
        if t+2*c > 2*L:
            j = 0
        elif 40*(6*c*L-4*C*C-2*T*C+t*t) > n*L*L:
            j = 1
        elif low > high:
            j = 2
        elif (-20*T*L+64*c*L+9*t*t-120*C*C-5*T*C)*goal.denominator > goal.numerator*L*L:
            j = 3
        else:
            require(h > 1, "unresolved box")
            k = h//2
            stack.extend((i, j, k) for i in (t, t+k) for j in (c, c+k))
            continue
        area += h*h
        leaves[j] += 1
    require(area == L*L, "partition area")
    print(f"PASS p=5 N={n} strict lower bound {goal}, leaf counts {leaves}, depth {depth}")


def controls5():
    for n in (68, 69):
        u = Q(n, 40)
        t, c = Q(1, 2), Q(3, 4)
        r2 = (point5(t, c, 0)[0]-u)/5
        v1, v2, F = point5(t, c, r2)
        require(t+2*c == 2 and 0 <= r2 <= min(c*c, t*t/4) and v1 == u and v2 > u
                and F < -Q(145, 24)*Q(n, 65), "missing constraint control")
        t, c = Q(1, 2), Q(2, 5)
        r2 = (point5(t, c, 0)[0]-u)/5
        v1, v2, F = point5(t, c, r2)
        require(t+2*c < 2 and 0 <= r2 <= min(c*c, t*t/4) and v1 == u and v2 < u
                and -Q(145, 24)*Q(n, 65) < F < 0, "stronger bound control")
    print("PASS negatives: dropping c2 cap or requiring F>0 fails at explicit points")


# Independent regression using raw matrix entries. A pair encodes a+b*omega
# with 1+omega+omega^2=0. Gate matrices are normalized by sqrt(scale).
O, E, W = (0, 0), (1, 0), (0, 1)
ROOTS = (E, W, (-1, -1))


def mul(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c-b*d


def conj(x):
    a, b = x
    return a-b, -b


def mm(A, B):
    def entry(i, j):
        vals = [mul(A[3*i+k], B[3*k+j]) for k in R]
        return tuple(map(sum, zip(*vals)))
    return tuple(entry(i, j) for i, j in product(R, repeat=2))


def star(A):
    return tuple(conj(A[3*j+i]) for i, j in product(R, repeat=2))


def ray(A):
    v = next(x for x in A if x != O)
    d = mul(v, conj(v))[0]
    def divide(x):
        a, b = mul(x, conj(v))
        require(a % d == b % d == 0, "integral ray normalization")
        return a//d, b//d
    return tuple(map(divide, A))


def scale(A):
    if len(A) != 9:
        return 0
    P = mm(star(A), A)
    d = P[0][0]
    return d if d > 0 and all(P[3*i+j] == ((d if i == j else 0), 0)
                              for i, j in product(R, repeat=2)) else 0


def design72():
    def mat(f):
        return tuple(f(i, j) for i, j in product(R, repeat=2))
    I = mat(lambda i, j: E if i == j else O)
    X = mat(lambda i, j: E if (i-j) % 3 == 1 else O)
    Z = mat(lambda i, j: ROOTS[i] if i == j else O)
    F = mat(lambda i, j: ROOTS[i*j % 3])
    S = mat(lambda i, j: ROOTS[int(i == 2)] if i == j else O)
    gens = (X, Z, F, mm(mm(S, F), star(S)))
    G = [I]
    seen = {I}
    for g in G:
        for h in gens:
            x = ray(mm(h, g))
            if x not in seen:
                G.append(x)
                seen.add(x)
                require(len(G) <= 72, "group size")
    require(len(G) == 72 and all(scale(g) in (1, 3) for g in G), "72 rays")
    require(all(ray(mm(X, g)) in seen and ray(mm(X, g)) != g for g in G),
            "free shift action")
    return G


def moment_errors(G, weights):
    require(len(weights) == len(G) and all(w > 0 for w in weights), "positive weights")
    # Sum w U_ia U_jb conjugate(U_kc U_ld) in units of 1/9.
    re, im = [0]*6561, [0]*6561
    for g, w in zip(G, weights):
        d = scale(g)
        require(d in (1, 3), "benchmark gate")
        factor = w*(9//(d*d))
        v = [(9*i+j, mul(a, b)) for i, a in enumerate(g) for j, b in enumerate(g)
             if a != O and b != O]
        for i, a in v:
            for j, b in v:
                x, y = mul(a, conj(b))
                re[81*i+j] += factor*x
                im[81*i+j] += factor*y
    total = sum(weights)
    errors = 0
    for idx, (i, a, j, b, k, c, l, d) in enumerate(product(R, repeat=8)):
        s, t = int((i, j) == (k, l)), int((i, j) == (l, k))
        u, v = int((a, b) == (c, d)), int((a, b) == (d, c))
        target = 3*(s*u+t*v)-s*v-t*u
        errors += (im[idx] != 0 or 24*re[idx] != 9*total*target)
    return errors


def benchmark():
    G = design72()
    require(moment_errors(G, [1]*72) == 0, "Haar moments")
    print("PASS N=72: 72 projectively distinct 3x3 scaled unitaries, uniform weights,")
    print("     6561/6561 Haar coefficients, free order-3 translation")
    missing = moment_errors(G[1:], [1]*71)
    unequal = moment_errors(G, [2]+[1]*71)
    phase = tuple(mul(W, x) for x in G[0])
    require(missing > 0 and unequal > 0 and len({ray(g) for g in G[1:]+[G[1]]}) == 71
            and ray(phase) == ray(G[0]) and not scale(G[0][:-1])
            and not scale((W, W)+G[0][2:]), "benchmark controls")
    print(f"PASS negatives: deletion {missing} errors, nonuniform weights {unequal} errors,")
    print("     duplicate, rephasing, wrong shape and nonunitary controls")
    # Check the moments by summing over actual normalized matrices.
    table = []
    diffs = [0]*7
    for g in G:
        d = scale(g)
        P = tuple(tuple(Q(mul(x, conj(x))[0], d) for x in g[i:i+3]) for i in (0, 3, 6))
        B = P[2][2]
        D = sum(P[i][i] for i in R)
        t, c = 1-P[1][1], (P[0][2]+P[2][0])/2
        table.append((B, B*B, D, D*D, t, c, t*t, c*c, t*c, point5(t, c, 0)[2],
                      (P[0][1]-P[1][0])**2))
        # (Re trace_1 - Re trace_2)^2 in Q[z]/(z^7-1), using exponents 0,1,3.
        a = (0, 1, 3)
        w = [0]*7
        for i, j in product(R, repeat=2):
            for k in (1, -1, 2, -2):
                w[k*(a[i]-a[j]) % 7] += P[i][j]*(1 if abs(k) == 1 else -1)/2
        for i, j in product(range(7), repeat=2):
            diffs[(i+j) % 7] += w[i]*w[j]
    require(all((diffs[0]-diffs[i])/72 == Q(7, 12) for i in range(1, 7)), "order 7 mean")
    means = tuple(sum(row)/72 for row in zip(*table))
    require(means == (Q(1, 3), Q(1, 6), 1, Q(5, 4), Q(2, 3), Q(1, 3), Q(1, 2),
                      Q(7, 48), Q(5, 24), -Q(145, 24), Q(1, 12)), "means")
    print("PASS direct means B,B^2,D,D^2,T,C,T^2,C^2,TC,F,(P12-P21)^2")
    print("    ", *means, "and order-7 squared real difference", Q(7, 12))


def bernstein(n):
    # Independent sign check. Values on {0,1/2,1}^2 determine each biquadratic.
    def values(t, c):
        a = 6*t-5*t*t+(t-c)**2-Q(n, 40)
        b = 6*c-5*c*c+(t-c)**2
        f = -t*(20-9*t)+c*(64-5*t-120*c)+Q(145*n, 24*65)
        return (2-t-2*c, Q(n, 40)-b, a, 5*c*c-a, 5*t*t/4-a, -f)

    def convert(grid):
        def row(a, b, c):
            return a, tuple(2*y-(x+z)/2 for x, y, z in zip(a, b, c)), c
        return list(zip(*(row(*r) for r in grid)))

    def mid(u, v):
        return tuple((x+y)/2 for x, y in zip(u, v))

    def split(grid):
        left, right = [], []
        for a, b, c in grid:
            h, k = mid(a, b), mid(b, c)
            m = mid(h, k)
            left.append((a, h, m))
            right.append((m, k, c))
        return list(zip(*left)), list(zip(*right))

    grid = [[values(Q(i, 2), Q(j, 2)) for j in R] for i in R]
    stack = [(convert(convert(grid)), 0)]
    leaves = depth = 0
    while stack:
        node, d = stack.pop()
        if any(max(h) < 0 for h in zip(*(j for row in node for j in row))):
            leaves += 1
            depth = max(depth, d)
            continue
        require(d < 20, "Bernstein box unresolved")
        stack.extend((v, d+1) for x in split(node) for v in split(x))
    print(f"PASS Bernstein replay N={n}, leaves {leaves}, depth {depth}")


def pairing(h, point):
    return (h[0]*point[0]+h[1]*point[1]) % 3


def orbit_overlap(weights, powers):
    # <g,hg> in Q[omega], then its squared norm. The input weights
    # are squared coordinate magnitudes, not sampling probabilities.
    terms = [mul((p, 0), ROOTS[e]) for p, e in zip(weights, powers)]
    z = tuple(map(sum, zip(*terms)))
    norm = mul(z, conj(z))
    require(norm[1] == 0, "real norm")
    return norm[0]


def character_lines():
    points = tuple(product(R, repeat=2))
    forms = ((1, 0), (0, 1), (1, 1), (1, 2))
    families = [[{a for a in points if pairing(k, a) == b} for b in R] for k in forms]
    # A quadratic on the unit simplex is determined by its values at
    # the three vertices and the three edge midpoints.
    probes = [(Q(i, 2), Q(j, 2), Q(k, 2)) for i, j, k in product(R, repeat=3)
              if i+j+k == 2]
    tested = 0
    for k, family in zip(forms, families):
        for line in family:
            require(len(line) == 3, "line length")
            for h in points:
                powers = [pairing(h, a) for a in sorted(line)]
                if (h[0]*k[1]-h[1]*k[0]) % 3 == 0:
                    require(len(set(powers)) == 1, "subgroup phase")
                    continue
                require(sorted(powers) == [0, 1, 2], "outside subgroup")
                for p in probes:
                    require(2*orbit_overlap(p, powers) == 3*sum(x*x for x in p)-1,
                            "within-triple quadratic")
                require(orbit_overlap((Q(1, 2), Q(1, 3), Q(1, 6)), powers) == Q(1, 12),
                        "nonuniform line with required overlap")
                require(orbit_overlap((Q(1, 3),)*3, powers) == 0,
                        "uniform line has zero overlap")
                tested += 1
    require(tested == 72, "line and element pairs")
    print("PASS N=66: 12 character lines x 6 outside elements, overlap identity,")
    print("     (1/2,1/3,1/6) gives 1/12 and (1/3,1/3,1/3) gives zero")
    return families


def times_u(x, y):
    # Pairs encode a+b*u over Q, u>0 and u^2=1/12.
    a, b = x
    c, d = y
    return a*c+b*d*Q(1, 12), a*d+b*c


def line_counterexample():
    # A,B in the first half and C,D in the second. P is the triple point.
    def positive(x):
        a, b = x
        if a >= 0 and b >= 0:
            return a > 0 or b > 0
        if a <= 0 and b <= 0:
            return False
        return a*a > b*b*Q(1, 12) if a > 0 else a*a < b*b*Q(1, 12)

    u, v, third = (0, 1), (0, Q(4, 3)), (Q(1, 3), 0)
    A = (u, third, (Q(2, 3), -1))
    B = A
    C = (v, (Q(1, 4), 0), (Q(3, 4), -Q(4, 3)))
    D = (third,)*3
    for row in (A, B, C, D):
        require(all(map(positive, row)) and tuple(map(sum, zip(*row))) == (1, 0),
                "positive line summing to one")
    # The first three intersections are at P. The other three are distinct.
    for x, y, den in ((A[0], B[0], 12), (A[0], C[0], 9), (B[0], C[0], 9),
                      (A[1], D[0], 9), (B[1], D[1], 9), (C[1], D[2], 12)):
        require(times_u(x, y) == (Q(1, den), 0), "intersection product")
    require(D[0] != v and D[1] != v, "cannot reuse triple weights")
    actual = orbit_overlap([x[0] for x in D], R)
    require(actual == 0 and actual != Q(1, 12), "regression")
    print("PASS negative: positive assignment passes all 4 sums and 6 products")
    print("     but fails the required within-triple overlap on the fourth line")


def lines():
    families = character_lines()
    tally = {3: 0, 4: 0}
    splits = 0
    for group in product(*families):
        incidence = [tuple(i for i, line in enumerate(group) if a in line)
                     for a in product(R, repeat=2)]
        meeting = max(incidence, key=len)
        tally[len(meeting)] += 1
        if len(meeting) == 3:
            d, = set(range(4))-set(meeting)
            # Pair D with each possible same-half partner C.
            for c in meeting:
                a, b = set(meeting)-{c}
                x, = group[a] & group[d]
                y, = group[b] & group[d]
                z, = group[c] & group[d]
                require(len({x, y, z}) == 3, "three distinct intersections on D")
                splits += 1
    require(tally == {3: 72, 4: 9} and splits == 216, "concurrence")
    print("PASS N=66: 72 triples, 9 quadruples, 216 triple/half partitions")
    line_counterexample()

    # Triple products u^2=1/12, uv=1/9 give v^2 != 1/12.
    u2, cross = Q(1, 12), Q(1, 9)
    require(cross**2/u2 != u2, "four concurrent lines")
    moment = (1+2*u2)/3
    cap = Q(5, 9)
    require(moment == Q(7, 18) and cap > Q(1, 3)
            and cap**2+(1-cap)**2/2 > moment, "weight cap")
    # Evaluate F(t) = a - b*u by comparing rational squares.
    for t, expected in ((Q(1, 5), Q(103, 450)), (Q(1, 2), Q(5, 36))):
        a, b = t*t-t+moment, 1-t
        # Compare 2F against the original sum of three squares minus 7/18.
        weights = ((0, 1), (t, 0), (1-t, -1))
        s, r = map(sum, zip(*(times_u(w, w) for w in weights)))
        require((s-moment, r) == (2*a, -2*b), "root polynomial")
        require(a == expected and a > 0 and b > 0 and a*a < b*b*u2, "root cut")
    require(u2 > Q(103, 360)**2 > Q(5, 18)**2, "strict signs")

    # Independently bound the gap |x-y| directly from the line moments.
    lo, hi = Q(288, 1000), Q(289, 1000)
    gap = Q(8, 25)
    require(lo**2 < u2 < hi**2 and 2*(moment-u2)-(1-lo)**2 > gap**2,
            "gap between the two weights")
    small_max, large_min = (1-lo-gap)/2, (1-hi+gap)/2
    require(0 < small_max < Q(1, 5) and large_min > Q(1, 2), "root separation")
    require(cross/small_max > cap and 1-2*cross/large_min > cap,
            "fourth line, all root choices")
    print("PASS N=66: weights <5/9, roots separated at 1/5 and 1/2 by two checks,")
    print("     small root forces one D weight above cap, two large roots force the third")


if __name__ == "__main__":
    small_tests()
    spectra()
    identities()
    lines()
    for size in (68, 69):
        boxes(size)
        bernstein(size)
    controls5()
    benchmark()
    print("PASS auxiliary checks only. No cardinality is decided.")
