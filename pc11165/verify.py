"""Exact finite checks for PC-11165. Run with python -B verify.py."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod, factorial


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def reject(ok, name):
    require(not ok, "negative control passed unexpectedly: " + name)
    print("REJECT", name)


# Real vectors can be left unnormalized. Use squared normalized overlaps.
rays = [(1, 0), (0, 1), (1, 1), (1, -1)]
shifts = [(0, 1, 2), (1, 2, 0), (2, 0, 1), (3, 3, 3)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def tensor(x, y):
    return [a*b for a in x for b in y]


def overlap(x, y):
    return F(dot(x, y)**2, dot(x, x)*dot(y, y))


def geometry():
    for i in range(3):
        order = sorted(shifts, key=lambda v: v[i])
        a = [rays[v[i]] for v in order]
        b = [tensor(rays[v[(i+1) % 3]], rays[v[(i+2) % 3]]) for v in order]
        comp = []
        for j, x in enumerate(b):
            for k, y in enumerate(b):
                target = 1 if k == j else F(1, 4) if k == (j ^ 1) else 0
                require(overlap(x, y) == target, "group Gram matrix")
            y = b[j ^ 1]
            comp.append([dot(x, x)*v - dot(x, y)*u for u, v in zip(x, y)])
        basis = [tensor(x, y) for x, y in zip(a+a, b+comp)]
        require(all(dot(x, x) > 0 for x in basis), "zero column")
        require(all(dot(x, y) == 0 for x, y in combinations(basis, 2)),
                "cut completion")
        require(all(overlap(x, y) <= F(1, 2) for x, y in combinations(a, 2)),
                "local determinant")
    require((1 - F(1, 2)*(1 + F(1, 2)))/4 == F(1, 16), "compression")
    print("PASS Shifts: three orthogonal cut completions, compression minimum 1/16")


def game():
    def span(n):
        return all(max(c.count(i) for i in range(3)) >= 2
                   for c in product(range(3), repeat=n))

    require(span(4), "coloring")
    reject(span(3), "delete one kernel product")
    bits = list(product(range(2), repeat=3))

    def cover(positions):
        return all(any(all(p[i] == u[i] for i in range(3)) for p in positions)
                   for u in bits)

    require(cover(bits), "collision")
    reject(cover(bits[:-1]), "delete one bit position")
    # Each unnormalized real ray has squared norm 1 or 2. For
    # G_t^(-1) its squared norm is multiplied by (1+t^(-2))/2.
    for t in (F(1), F(2, 3), F(1, 31), F(1, 2**263)):
        b2 = 2*t*t/(1+t*t)**2
        limit = (2*(t*t + 1 + t**-2)**2-1)**2
        worst = 0
        for a, b in combinations(rays, 2):
            sin2 = (1 - overlap(a, b)) / (t**2*((1+t**-2)/2)**2)
            require(sin2 >= b2, "transformed determinant")
            # For the scaled frame eigenvalues u and 1/u, compute
            # u^8 + u^(-8) from u^2 + u^(-2) using a recurrence.
            trace = 4/sin2-2
            previous, current = F(2), trace
            for _ in range(3):
                previous, current = current, trace*current-previous
            worst = max(worst, (current+2)/4)
        require(worst == limit, "balanced frame bound")
        if t == 1:
            require(limit == 289 and 8*(3*limit-2) == 6920, "Shifts count")
            reject(worst <= 288, "understate the frame bound")
            print("PASS balanced Shifts bound: L = 289, k = 6920")
        if t == F(1, 2**263):
            L = -(-limit.numerator // limit.denominator)
            k = 8*(3*L-2)
            print("PASS t = 2^-263: floor(log2(k)) =", k.bit_length()-1)

    # Multiaffine interpolation at vertices C_j = 0,1 suffices
    # for the block normalization polynomial, with D_j = 1-C_j.
    def total(c, omit_extra):
        L = len(c)
        ans = 0
        for a in range(L):
            ans += (c[a] + (0 if omit_extra else F(1-c[a], L))) * prod(
                1-c[j] for j in range(L) if j != a)
        for size in range(2, L+1):
            for T in combinations(range(L), size):
                ans += prod(x if j in T else 1-x for j, x in enumerate(c))
        return ans

    for L in range(2, 8):
        for c in product(range(2), repeat=L):
            require(total(c, False) == 1, "block POVM")
    reject(total((0, 0, 0), True) == 1, "omit singleton correction")
    print("PASS 81 colorings, 8 column patterns, 24 frame tests, 252 POVM vertices")


def bounds():
    for N in range(1, 6):
        s = 4**N
        p = 3*s
        gamma = F(1, s*s)
        Q = 1024*s**3
        delta = gamma/(128*s)
        require((1+F(1, Q))**3 <= 1+F(4, Q), "cell variation")
        require(F(64*s**3, Q) <= F(1, 2), "signed coefficient budget")
        require((1+2*s*delta)**3-1 <= gamma/4, "mixed variation")
        B = 16*Q**p * 2**(p+1)*factorial(p) + 7*(8*(1+2/delta)**p + 3)
        eta = gamma/(8*B)
        t = delta*eta/(32*N)
        require(eta <= F(1, 4) and eta*B == gamma/8, "spill")
        require(2*N*t*t <= (delta*eta/16)**2, "concentration")
        require(t.numerator == 1, "reciprocal")
        if N == 1:
            require(F(1, 2**263) <= t < F(1, 2**262), "single-copy endpoint")
        if N <= 2:
            print("PASS N =", N, "floor(log2(1/t_N)) =", t.denominator.bit_length()-1)
    for u in product([F(-1), F(-1, 3), F(0), F(1, 2), F(1)], repeat=3):
        for sign in (-1, 1):
            lhs = 1 + sign*prod(u)
            rhs = 2*sum(prod((1+a*b)/2 for a, b in zip(e, u))
                        for e in product((-1, 1), repeat=3) if prod(e) == sign)
            require(lhs == rhs, "parity")
    print("PASS parameter inequalities N = 1..5 and 250 parity identities")


def matchings(n):
    h = n-1
    for j in range(h):
        yield [(h, j)] + [((j-u) % h, (j+u) % h) for u in range(1, n//2)]


def ordinary(pairs):
    return {v: 2*i+k for i, pair in enumerate(pairs) for k, v in enumerate(pair)}


def rows(m):
    if m == 4:
        # 0, 1, a, A, b, B are consecutive indices starting at zero.
        return [(0, 0, 0, 0), (0, 2, 2, 1), (1, 0, 4, 2),
                (1, 2, 5, 4), (2, 1, 3, 5), (3, 3, 1, 3)]
    if m % 2:
        n = m+1
        cols = [ordinary(pairs) for pairs in matchings(n)]
    else:
        r = 1 if m % 4 == 2 else 3
        n = m+r+1
        cols = [ordinary([(2*u, 2*u+1) for u in range(n//2)])]
        for j, pairs in enumerate(matchings(n//2)):
            if j < r:
                col = ordinary(pairs)
                cols.append({u: col[u//2] for u in range(n)})
            else:
                for bit in (0, 1):
                    cols.append(ordinary([(2*a+v, 2*b+(v ^ bit))
                                          for a, b in pairs for v in (0, 1)]))
    require(len(cols) == m, "column count")
    return [tuple(col[u] for col in cols) for u in range(n)]


def ray_dot(i, j):
    def v(k):
        x = k//2
        return (-x, 1) if k % 2 else (1, x)
    return sum(a*b for a, b in zip(v(i), v(j)))


def det(a):
    if not a:
        return 1
    return sum((-1)**j * x * det([r[:j]+r[j+1:] for r in a[1:]])
               for j, x in enumerate(a[0]))


def independent(groups, m):
    for i in range(m):
        for k in {x[i]//2 for x in groups}:
            block = [x for x in groups if x[i]//2 == k]
            gram = [[prod(ray_dot(a, b) for j, (a, b) in enumerate(zip(x, y)) if j != i)
                     for x in block] for y in block]
            if det(gram) <= 0:
                return False
    return True


def check(m):
    words = rows(m)
    n = len(words)
    require(n < 2**m, "proper complement")
    for x, y in combinations(words, 2):
        require(sum(ray_dot(a, b) == 0 for a, b in zip(x, y)) == 1, "orthogonality")
    cols = list(zip(*words))
    if m == 4:
        for forbidden in product(*(set(c) for c in cols)):
            require(any(all(a != b for a, b in zip(x, forbidden)) for x in words),
                    "extendible")
    else:
        require(sum(max(c.count(a) for a in c) for c in cols) < n, "multiplicity")
    require(independent(words, m), "singular complementary Gram block")
    return n


def check_families():
    for m in range(3, 25):
        n = check(m)
        if m <= 8:
            print("PASS qubit UPB: m =", m, "rows =", n)
    require(not independent([(0, 0, 0, 0), (1, 0, 0, 0)], 4), "negative control")
    print("REJECT coincident complementary vectors")
    print("PASS sample constructions for m = 3..24")


def finite_model():
    # A separate small instantiation of the extension and normalization,
    # not the proof over the continuum. D denotes P or Z, which both
    # have overlap 1/2 with every real qubit ray. The four far inputs
    # are the projectors on the four local rays.
    D = 4
    grid = list(product(range(5), repeat=3))
    eps = F(1, 4096)

    def born(x):
        def sq(u, v):
            return F(1, 2) if u == D else overlap(rays[u], rays[v])
        return (1-sum(prod(sq(u, v) for u, v in zip(x, y)) for y in shifts))/4

    def h(j, x):
        return F(1) if j == x else eps if x == D else F(0)

    target = {x: born(x) for x in grid}
    require({x for x in grid if not target[x]} == set(shifts), "Born zeros")
    # Use singletons on this finite domain, so each remaining coefficient
    # is simply the target minus already assigned terms.
    terms = []
    for x in sorted(grid, key=lambda u: u.count(D)):
        c = target[x] - sum(a*prod(h(j, u) for j, u in zip(y, x))
                            for y, a in terms)
        require(c >= 0, "extension positivity")
        if c:
            terms.append((x, c))
    for x in grid:
        value = sum(a*prod(h(j, u) for j, u in zip(y, x)) for y, a in terms)
        require(value == target[x], "all grid entries")
    base = target[D, D, D]
    prior = [(y, c*prod(h(j, D) for j in y)/base) for y, c in terms]
    require(sum(p for y, p in prior) == 1, "prior")
    # Each probability vector gives the same matrix average Z by using
    # antipodal pairs with equal weights and the remaining mass at P.
    t = F(1, 1024)
    r = t*t/(1+t*t)
    settings = [(r, r, 0, 0, 1-2*r), (0, 0, r, r, 1-2*r)]
    q = {}
    for i, w in enumerate(settings):
        for j in range(5):
            avg = sum(v*h(j, u) for u, v in enumerate(w))
            for u, v in enumerate(w):
                correction = (h(j, D)-avg)/w[D] if u == D else 0
                q[i, j, u] = v*(h(j, u)+correction)/h(j, D)
            row = [q[i, j, u] for u in range(5)]
            require(min(row) >= 0 and sum(row) == 1, "response")
    reject(sum(w*h(0, u) for u, w in enumerate(settings[0])) == h(0, D),
           "omit response correction")
    checked = 0
    for setting in product(range(2), repeat=3):
        support = [[u for u, v in enumerate(settings[i]) if v] for i in setting]
        for answer in product(*support):
            val = sum(p*prod(q[i, j, u] for i, j, u in zip(setting, y, answer))
                      for y, p in prior)
            aim = target[answer]*prod(settings[i][u] for i, u in zip(setting, answer))/base
            require(val == aim, "Born table")
            checked += 1
    require(checked == 216 and len(terms) == 121, "finite grid count")
    print("PASS finite model:", len(terms), "positive terms,", checked,
          "Born probabilities, including all four product zeros")


# Separately audit the bin hierarchy at closed, shared and interior points.
def part(x, j, Q):
    t = F(1, 2**j)
    intervals = [(F(0),t)]+[(F(1, 2**k), F(1, 2**(k-1))) for k in range(j,0,-1)]
    for a,b in intervals:
        if a <= x < b or b == x == 1:
            r = min(Q-1,(x-a)*Q//(b-a))
            return (a+r*(b-a)/Q, a+(r+1)*(b-a)/Q)
    raise ArithmeticError("not partitioned")


def partition():
    count = 0
    for Q in (2, 6, 16):
        for j in range(1, 7):
            tau = F(1, 2**j)
            grid = (F(i, 2**(j+1)*Q) for i in range(2**(j+1)*Q+1))
            for x in grid:
                a,b = part(x,j,Q)
                A,B = part(x,j-1,Q)
                require(A<=a<=x<=b<=B and (b-a)*Q <= x+tau, "bins")
                count += 1
    print("PASS partition and relative-width checks", count)


def expansions():
    for m in range(3, 11):
        for u in [(F(-1),)*m,tuple(F(2*i-m,m) for i in range(m))]:
            for sign in (-1,1):
                direct = 1+sign*prod(u)
                signed = sum(prod(1+a*b for a,b in zip(u,s)) for s in product((-1,1),repeat=m)
                             if prod(s)==sign)/2**(m-1)
                require(direct == signed, "parity")
        for N in range(1, 4):
            n = m+1 if m%2 else 6 if m==4 else m+2 if m%4==2 else m+4
            s = 4**N
            p = m*max(s,(2**m-n)**N)
            Q = 16*m*(2*s)**m
            require((1+F(1,Q))**m-1 <= F(2*m,Q), "growth")
            require(F(4*m*(2*s)**m,Q) <= F(1,2), "interpolation")
            for gamma in (F(1), F(1,2**(N*m)), F(1,10**(m*N))):
                delta = gamma/(32*m*s)
                require((1+2*s*delta)**m-1 <= gamma/4, "anchor")
                require(gamma/2+m*gamma/8 <= m+1, "spill")
            require(p >= 3*s, "exponent")
    print("PASS general parity and resource bounds m=3..10")


def normalize():
    # Auxiliary algebra check with two unequal near weights.
    # The corrected evaluation of c + d z must agree on each outcome.
    # Work with unnormalized products.
    tests = 0
    for i in range(3,30):
        w = [F(i,80),F(1,2),F(1,2)-F(i,80)]
        points = [F(0),F(1,17),F(3,4)]
        center = sum(x*p for x,p in zip(points,w))
        phi = [lambda x: (1+x*x)/3, lambda x: (2+2*x-x*x)/3]
        def corrected(h,a):
            extra = h(center)-sum(x*h(p) for x,p in zip(w,points))
            return w[a]*(h(points[a]) + (extra/(w[0]+w[1]) if a < 2 else 0))
        for h in phi:
            row = [corrected(h,b) for b in range(3)]
            require(sum(row) == h(center) and min(row)>=0, "local correction")
        for ans in product(range(3),repeat=3):
            direct = prod(w[a]*(1+2*points[a]/3) for a in ans)
            modeled = sum(prod(corrected(h,a) for h,a in zip(labels,ans))
                          for labels in product(phi,repeat=3))
            require(direct == modeled, "multilinear identity")
            tests += 1
    print("PASS two near points and one far point, corrected triple entries", tests)


if __name__ == "__main__":
    geometry()
    game()
    bounds()
    finite_model()
    check_families()
    partition()
    expansions()
    normalize()
    print("PASS finite checks only. The general result requires the proof.")
