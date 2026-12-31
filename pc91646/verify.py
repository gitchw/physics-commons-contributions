"""Finite exact checks for PC-91646. Standard library only, no simulation."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def require(ok, name):
    if not ok:
        raise AssertionError(name)


def geom_square(p, u):
    """Uncapped n=1 via independent pair survival sums and projections."""
    q, r = 1-p, 1-u
    var = q/p**2
    # M = max(W1,W2). Condition on W1=x to get x+q**(x+1)/p.
    avg = 2*q/p - q**2/(1-q**2)
    sec = 2*q*(1+q)/p**2 - q**2*(1+q**2)/(1-q**2)**2
    vm = sec-avg**2
    cond2 = (q*(1+q)/p**2 + 2*q**3/(1-q**2)**2
             + q**2/(p*(1-q**3)))
    l1 = 2*(cond2-avg**2)
    l2 = vm-l1
    require(l1 > 0 and l2 > 0, "both levels")
    # For a<=b, sum q**(ia+jb) over 1<=a<=b, double, subtract diagonal.
    def series(i, j):
        diag = q**(i+j)/(1-q**(i+j))
        return diag*(2/(1-q**j)-1)
    # P(M<a,M'<b)=(1-q**a)^2 (1-q**b+r*q**b)^2 on a<=b.
    a1 = a2 = F(0)
    for i, c in enumerate((1, -2, 1)):
        a1 += 2*c*(series(i, 1)-series(i, 2))
        a2 += c*series(i, 2)
    require((l1, l2) == (a1, a2), "joint tail vs one-site projections")
    cov = (2*var+l1)*r+l2*r**2
    require(cov == 2*var*r + a1*r + a2*r**2, "endpoints")
    require(0 <= cov <= 2*var+vm, "covariance range")
    return cov/(2*var+vm), (l1*r+l2*r**2)/vm


def paths(n):
    for horizontal in combinations(range(2*n), n):
        x = y = 0
        ids = [0]
        for t in range(2*n):
            if t in horizontal:
                x += 1
            else:
                y += 1
            ids.append((n+1)*x+y)
        yield tuple(ids)


def dp(w, n):
    row = [0]*(n+1)
    for x in range(n+1):
        for y in range(n+1):
            row[y] = w[x*(n+1)+y]+max(row[y], row[y-1] if y else 0)
    return row[n]


def capped_grid():
    # The next tests concern fair 0/1 weights only.
    n, m = 2, 9
    size = 1 << m
    routes = list(paths(n))
    scores, selected = [], []
    ties = 0
    for mask in range(size):
        w = [(mask >> j) & 1 for j in range(m)]
        vals = [sum(w[j] for j in path) for path in routes]
        best = max(vals)
        require(best == dp(w, n), "path enumeration vs DP")
        opts = [path for path, val in zip(routes, vals) if val == best]
        left = tuple(map(min, zip(*opts)))
        require(left in opts, "leftmost maximizer")
        for i in range(1+2*n):
            for j in range(i+1, 1+2*n):
                other = [r[i:j+1] for r in routes
                         if r[i] == left[i] and r[j] == left[j]]
                def key(r):
                    return -sum(w[k] for k in r), sum(r)
                require(left[i:j+1] == min(other, key=key), "subpath rule")
        scores.append(best)
        selected.append(set(left))
        ties += len(opts) > 1
    # Direct averaging over every ordered pair by Hamming distance.
    raw = [0]*(m+1)
    overlaps = 0
    for a, x in enumerate(scores):
        for b, y in enumerate(scores):
            raw[(a ^ b).bit_count()] += x*y
            overlaps += len(selected[a] & selected[b])
    mean = F(sum(scores), size)
    # Independently construct orthogonal components by the Walsh transform.
    coeff = []
    for s in range(size):
        coeff.append(sum(x*(-1)**((s & a).bit_count())
                         for a, x in enumerate(scores)))
    level = [F(0)]*(m+1)
    for s in range(1, size):
        level[s.bit_count()] += F(coeff[s], size)**2
    for u in (F(0), F(1, 7), F(3, 4), F(1)):
        pi = [comb(m, j)*(u/2)**j*(1-u/2)**(m-j) for j in range(m+1)]
        require(sum(pi) == 1, "kernel")
        cov = sum(F(raw[j], size*comb(m, j))*pi[j]
                  for j in range(m+1))-mean**2
        require(cov == sum(level[k]*(1-u)**k for k in range(1, m+1)),
                "direct vs spectral")
        if u == 1:
            require(cov == 0 and overlaps >= 2*size**2,
                    "independence has positive endpoint overlap")
    # At rho=1/2 use the completed off-site variables, keeping the test site free.
    reduced = [score - (mask & 1) for mask, score in enumerate(scores)]
    total = half_open = F(0)
    for j in range(m):
        e = 1 << j
        states = [i for i in range(size) if not (i & e)]
        full_num = reduced_num = visit_num = 0
        for a in states:
            inc = reduced_inc = visits = 0
            for b in states:
                weight = 3**(m-1-(a ^ b).bit_count())
                inc += (scores[b | e]-scores[b])*weight
                reduced_inc += (reduced[b | e]-reduced[b])*weight
                if j in selected[b]:  # K=0, so U_j must be zero
                    visits += weight
            full_num += inc**2
            reduced_num += reduced_inc**2
            # Given X_j=0 or 1, U_j=0 has probability 3/4 or 1/4.
            visit_num += (3*visits)**2 + visits**2
        denom = 4*len(states)*4**(2*m-2)
        full_d = F(full_num, denom)
        d = F(reduced_num, denom)
        raw_h2 = F(visit_num, size*4**(2*m))
        h2 = raw_h2 if j != 0 else F(0)
        require(d >= h2/4, "scored-site inequality (4), binary K=0")
        if j == 0:
            require(d == 0 and raw_h2 == F(5, 16) and d < raw_h2/4,
                    "using an unscored visit in (4) must fail")
            require(full_d == F(1, 4), "origin variance in full score")
        else:
            require(d == full_d, "off-origin derivatives are unchanged")
        if j == m-1:
            require(d == F(1, 4) and h2 == F(5, 16), "terminal site is scored")
        half_open += d
        total += full_d
    require(total-half_open == F(1, 4), "restore exactly one origin variance")
    require(total == sum(k*level[k]*F(1, 4)**(k-1) for k in range(1, m+1)),
            "derivative vs off-site formula")
    print(f"capped fair binary n=2: {size} fields, {ties} with ties, "
          f"{size**2} pairs, D_total(3/4)={total}")
    print(f"binary half-open score: D(3/4)={half_open}, (4) holds at all {m} sites")
    print("negative control: counting the origin in (4) gives 0 >= 5/64 (false)")
    print(f"negative control: independent covariance 0, "
          f"mean selected overlap {F(overlaps, size**2)}")


def extra_checks():
    # Verify the local involution of the stationary increments.
    a, b = F(2, 3), F(3, 5)
    def step(i, j, w):
        return w+max(i-j, 0), w+max(j-i, 0), min(i, j)
    for i, j, w in product(range(8), repeat=3):
        x, y, z = step(i, j, w)
        require(step(x, y, z) == (i, j, w), "involution")
        require(a**i*b**j*(a*b)**w == a**x*b**y*(a*b)**z, "mass")
    # A single-site negative control, W>=2 iff two trials both fail.
    q, r = F(1, 2), F(1, 4)
    site = r*q**2 + (1-r)*q**4
    bits = (r*q+(1-r)*q**2)**2
    require(site != bits, "bit noise is different")
    require(r*r != r, "copying with 1-u twice gives wrong retention")
    print(f"negative control: P(W>=2,W'>=2) site={site}, bit={bits}")
    print("stationary local map: 512 triples, inverse and mass verified")
    # Power balances of sparse perturbation and cover entropy.
    require((F(1, 12)+F(5, 3)-2*F(23, 24))/2 == -F(1, 12), "TV")
    require(1-F(23, 24) > 0 and 1+F(3, 3) < 3, "marks and deficit")
    require(1+3*F(2, 3) < 6 and 1-6*F(2, 3) < 0, "cell entropy and slacks")



def conditional_windows():
    # Capped geometric with p=1/2 and cap 2. Exact common-base averaging.
    n, m = 2, 9
    weights = [2, 1, 1]  # denominator four
    routes = list(paths(n))
    fields = list(product(range(3), repeat=m))
    mass, middle, score = [], [], []
    for row in fields:
        mass.append(2**row.count(0))
        best = dp(row, n)
        score.append(best)
        idx = min(path[2] for path in routes if sum(row[k] for k in path) == best)
        middle.append(idx//3-idx%3)
    # Columns indexed by the updated coordinate digit. Independent redraw
    # at this coordinate has numerator redraw over denominator denom.
    def complete(data, redraw, denom):
        out = data[:]
        for axis in range(m):
            jump = 3**axis
            for j in range(0, len(out), 3*jump):
                for k in range(j, j+jump):
                    x, y, z = (out[k+d*jump] for d in range(3))
                    new = redraw*(weights[0]*x+weights[1]*y+weights[2]*z)
                    for d, old in enumerate((x, y, z)):
                        out[k+d*jump] = new+4*(denom-redraw)*old
        return out
    def dot(a, b):
        return sum(w*x*y for w, x, y in zip(mass, a, b))
    one = [1]*len(fields)
    smooth = complete(score, 1, 2)
    direct = complete(score, 3, 4)
    require(dot(smooth, smooth)*16**m == dot(score, direct)*8**(2*m),
            "two completions vs direct redraw")
    require(dot(one, one) == 4**m, "product law")
    require(dot(score, direct)*4**m != dot(one, score)**2*16**m, "residual covariance")
    cond = [complete([int(z == a) for z in middle], 1, 2) for a in (-2, 0, 2)]
    totals = []
    for k in range(len(fields)):
        def binmass(y, w):
            return sum(cond[i][k] for i, a in enumerate((-2, 0, 2)) if y <= a < y+w)
        require(sum(v[k] for v in cond) == 8**m, "midpoint mass")
        for w in (2, 4):
            fine = coarse = diff = 0
            for y in range(-2-2*w, 3):
                a = binmass(y, w)
                b = binmass(y+w, w)
                fine += a*a
                coarse += binmass(y, 2*w)**2
                diff += (a-b)**2
            require(4*fine-coarse == diff, "sliding square identity")
        totals.append(diff)
    require(max(totals) > 0, "nonzero sliding test")
    # Two optimal paths can meet twice yet disagree in the middle if
    # inconsistent tie choices are allowed.
    first = (0, 1, 2, 5, 8)
    second = (0, 1, 4, 5, 8)
    require(first in routes and second in routes and first[2] != second[2]
            and first[1::2] == second[1::2], "two meetings, different ties")
    print(f"capped geometric n=2: {len(fields)} bases, two-copy covariance and (37) pass")
    print("negative control: inconsistent ties can disagree between meetings")


def endpoint_checks():
    # Uncapped geometric p=1/2, complete redraw u=1 and K=0.
    # Every path visits the origin, but the half-open score ignores its weight.
    p = F(1, 2)
    raw_h = p
    c0 = p*(p*(1-p))
    origin_d = F(0)
    require(origin_d < c0*raw_h**2 == F(1, 32), "uncapped origin counterexample")
    require(origin_d + (1-p)/p**2 == 2, "restore uncapped origin variance")
    print("uncapped geometric p=1/2, u=1, K=0: unscored origin D_o=0, raw RHS=1/32 (false)")

    # Integrated comparison kernel at the endpoints and in the interior.
    for qn in (1, 2, 17, 251):
        for u in (F(0), F(1, qn), F(1, 7), F(3, 4), F(1)):
            integral = (1/(1+u*qn)-F(1, 1+qn))/qn
            require(integral == (1-u)/((1+qn)*(1+u*qn)), "integral")
    print("integrated comparison kernel: exact checks at 20 parameter pairs")


if __name__ == "__main__":
    for p in (F(1, 9), F(1, 2), F(8, 9)):
        inputs = [F(0), F(1, 7), F(3, 4), F(1)]
        rows = [geom_square(p, u) for u in inputs]
        values = [z[0] for z in rows]
        require(values[0] == 1 and values[-1] == 0 and
                all(a > b for a, b in zip(values, values[1:])), "monotone")
        require(rows[2][0] != rows[2][1], "omitting endpoints changes correlation")
        print(f"unbounded geometric n=1, p={p}, u=3/4: corr={values[2]}")
    capped_grid()
    extra_checks()
    conditional_windows()
    endpoint_checks()
    print("PASS: finite identities and controls only. No asymptotic certification.")
