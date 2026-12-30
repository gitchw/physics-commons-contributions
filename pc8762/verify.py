"""Exact finite inequalities in proof.md. Python 3.9+, standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm

W = Q(67, 100)
R = Q(1001, 1000)
U = Q(22, 25)
C = Q(77, 1000)


def require(test, msg):
    if not test:
        raise AssertionError(msg)


def column_partition(k):
    words = list(product((0, 1), repeat=k))

    def internal(x):
        return sum(a != b for a, b in zip(x, x[1:]))

    def horizontal(x, y):
        return sum(a != b for a, b in zip(x, y))

    # Sum the four left columns. The four right columns are then independent.
    return sum(W ** sum(internal(x) for x in left)
               * sum(W ** (internal(y) + sum(horizontal(x, y) for x in left))
                     for y in words) ** 4
               for left in product(words, repeat=4))


# Bivariate polynomials in p, q with rational coefficients.
def add(*terms):
    out = {}
    for poly in terms:
        for key, val in poly.items():
            out[key] = out.get(key, 0) + val
    return {k: v for k, v in out.items() if v}


def mul(*terms):
    out = {(0, 0): Q(1)}
    for poly in terms:
        if not isinstance(poly, dict):
            poly = {(0, 0): Q(poly)}
        new = {}
        for (i, j), x in out.items():
            for (k, h), y in poly.items():
                key = i + k, j + h
                new[key] = new.get(key, 0) + x*y
        out = new
    return out


def polynomials():
    one = {(0, 0): Q(1)}
    p, q = {(1, 0): Q(1)}, {(0, 1): Q(1)}
    d = mul(add(one, mul(-1, p)), add(one, mul(-1, q)))
    x, v = mul(R, p), mul(R, R, p, q)
    den = add(one, mul(-6, v), mul(v, v))
    num = mul(v, add(one, mul(8, v), mul(-1, v, v),
                     mul(6, x), mul(-2, x, v)))
    for a, b in [(1, 4*U), (1/U, 3)]:
        yield add(mul(C, den),
                  mul(-1, d, d, d, d, d, add(mul(a, x, den), mul(b, num))))


def bernstein(poly):
    # Substitute p = r/2, q = s/2. Convert powers to the Bernstein basis
    # on the unit square and clear one common positive denominator.
    m = max(i for i, j in poly)
    n = max(j for i, j in poly)
    b = [[sum(c * comb(i, k) * comb(j, h)
              / (2**(k+h) * comb(m, k) * comb(n, h))
              for (k, h), c in poly.items() if i >= k and j >= h)
          for j in range(n+1)] for i in range(m+1)]
    scale = lcm(*(v.denominator for row in b for v in row))
    return [[int(v*scale) for v in row] for row in b]


def halves(row):
    # Midpoint de Casteljau. At each level keep the two ends.
    # All output coefficients are scaled by 2**degree.
    lo, hi = [], []
    while row:
        factor = 2**(len(row)-1)
        lo.append(row[0] * factor)
        hi.append(row[-1] * factor)
        row = [x + y for x, y in zip(row, row[1:])]
    return lo, hi[::-1]


def quarters(b):
    for side in zip(*(halves(row) for row in b)):
        for part in zip(*(halves(col) for col in zip(*side))):
            yield list(zip(*part))


def certify(b, i=0, j=0, depth=0):
    den = 2**(depth+1)  # lower left corner (i/den, j/den)
    if 2*(den-i)*(den-j) < den**2:
        return (0, 1, depth)
    if min(map(min, b)) > 0:
        return (1, 0, depth)
    require(depth < 14, "unresolved square")
    # quarters splits q first, then p
    stats = [certify(child, 2*i+di, 2*j+dj, depth+1)
             for child, (dj, di) in zip(quarters(b), product(range(2), repeat=2))]
    require(len(stats) == 4, "incomplete subdivision")
    return sum(a for a, _, _ in stats), sum(b for _, b, _ in stats), max(c for _, _, c in stats)


def evaluate(poly, p, q):
    return sum(c*p**i*q**j for (i, j), c in poly.items())


def check_pair():
    # Independent sanity check of the posterior difference in Section 3.
    count = 0
    for w, r in product([W, Q(1), Q(9, 10)], [Q(1, 7), Q(1, 2), Q(6, 7)]):
        s, e = 1-r, 1/w**2
        for a, c in product([w**6, Q(1), w**-4], repeat=2):
            for g in [Q(0), r/(1+r), Q(1)]:
                unobserved = (Q(1), a, c, e*a*c)
                def posterior(l0, l1):
                    t = [b*l for b, l in zip(unobserved, [l0, r*l0, l1, r*l1])]
                    return (t[1]+t[3])/sum(t)
                gain = posterior(g, g*r+s) - posterior(1, r)
                z0 = 1+r*(a+c)+e*r*r*a*c
                z1 = g*(1+r*a)+(g*r+s)*c*(1+e*r*a)
                require(gain == r*s*(e-1)*a*c/(z0*z1), "pair identity")
                require((gain > 0) == (w < 1), "pair sign")
                count += 1
                # Section 6.3 uses distinct clocks and removes the closed
                # observation at the neighbour while leaving x closed.
                rj = Q(1, 4)
                za = 1+r*a+rj*c+e*r*rj*a*c
                zb = 1+r*a+c+e*r*a*c
                require(posterior(1, 1) - posterior(1, rj)
                        == r*(1-rj)*(e-1)*a*c/(za*zb), "unequal clocks")
    print("Exact pair sanity checks (equal and unequal clocks):", count)


def check_bulk():
    z = sum(comb(6, i)*comb(6, j)*W**(6*(i+j)-2*i*j)
            for i in range(7) for j in range(7))
    require(z < Q(50, 41)**12, "bulk pressure")
    require(W**10 < Q(1, 50) and Q(41, 50)*Q(99, 100) > Q(4, 5), "bulk gap")
    require(Q(5, 6)**5/6 < Q(1, 6), "gain bound")
    print("K6,6 sum:", z)


def main():
    check_pair()
    check_bulk()
    require((1-W)/(1+W) == Q(33, 167) < Q(1, 5), "temperature")
    z1, z2 = column_partition(1), column_partition(2)
    require(z1 < 16 and z2 * Q(3, 5)**8 < 1, "partition bound")
    print("K4,4 column sums for one and two layers:", z1, z2, sep="\n")
    require(z2 * Q(61, 100)**8 > 1, "negative control on two layers")
    require(R*Q(3, 10) < Q(1, 3) and Q(1, 2) > Q(7, 10)**2, "series")
    require(C < Q(3, 5)**5, "strict contraction")
    for state, poly in enumerate(polynomials()):
        for p, q in [(Q(0), Q(0)), (Q(1, 4), Q(1, 4)), (Q(9, 50), Q(3, 100))]:
            x, y = R*p, R*q
            v = x*y
            den = 1-6*v+v*v
            k = v*(1+8*v-v*v+2*x*(3-v))/den
            row = [x+4*U*k, x/U+3*k][state]
            d = (1-p)*(1-q)
            require(evaluate(poly, p, q) == den*(C-d**5*row), "identity")
        counts = certify(bernstein(poly))
        print("state", state, "positive leaves, excluded leaves, max depth:", counts)
    p, q = Q(9, 50), Q(3, 100)
    v = R*R*p*q
    d = (1-p)*(1-q)
    bad = list(polynomials())[1]
    require(d >= Q(1, 2) and evaluate(bad, p, q) < (C-Q(3, 40))*(1-6*v+v*v),
            "negative control on path constant")
    try:
        certify(bernstein(add(bad, mul(Q(3, 40)-C, {
            (0, 0): Q(1), (1, 1): -6*R**2, (2, 2): R**4}))))
    except AssertionError as exc:
        require(str(exc) == "unresolved square", "unexpected certificate error")
    else:
        raise AssertionError("invalid polynomial accepted")
    print("Negative controls rejected: 61/100 for the column test, 3/40 for the run bound.")
    print("Two-run factor <=", (C/Q(3, 5)**5)**2)
    print("PASS: finite inequalities only.")


if __name__ == "__main__":
    main()
