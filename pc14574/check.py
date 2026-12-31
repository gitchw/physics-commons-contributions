"""PC-14574. Integer certificates for the five-body gap. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from math import comb, factorial, prod


def require(test, message):
    if not test:
        raise ArithmeticError(message)


S = ((1, -5, -5), (-2, 4, -2), (-2, -2, 4))
D = ((-4, 5, 5), (2, 2, 2), (2, 2, 2))
LAST = 54


def columns(matrix, last):
    """Images of X^a Y^b Z^c with b >= c, grouped by total Y,Z degree.

    For each such total degree store its polynomial in Z at Y=1, evaluated
    at a large radix. Individual signed coefficients are decoded below.
    """
    bits = 4 * last + 6
    old = {(0, 0, 0): [1]}
    yield old, bits
    for l in range(1, last+1):
        new = {}
        for k in range(l+1):
            a = l-k
            for c in range(k//2+1):
                b = k-c
                if a:
                    i, parent = 0, (a-1, b, c)
                elif b > c:
                    i, parent = 1, (0, b-1, c)
                else:
                    i, parent = 2, (0, b, c-1)
                u, v, w = matrix[i]
                f = old[parent]
                new[a, b, c] = [u*f[0]] + [
                    u*f[j] + v*f[j-1] + w*(f[j-1] << bits)
                    for j in range(1, l)] + [v*f[-1] + w*(f[-1] << bits)]
        old = new
        yield new, bits


def matrices(last=LAST):
    """Return integer 6^l H_l in the orbit basis and scaled squared norms."""
    for l, ((s, bits), (d, _)) in enumerate(zip(columns(S, last), columns(D, last))):
        keys = [(a, b, c) for a, b, c in s if (b-c) % 3 == 0]
        weights = [prod(map(factorial, p))*5**p[0]*2**(l-p[0])*
                   (1 if p[1] == p[2] else 2) for p in keys]
        half = 1 << (bits-1)
        mask = 2*half-1

        def coeff(num, j):
            # Round the quotient by radix^j, then take its signed residue.
            shift = bits*j
            r = ((num >> (shift-1))+1) >> 1 if shift else num
            return ((r+half) & mask)-half

        h = [[0]*len(keys) for _ in keys]
        for j, p in enumerate(keys):
            h[j][j] = 6**l
            f = [6*x+3*y for x, y in zip(s[p], d[p])]
            for i, (a, b, c) in enumerate(keys):
                z = f[b+c]
                h[i][j] += coeff(z, c)
                if p[1] != p[2]:
                    h[i][j] += coeff(z, b)
        require(all(weights[i]*h[i][j] == weights[j]*h[j][i]
                    for i in range(len(keys)) for j in range(i)), "Gram symmetry")
        yield l, h, weights


def count(parts, l):
    if l < 0:
        return 0
    vals = [1] + [0]*l
    for k in parts:
        for j in range(k, l+1):
            vals[j] += vals[j-k]
    return vals[l]


def nullity(l):
    return (count((1, 2, 3), l) - count((2, 3, 4, 5), l)
            + count((2, 3, 4, 5), l-20))


def bound(h, w, scale, shift, side):
    """Inertia of a one-sided integer enclosure. side -1 below, +1 above."""
    p, q = shift.numerator, shift.denominator
    n = len(w)
    # Positive diagonal congruence and common scaling keep diagonals comparable.
    e = [(x*q*scale).bit_length()//2 for x in w]
    a = []
    for i, row in enumerate(h):
        data = []
        for j in range(i+1):
            x = w[i]*(q*row[j] - (p*scale if i == j else 0))
            power = 100-e[i]-e[j]
            data.append(x << power if power >= 0 else x >> (-power))
        data[i] += side*n
        a.append(data)
    neg = 0
    while a:
        r = a.pop()
        t = r.pop()
        require(t != 0, "zero pivot")
        neg += t < 0
        for i, row in enumerate(a):
            x = r[i]
            for j in range(i+1):
                row[j] -= (x*r[j])//t
            row[i] += side*len(a)
    return neg


def finite():
    previous = Q(0)
    print("degree  dim  nullity  negative pivots of lower enclosure at 16/25")
    for l, h, w in matrices():
        total = original_trace(5, l)
        trace = Q(sum(row[i] for i, row in enumerate(h)), 6**l)
        require(trace == total-previous, ("original trace difference", l))
        previous = total
        z = nullity(l)
        require(len(w) == count((1, 2, 3), l), "dimension")
        k = bound(h, w, 6**l, Q(16, 25), -1)
        require(k == z + (l == 15), ("threshold", l, k, z))
        print(f"{l:6} {len(w):4} {z:8} {k:5}")
        if l == 15:
            for shift, side, expected in [(Q(62940602, 10**8), -1, z),
                                           (Q(62940603, 10**8), 1, z+1)]:
                require(bound(h, w, 6**l, shift, side) == expected, "bracket")
            print("Simple first level in (0.62940602, 0.62940603)")
    print("All 55 relative traces match consecutive original total-trace differences.")


def tail():
    # Each row gives squared strengths, squared cosine, and a norm majorant.
    d, h, k = Q(1, 1000), Q(6, 1000), Q(42, 1000)
    u, v, w = Q(3934, 10000), Q(817, 1000), Q(796, 1000)
    for a, b, r, m in [(Q(1, 16), Q(1, 16), Q(1, 16), u),
                        (Q(1, 2), Q(1, 2), Q(1, 6), v),
                        (Q(1, 2), Q(1, 2), Q(1, 9), w)]:
        tr = a+b+(1-a)*(1-b)*r
        require(2*m*m > tr and m**4-tr*m*m+a*b > 0, "two-mode norm")
    require(4**32*u**55 < d, "two pair cutoffs")
    require(2**17*v**110 < h*h, "opposite spectator")
    require(2*w**17 < k, "residual overlap")
    beta, sq = Q(337, 1000), Q(581, 1000)
    require(sq*sq > beta, "square root")
    mixed = sq*(2*d+h)
    a = beta*(1+2*d)+mixed
    b = Q(1, 4)+2*(k+d/2)+mixed
    loss = max(a, b) + 3*Q(5, 2)*d
    require(loss < Q(35, 100), "tail margin")
    # Relative gap minus g_4. See Section 6.4.
    lower_loss = 2*beta*d+mixed+3*Q(5, 2)*d
    require(Q(1, 4)+2*k < Q(33642, 100000), "residual row")
    require(lower_loss == Q(12822, 10**6), "lower error")
    placements = comb(55, 8)
    require(4*placements*Q(1, 4)**39 < Q(1, 100), "cluster norm")
    require(80*placements*Q(3, 8)**47 < Q(32, 10**6)**2 * Q(99, 100),
            "cluster residual")
    require(Q(56, 48)*Q(3, 8) < Q(662, 1000)**2, "residual rate")
    print("Degree >= 55: lower and upper exponential errors verified.")
    print(f"Degree >= 55: row bounds {a}, {b}. Lower bound {1-loss} > 13/20")


def partitions(n, total, cap):
    if not n:
        if not total:
            yield ()
        return
    for x in range(min(total, cap), -1, -1):
        if x*n < total:
            break
        for y in partitions(n-1, total-x, x):
            yield (x,)+y


def original_trace(n, L):
    """Only the original and swapped pair exponents preserve the orbit."""
    s = 0
    for x in partitions(n, L, L):
        for i, a in enumerate(x):
            for b in x[:i]:
                s += ((1 if a == b else 2)*comb(a+b, a)) << (L-a-b)
    return Q(s, 2**L)


def original(n, L):
    """All particles and the center of mass. Orbit averages of monomials."""
    basis = list(partitions(n, L, L))
    loc = {x: i for i, x in enumerate(basis)}
    h = [[0]*len(basis) for _ in basis]
    weights = []
    for col, x in enumerate(basis):
        weights.append(prod(map(factorial, x)) *
                       prod(map(factorial, Counter(x).values())))
        for i in range(n):
            for j in range(i):
                total = x[i]+x[j]
                for a in range(total+1):
                    y = list(x)
                    y[i], y[j] = a, total-a
                    row = loc[tuple(sorted(y, reverse=True))]
                    h[row][col] += comb(total, a) << (L-total)
    require(all(weights[i]*h[i][j] == weights[j]*h[j][i]
                for i in range(len(basis)) for j in range(i)), "original symmetry")
    return h, weights


def bareiss(h, scale, shift):
    """Independent exact signs of leading minors without Gram scaling."""
    q = shift.denominator
    a = [[q*x-(shift.numerator*scale if i == j else 0)
          for j, x in enumerate(row)] for i, row in enumerate(h)]
    prev = 1
    neg = 0
    for k, row in enumerate(a):
        pivot = row[k]
        require(pivot != 0, "singular leading minor")
        neg += (pivot < 0) != (prev < 0)
        for r in a[k+1:]:
            for j in range(k+1, len(a)):
                r[j], rem = divmod(pivot*r[j]-r[k]*row[j], prev)
                require(rem == 0, "inexact Bareiss division")
        prev = pivot
    return neg


def cross_checks():
    lo, hi = Q(62940602, 10**8), Q(62940603, 10**8)
    print("Total-sector midpoint checks. Entries are shift -> number strictly below.")
    for n, L, tests in [
        (2, 2, [(Q(99, 100), 1), (Q(101, 100), 2)]),
        (3, 3, [(Q(74, 100), 0), (Q(76, 100), 1)]),
        (4, 16, [(Q(66357, 100000), 5), (Q(66358, 100000), 6)]),
        (5, 14, [(hi, 0)]),
        (5, 15, [(lo, 0), (hi, 1), (Q(13, 20), 1)]),
        (5, 17, [(Q(16, 25), 1), (Q(13, 20), 2)]),
        (5, 19, [(lo, 0), (hi, 1)]),
        (5, 20, [(lo, 1), (hi, 2)]),
        (5, 22, [(lo, 2), (hi, 3)]),
    ]:
        h, w = original(n, L)
        results = []
        for x, expected in tests:
            for side in (-1, 1):
                require(bound(h, w, 2**L, x, side) == expected, ("original", n, L, x))
            if len(w) <= 84:
                require(bareiss(h, 2**L, x) == expected, "leading minors")
            results.append(f"{x} -> {expected}")
        print(f"N={n} L={L} dim={len(w)}  " + ", ".join(results))
    print("Negative controls: 13/20 for every non-15 relative level fails by L=17.")
    print("Counting every level below the lower bracket as positive fails at L=20.")


if __name__ == "__main__":
    tail()
    cross_checks()
    finite()
    print("PASS (author checks, no official verifier)")
