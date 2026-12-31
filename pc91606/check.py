"""Exact arithmetic checks for selected identities in proof.md. Standard library only."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, prod


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def negative(name, check):
    try:
        check()
    except AssertionError:
        print("REJECTED", name)
        return
    raise AssertionError("fault went undetected: " + name)


@lru_cache(None)
def rising(a, k):
    return prod((a + i for i in range(k)), start=Q(1))


@lru_cache(None)
def moment(n, *powers):
    """Monomial on distinct coordinates of a normalized half-shape simplex."""
    require(len(powers) <= n, "wrong dimension")
    return prod(rising(Q(1, 2), k) for k in powers) / rising(Q(n, 2), sum(powers))


def shell(p, u, s, piston_half_shape=True):
    # Square the stationary density times K, omitting a common constant.
    def flux2(a, b):
        density2 = 1 / a if piston_half_shape else 1
        return density2 * max(a, b) / (b * (s - a - b))

    require(0 < p and 0 < u and p + u < s, "outside jump support")
    require(flux2(p, u) == flux2(u, p), "failed detailed balance")
    # The arcsine mark is a fraction of the ball, not of the pair.
    x, y = p / s, u / s
    require(flux2(p, u) * s**2 == max(x, y) / (x * y * (1 - x - y)), "scaling")


def local_checks():
    for s in [Q(1, 10**40), Q(1), Q(71)]:
        for a, b in [(1, 2), (1, 9998), (9998, 1), (3210, 4567)]:
            shell(s * a / 10000, s * b / 10000, s)
    for a, b, c in product(range(5), repeat=3):
        if not (a >= b >= c and a):
            continue
        for x, y, z in product(range(-2, 3), repeat=3):
            u, v = (x-y)**2 + (x-z)**2, (y-z)**2
            require(9*(a*u + b*v)**2 >= (a*a+b*b+c*c)*(u+v)**2, "triangle")
    require(2*(moment(3, 2) - moment(3, 1, 1)) == Q(4, 15), "pair moment")
    # Independent beta-binomial expansion after grouping two ball parts.
    for n in (3, 6, 15):
        for r, t in product(range(5), repeat=2):
            grouped = sum(comb(r, i)*moment(n, i, r-i, t) for i in range(r+1))
            require(grouped == rising(1, r)*rising(Q(1, 2), t)/rising(Q(n, 2), r+t),
                    "grouped shapes")
    print("PASS shell balance, homogeneity, weighted triangles and ball aggregation")


def projection_checks():
    require(isinstance(moment(3, 0), Q), "exact zeroth moment")
    for n in (3, 4, 5, 14, 127):
        for k in range(1, 10):
            m = rising(Q(1, 2), k) / rising(Q(n-1, 2), k)
            # Test the conditional polynomial against powers on a second coordinate.
            for t in range(6):
                mixed = m * sum((-1)**r * comb(k, r) * moment(n, r+t)
                                for r in range(k+1))
                require(mixed == moment(n, k, t), "conditional polynomial")
            rho = (-1)**k * m
            require(max(1-rho, 1+(n-1)*rho) <= 1 + Q(3, n+1), "Gram bound")
            if n == 3 and k == 2:
                require(1-rho == Q(5, 8), "local gap factor")
    print("PASS conditional moments and Gram bounds through degree 9")


def vertex_check(n, cross_factor=1):
    # Nonidentical centered monomials. Direct expansion uses a distinct
    # remaining index i for z_i^2. Compare to the conditional formula (10).
    gs = []
    for j in range(n):
        k, a = 1 + j % 3, (-1)**j * (j+1)
        gs.append([(k, a), (0, -a*moment(n, k))])
    direct = diag = off = size = 0
    for j, k in product(range(n), repeat=2):
        for (p, u), (q, v) in product(gs[j], gs[k]):
            a = u*v
            if j == k:
                size += a*moment(n, p+q)
                direct += (n-1)*a*moment(n, 2, p+q)
                diag += a*(moment(n, p+q) - 2*moment(n, p+q+1) + moment(n, p+q+2))
            else:
                direct += (n-2)*a*moment(n, 2, p, q)
                off += a*(moment(n, p, q) - 4*moment(n, p+1, q)
                          + 2*moment(n, p+2, q) + 2*moment(n, p+1, q+1))
    require(direct == Q(3, n+1)*diag + cross_factor*Q(3, n)*off, "cross term")
    require(0 <= direct <= Q(6, n)*size, "vertex estimate")


def concentrated_tests():
    # A separate check of the frozen-coordinate estimate on F = z_1**r.
    # R_1 vanishes. Conditional on any other z_i, the variance is
    # (1-z_i)**(2*r) times the smaller simplex variance.
    for n, r in product((3, 4, 13, 14, 30, 128), (1, 2, 8, 128)):
        def variance(m):
            return moment(m, 2*r) - moment(m, r)**2

        def mixed(k):
            return (rising(Q(1, 2), k) * rising(Q(n-1, 2), 2*r)
                    / rising(Q(n, 2), 2*r+k))

        poly = mixed(0) - (mixed(1) + mixed(2))/2
        bound = (n-1) * variance(n-1) * poly / variance(n)
        crude = n-2-Q(3, n+1)
        refined = n-Q(3, 2)-Q(9, n)*(1+Q(3, n+1))
        require(bound >= max(crude, refined), "concentrated observable")
    print("PASS frozen variances on powers up to 128 near a simplex vertex")


def recursion_checks():
    b = Q(1)
    for n in range(3, 14):
        b *= (n-2-Q(3, n+1))/(n-1)
    require(b == Q(68694986435, 8416939474944) and b > Q(1, 125), "short product")
    tail = Q(10*11*12, 14*15*16)
    require(tail == Q(11, 28), "infinite product")
    partial = Q(1)
    for n in range(14, 201):
        q = n-Q(3, 2)-Q(9, n)*(1+Q(3, n+1))
        factor = 1-Q(12, n*(n-1))
        lower = (1+Q(1, 2*n))*q/(n-1)
        require(lower >= factor > 0, "inductive step")
        if n == 14:
            require((1-lower)*n*(n-1) == Q(1671, 140), "threshold")
        partial *= factor
        require(partial == tail*Q((n+1)*(n+2)*(n+3), (n-3)*(n-2)*(n-1)), "tail")
    require(min(2*b*b, 13*(b*tail)**2) > Q(1, 100)**2, "uniform gap")
    print("PASS b_13 =", b, "tail =", tail, "complete-graph gap >= 1/100")


def route(d, step, fraction, undo=True):
    # Work on the subpath itself, with the larger endpoint at start.
    start, end = (0, d) if step == 1 else (d, 0)
    old = [Q(i+1, 10**20) for i in range(d+1)]
    old[start], old[end] = Q(7), Q(1)
    pair = old[start] + old[end]
    x = old.copy()
    swaps = [(k, k+step) for k in range(start, end-step, step)]
    for i, j in swaps:
        require(2*(x[i]+x[j]) >= pair, "outbound weight")
        x[i], x[j] = x[j], x[i]
    i, j = end-step, end
    require(x[i] == old[start] and x[j] == old[end], "old pair")
    x[i], x[j] = fraction*pair, (1-fraction)*pair
    if undo:
        for i, j in reversed(swaps):
            require(4*(x[i]+x[j]) >= pair, "return weight")
            x[i], x[j] = x[j], x[i]
    want = old.copy()
    want[start], want[end] = fraction*pair, (1-fraction)*pair
    require(x == want and 2*len(swaps)+1 == 2*d-1, "route restoration")


def path_checks():
    for d, step, frac in product(range(1, 33), (-1, 1), (Q(1, 4), Q(1, 2), Q(3, 4))):
        route(d, step, frac)
    for n in range(3, 41):
        for k in range(1, n):
            load = sum(j-i for i in range(k) for j in range(k, n))
            require(2*load == n*k*(n-k), "bond multiplicity")
            require(Q(72*load, n-1) <= Q(27, 2)*n*n, "path comparison")
    lower = Q(5*3, 24)*Q(2, 27*9)*Q(4, 5)*Q(1, 100)
    require(lower == Q(1, 24300) > Q(1, 25000), "lower constant")
    require(Q(20, 3)*Q(280, 9) < 15**2, "upper moment")
    for n in range(1, 41):
        alpha = [Q(1), Q(1, 2)] * n
        a = sum(alpha)
        mean = sum(j*w for j, w in enumerate(alpha))/a
        var = (2*n)**2 * sum(w*(j-mean)**2 for j, w in enumerate(alpha))/(a*(a+1))
        require(var >= Q(4, 15)*n**3, "linear test")
    print("PASS both route directions, path loads and final constants")


if __name__ == "__main__":
    local_checks()
    projection_checks()
    for dimension in (3, 4, 7, 14, 23):
        vertex_check(dimension)
    print("PASS vertex expansion on asymmetric polynomials in 3, 4, 7, 14, 23 coordinates")
    concentrated_tests()
    recursion_checks()
    path_checks()
    negative("flat piston density", lambda: shell(Q(1), Q(2), Q(4), False))
    negative("jump outside triangle", lambda: shell(Q(2), Q(3), Q(4)))
    negative("missing ordered cross terms", lambda: vertex_check(7, Q(1, 2)))
    negative("unrestricted tiny return energy", lambda: route(3, -1, Q(1, 1000)))
    negative("omitted inverse permutation", lambda: route(4, 1, Q(1, 2), False))
    print("PASS all local checks. These tests do not certify the infinite-dimensional proof.")
