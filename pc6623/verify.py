"""Exact auxiliary checks for PROOF.md. The classification proof is analytic."""
from fractions import Fraction as Q
from itertools import product

import sympy as s


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def identity(expr, message):
    require(s.cancel(expr) == 0, message)


def step(point, a, q):
    """L_(a,-q) in the problem coordinates (x_n, x_(n-1))."""
    x, y = point
    return 1 - a * abs(x) - q * y, x


def check_runs_and_drop():
    a, q, R, x, y, d, prior, w = s.symbols("a q R x y d prior w")
    A = 1 + q
    D = q / (1 - q - q**2)
    M = 1 + q * D
    half = s.Rational(1, 2)
    identity(A * M - 1 - D, "run-entry identity")
    identity(half - q * (M + D) - (1 - 3*q - q**2) / (2*(1-q-q**2)), "(1)")

    # At entry write x_(i-2) = sign*d, x_(i-3) = -R+w.
    # For a^2 >= q, both signs give a sum of nonnegative terms.
    upper = 1 + q * R
    prev = 1 - a * d + q * (R - w)
    for sign in (-1, 1):
        gap = A * upper - a * prev - q * sign * d
        identity(gap - ((A-a)*upper + (a**2-q*sign)*d + a*q*w), "(2) large a")
    # The other case uses only the two upper bounds, with a < 1.
    identity(A*upper-a*x-q*y - ((1-a)*upper+a*(upper-x)+q*(upper-y)), "(2) small a")
    delta = a*d - q*prior - 1 - d
    identity(delta - ((a-A)*d + q*(d-prior) - 1), "increment update")
    identity(A*upper-1 - (D+A*q*(R-D)), "entry excess")
    identity((A+1)*upper-1 - (D+M+(A+1)*q*(R-D)), "increment excess")
    C = A*q + (A+1)*q**2 / (1-q)
    identity(C - q*(1+2*q)/(1-q), "(3) geometric sum")
    identity(s.Rational(5, 6)-C - (1-3*q)*(5+4*q)/(6*(1-q)), "(3) strict bound")
    print("PASS  (1)-(3) margin, run entry, increments and geometric sum")

    p = 1 / (1 + a + q)
    c = (a + q - 1) / 2
    e = (1 + q**2 - a*(1-q)) / 2

    def energy(u, v):
        return (u-p)**2 + 2*c*(u-p)*(v-p) + e*(v-p)**2

    for u, magnitude, depth in ((x, x, 0), (-d, d, d)):
        drop = energy(u, y) - energy(1-a*magnitude-q*y, u)
        rhs = (1-q)*(A-a)*(u-y)**2/2 + 4*a*depth*(half-q*y-c*depth)
        identity(drop - rhs, "(4) branch")
    identity((1-A*x-q*y)+x-1/A + q*(x+y-1/A), "endpoint sum")
    print("PASS  (4) both affine branches and the endpoint sum")


def check_kernel():
    t, q, r = s.symbols("t q r")
    g2 = t*t - q
    g3 = t*g2 - q*t
    identity(g2.subs(t, 1-q) - (1-3*q+q**2), "G2 lower endpoint")
    identity(-2*t*g3 - (2*q**2 - 2*(t*t-q)**2), "G3 bound")
    tail = r * s.diff(r**5 / (1-r), r)
    identity(tail - r**5*(5-4*r)/(1-r)**2, "tail starting at j=4")
    bound = Q(551, 1000)
    require(bound**4 + 3*bound**2 > 1, "radius comparison")
    total = 2*bound**4 + bound**5*(5-4*bound)/(1-bound)**2
    require(total < Q(9, 10), "(5) tail")
    print(f"PASS  (5) G2, G3 and tail bound {total} < 9/10")


def check_inversion_and_endpoint():
    q = s.symbols("q", positive=True)
    a, x = s.symbols("a x", real=True)
    # H F^{-1} = L_(a/q,-1/q) H. Use the lag sign for both branches.
    z = s.symbols("z", positive=True)
    for lag in (z, -z, 0):
        lhs = (1-x-a*abs(lag), q*lag)
        rhs = step((q*lag, q*x), a/q, 1/q)
        for u, v in zip(lhs, rhs):
            identity(u-v, "inversion")
    endpoint = (s.sqrt(13)-3)/2
    identity(endpoint**2 + 3*endpoint - 1, "endpoint polynomial")
    identity(endpoint/(1-endpoint-endpoint**2)-s.Rational(1, 2), "critical depth")
    # Polynomial in Eq. (9) of arXiv:2612.30494v1, specialized formally.
    A = 1 + q
    identity(A**2-(1-q)*A-(1-q+q**2)-(q**2+3*q-1), "collision polynomial")
    half = s.Rational(1, 2)
    cycle = [(-half, 1+endpoint/2), (0, -half), (1+endpoint/2, 0)]
    require(len(set(cycle)) == 3, "least period")
    for point, target in zip(cycle, cycle[1:] + cycle[:1]):
        for u, v in zip(step(point, 1+endpoint, endpoint), target):
            identity(u-v, "endpoint three-cycle")
    print("PASS  inversion, collision polynomial and exact endpoint three-cycle")


def check_signed_returns():
    """Test all sign words of lengths 1 through 9, including singular equations."""
    q = Q(3, 10)
    a = 1 + q
    regular = inconsistent = families = 0
    rejected = endpoints = midpoints = 0
    for n in range(1, 10):
        points = set()
        for signs in product((-1, 1), repeat=n):
            # Affine coordinates of the iterate, stored as two rows (x,y,constant).
            row, lag = (Q(1), 0, 0), (0, Q(1), 0)
            for sign in signs:
                new = tuple(-sign*a*u-q*v+w for u, v, w in zip(row, lag, (0, 0, 1)))
                row, lag = new, row
            u, v, h = row
            w, z, k = lag
            det = (1-u)*(1-z) - v*w
            nx = (1-z)*h + v*k
            ny = w*h + (1-u)*k
            if not det:
                if nx or ny:
                    require(max(signs) == -1, "unexpected inconsistent word")
                    inconsistent += 1
                    continue
                require(n % 2 == 0 and min(signs) == 1, "unexpected singular family")
                require(1-u == -v == a*h and -w == 1-z == a*k and (h or k),
                        "consistent equations must reduce to x+y=1/a")
                # On that line the all-positive branch swaps the coordinates.
                # Its first two sign constraints are exactly x>=0 and y>=0.
                families += 1
                continue
            regular += 1
            start = (nx/det, ny/det)
            point = start
            for sign in signs:
                if sign * point[0] < 0:
                    rejected += 1
                    break
                point = step(point, a, q)
            else:
                require(point == start, "admissible solution failed actual return")
                points.add(start)
                if n % 2:
                    midpoints += 1
                else:
                    endpoints += 1
        if n % 2:
            p = 1 / (2*a)
            require(points == {(p, p)}, "odd return")
        else:
            require(points == {(0, 1/a), (1/a, 0)}, "regular even returns")
    require((regular, inconsistent, families) == (1009, 9, 4), "word counts")
    require((rejected, endpoints, midpoints) == (952, 52, 5), "sign multiplicities")
    print(f"PASS  q=3/10, a=13/10, lengths 1..9: {regular} nonsingular,"
          f" {inconsistent} inconsistent, {families} segment families")
    print(f"PASS  nonsingular words: {rejected} inadmissible, {endpoints} endpoint words,"
          f" {midpoints} midpoint words")


def check_negative_controls():
    q = Q(1, 3)
    a = 1 + q
    D = q / (1-q-q*q)
    M = 1 + q*D
    require(Q(1, 2)-q*(M+D) < 0, "margin should fail at q=1/3")
    # States use the preceding scalar value as their second coordinate.
    x, y, z = Q(1, 16), Q(17, 16), Q(-7, 16)
    cycle = [(x, z), (y, x), (z, y)]
    require(len(set(cycle)) == 3 and z < 0, "period and location")
    for point, target in zip(cycle, cycle[1:] + cycle[:1]):
        require(step(point, a, q) == target, "outside three-cycle")
    require(step((x, x), a, q) == (Q(43, 48), x), "misprinted initial state")
    require(step((x, x), a, q) != cycle[1], "failed to reject incorrect lag")
    print("PASS  q=1/3: negative margin, off-segment three-cycle, wrong lag rejected")


if __name__ == "__main__":
    check_runs_and_drop()
    check_kernel()
    check_inversion_and_endpoint()
    check_signed_returns()
    check_negative_controls()
    print("All auxiliary checks passed. The proof is analytic.")
