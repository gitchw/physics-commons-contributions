"""Exact checks of identities and examples, independent of the existence proofs."""

from fractions import Fraction as Q
from itertools import combinations
from math import ceil


def require(ok, name):
    if not ok:
        raise AssertionError(name)


def wedge(u, v):
    return tuple(u[i]*v[j] - u[j]*v[i] for i, j in combinations(range(4), 2))


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def scale(a, v):
    return tuple(a*x for x in v)


def lift(sign=1, base=True):
    # Last-plane translation (x+u, y+v). Order of variables: p1,p2,x,y.
    # Test arbitrary rational values and jets, including mixed second derivatives.
    dp = [(1, 0, 0, 0), (0, 1, 0, 0)]
    dx, dy = (0, 0, 1, 0), (0, 0, 0, 1)
    for j in range(1, 9):
        u, v, x, y = Q(j, 3), Q(-3, j), Q(5, 7), Q(2*j, 5)
        du, dv = (Q(2*j, 5), Q(-1, 3), 0, 0), (Q(3, 7), Q(j+1, 4), 0, 0)
        hu = ((Q(2), Q(j, 7), 0, 0), (Q(j, 7), Q(-1), 0, 0))
        hv = ((Q(-5), Q(1, j), 0, 0), (Q(1, j), Q(2), 0, 0))
        total = wedge(add(dx, du), add(dy, dv))
        for i in range(2):
            # G=(u*y-v*x)/2. Thus L_i=x*v_i-y*u_i+(u*v_i-v*u_i)/2.
            dli = add(scale(dv[i], dx), scale(-du[i], dy),
                      scale(x + u/2, hv[i]), scale(-y - v/2, hu[i]))
            if base:
                dli = add(dli, scale(dv[i]/2, du), scale(-du[i]/2, dv))
            total = add(total, scale(sign, wedge(dp[i], dli)))
        if total != wedge(dx, dy):
            return False
    return True


def feasible(n, a, r, caps, *, weak_volume=False, weak_width=False):
    if not (n >= 3 and 0 < r/2 <= a < r and all(c > 0 for c in caps)):
        raise ValueError("outside the test theorem")
    volume = sum(c**n for c in caps)
    limit = r**n - a**n
    width = max(caps, default=Q(0))
    return ((volume <= limit if weak_volume else volume < limit)
            and (width <= r-a if weak_width else width < r-a))


def fraction(n, a, r, k):
    return min(Q(1), k*(r-a)**n/(r**n-a**n))


def main():
    require(lift(), "mixed forms")
    require(not lift(-1), "reversed angular sign undetected")
    require(not lift(base=False), "missing parameter term undetected")
    print("PASS  two-parameter suspension, 8 rational jets, 2 bad lifts rejected")

    # The time derivative plus the exact correction is zero. A radial
    # area expansion must be precomposed with the inverse radial map.
    for rho in (Q(2, 5), Q(7, 3), Q(11, 8)):
        require(1-rho + (rho-1) == 0, "Moser path")
        require(1-rho - (rho-1) != 0, "reversed Moser sign undetected")
        require(rho*(1/rho) == 1 and rho*rho != 1, "wrong radial direction")
    print("PASS  Moser and radial signs, reversed choices rejected")

    a, r = Q(1, 2), Q(1)
    require(feasible(3, a, r, [Q(49, 100), Q(1, 4)]), "unequal slack")
    volume_edge = [Q(1, 4)]*56
    width_edge = [a]
    require(not feasible(3, a, r, volume_edge), "equal volume accepted")
    require(not feasible(3, a, r, width_edge), "equal width accepted")
    require(feasible(3, a, r, volume_edge, weak_volume=True), "volume control")
    require(feasible(3, a, r, width_edge, weak_width=True), "width control")
    require(feasible(3, a, r, [a-Q(1, 10**9)]*7), "endpoint shrink")
    require(fraction(3, a, r, 6) == Q(6, 7), "k=6")
    require(fraction(3, a, r, 7) == 1, "k=7")
    print("PASS  n=3, a/R=1/2, p6=6/7, p7=1, strict endpoints distinguished")

    a = Q(3, 5)
    require(fraction(3, a, r, 12) == Q(48, 49), "k=12")
    require(fraction(3, a, r, 13) == 1, "k=13")
    print("PASS  n=3, a/R=3/5, p12=48/49, p13=1")
    cases = 0
    for n in range(3, 10):
        for m in range(2, 26):
            r = Q(11, 7)
            a = r*(1-Q(1, m))
            threshold = m**n - (m-1)**n
            require(ceil((r**n-a**n)/(r-a)**n) == threshold, "threshold")
            require(fraction(n, a, r, threshold-1) == Q(threshold-1, threshold),
                    "last deficit")
            require(fraction(n, a, r, threshold) == 1, "first full count")
            cases += 1
    print(f"PASS  {cases} scaled shell thresholds and last deficits")
    print("Scope: finite algebraic checks only. See proof.md for the geometry.")


if __name__ == "__main__":
    main()
