"""Exact spot checks for PC-91403. Python 3.9+, standard library only."""

from fractions import Fraction as Q
from itertools import permutations


def require(condition, what):
    if not condition:
        raise ValueError(what)


def reject(test, what):
    try:
        test()
    except ValueError as exc:
        require(str(exc) == what, "unexpected rejection")
        return 1
    raise RuntimeError("accepted altered " + what)


def linear(terms):
    result = []
    for scale, poly in terms:
        result.extend([Q(0)] * max(0, len(poly) - len(result)))
        for j, value in enumerate(poly):
            result[j] += scale * value
    return result


def product(p, q):
    return linear((value, [Q(0)] * j + q) for j, value in enumerate(p))


def moment(p, end=Q(1), j=0):
    return sum(c * end ** (i+j+1) / (i+j+1) for i, c in enumerate(p))


def determinant(a):
    total = Q(0)
    for order in permutations(range(len(a))):
        term = Q(1)
        for i, j in enumerate(order):
            term *= a[i][j] * (-1) ** sum(k > j for k in order[:i])
        total += term
    return total


def wave(n, c, i):
    # Coefficients of ((z-c)/(1-cz))^i, obtained by formal division.
    top = [Q(1)]
    bot = [Q(1)]
    for _ in range(i):
        top = product(top, [-c, Q(1)])
        bot = product(bot, [Q(1), -c])
    top.extend([Q(0)] * (n+1-len(top)))
    series = []
    for j in range(n+1):
        series.append(top[j] - sum(bot[k]*series[j-k]
                                   for k in range(1, min(i, j)+1)))
    require(product(bot, series)[:n+1] == top, "series")
    return series


def trial():
    # Section 2 with a fixed test order m. No asymptotic floor is needed.
    n, m, delta, c = 24, 2, Q(1, 4), Q(3, 7)
    lo, hi = Q(1, 3), Q(17, 33)
    require((lo-c)/(1-c*lo) == Q(-1, 9) and
            (hi-c)/(1-c*hi) == Q(1, 9), "disk interval")
    xi = [(1+delta)/(1-delta), -2/(1-delta)]
    cheb = [[Q(1)], xi]
    for _ in range(2, n+1):
        cheb.append(linear([(2, product(xi, cheb[-1])), (-1, cheb[-2])]))
    basis = [linear(zip(wave(n, c, i), reversed(cheb))) for i in range(m+2)]
    rows = [[moment(p, delta, j) for p in basis] for j in range(m)]
    rows.append([moment(p) for p in basis])
    weights = [(-1)**i * determinant([r[:i]+r[i+1:] for r in rows])
               for i in range(m+2)]
    f = linear(zip(weights, basis))
    require(len(f) == n+1 and f[-1] != 0, "test degree")

    def flux(p):
        require(moment(p) == 0, "flux")
        require(all(moment(p, delta, j) == 0 for j in range(m)), "missed moment")

    flux(f)
    square = product(f, f)
    full = moment(square)
    require(0 < full - moment(square, delta) < full, "nontrivial norm")
    bad = reject(lambda: flux(linear([(1, f), (1, [Q(1)])])), "flux")
    bad += reject(lambda: flux(linear([(1, f), (1, [Q(-1, 2), Q(1)])])),
                  "missed moment")
    print("PASS exact trial n=24 m=2 delta=1/4, two missed moments and total flux")
    return f, bad


def geometry(half_difference, q2):
    d, r = Q(13, 8), Q(7, 8)
    gap = d-r
    require(half_difference == 1-gap and gap**2 + 4*d*r*q2 == 1, "contact")
    for v in [Q(0), Q(2, 3), Q(1)]:
        require(4*d*r*(1-q2*v*v) ==
                (1-v*v)*4*d*r + v*v*((d+r)**2-1), "denominator")
    # Verify both sides of tangency and the equality case.
    for x in [Q(0), Q(1, 4), Q(3, 4), Q(1)]:
        for y in [Q(1, 4), Q(1, 2), Q(1), Q(3)]:
            nearest = (((3+y)/2)-((1+x)/2))**2
            require((nearest < 1) == (x > y) and
                    (nearest == 1) == (x == y), "sweep")
    # y=1/4, x=3/4. The blocked sector is on the x>y side.
    require(0 < q2 < 1 and 2*r-1 > 2*d-3, "sector")


def primitives(f, sign):
    # Polynomial identity underlying (6) and (12), tested at a fixed y.
    y = Q(1, 4)
    F2 = [moment(f, j=1), -moment(f)]
    F2 += [c/((j+1)*(j+2)) for j, c in enumerate(f)]
    F2y = sum(c*y**j for j, c in enumerate(F2))

    def swept(poly):
        return moment(poly)-moment(poly, y)

    for length in range(1, 6):
        phi = [Q(1)]
        for _ in range(length):
            phi = product(phi, [-y, Q(1)])
        second = [j*(j-1)*a for j, a in enumerate(phi) if j >= 2]
        expected = (sign*F2y if length == 1 else 0) + swept(product(second, F2))
        require(swept(product(phi, f)) == expected, "boundary sign")


def series_recurrence():
    # J_j recurrence in (8), after differentiating and clearing the radical.
    for j in range(1, 7):
        b2 = Q(1, 10)
        v = Q(2, 5)
        derivative = (2*j-1)*v**(2*j-2)*(v*v+b2)+v**(2*j)
        require(derivative-(2*j-1)*b2*v**(2*j-2) == 2*j*v**(2*j),
                "log coefficient recurrence")


def main():
    require(2*21**4 < 3*19**4 and 20**2 + 1 < 21**2, "comparison")
    f, bad = trial()
    q2 = Q(1, 13)
    geometry(Q(1, 4), q2)
    bad += reject(lambda: geometry(Q(1, 4), -q2), "contact")
    primitives(f, 1)
    bad += reject(lambda: primitives(f, -1), "boundary sign")
    series_recurrence()
    print("PASS contact, denominator, integration by parts and log recurrence")
    require(bad == 4, "negative control count")
    print("PASS 4 negative controls: flux, missed moment, contact, boundary sign")
    print("Scope: exact algebra checks only. The asymptotic claims use proof.md.")


if __name__ == "__main__":
    main()
