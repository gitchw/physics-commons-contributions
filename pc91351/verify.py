"""Exact finite inequalities for the proof. No floating point or network access."""
from fractions import Fraction as F
from functools import lru_cache

BETA = F(249, 250)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


@lru_cache(None)
def odd_sum(n):
    return sum(F(1, 2 * j + 1) for j in range(n + 1))


def C(n):
    return 2 * (n + 1) / odd_sum(n)


def fixed_checks():
    require(odd_sum(16) < F(12, 5), "rectangular induction base")
    require(odd_sum(64) < F(16, 5), "triangular induction base")
    require(8 * F(17, 16) * F(290, 256)**2 < (BETA * F(10, 3))**2, "large rows")
    require(3 * F(4, 5) < BETA * F(9, 16) * 5, "large triangular levels")
    require(C(15) < 15, "small row constant")
    require(1 / (F(1, 3) - F(1, 95)) == F(285, 92), "first tail correction")
    require(F(9, 92) > (1 - BETA) * 7, "one-cell slack")
    require(F(999, 1000) * F(4997, 5000) > BETA + F(1, 1000),
            "weight reserve")
    require(F(100, 55) - F(11, 1000) > F(10, 6), "right triangle residual")
    require(F(1, 32) > F(11, 1000), "right triangle derivative")


def rectangular():
    switches = []
    envelopes = []
    for n in range(1, 16):
        for m in range(1, 9):
            if m == n == 1:
                continue
            r = min(F(1), F(2*n + 1, m*(m + 2)))
            w = (n*n + m*m*r) * (2*m + 1)*r
            cost = n*n*C(n) + m*m*r*r*C(m)
            require(w < BETA * cost, ("switch", n, m))
            switches.append((w/cost, n, m))
        ratio = F((n+1)**2 * 19 * (2*n+1), 99*n*n) / C(n)
        require(ratio < BETA, ("envelope", n))
        envelopes.append((ratio, n))
    require((len(switches), len(envelopes)) == (119, 15), "rectangular coverage")
    ratio, n, m = max(switches)
    print(f"PASS rectangle: 119 switches, 15 envelopes; max switch W/P = {ratio} at n={n}, m={m}")


def trace_cost(Q, first, d, B, limit):
    # The factor 4/(9*limit) bounds the entire remaining infinite sum.
    require(Q > 0 and 3*Q*first >= B-d and limit >= first, "tail hypothesis")
    total = F(4, 9*limit)
    for h in range(first, limit+1):
        x = d + 3*h*(Q+h)
        require(x > B, "nonpositive tail weight")
        total += F((Q+2*h)**2, x*(x-B))
    return Q*Q / total


def triangular_cases():
    # Enumerate i >= j directly, with i > j in the half triangle.
    for half in (False, True):
        for n in range(2, 64):
            least = min(a*a + a*b + b*b for a in range(1, n+1)
                        for b in [n+1-a] if not half or a > b)
            for j in range(1, n//2+1):
                i = n - j
                if half and i == j:
                    continue
                d = i*i + i*j + j*j
                B = least
                if j > 1:
                    B = min(B, (i+1)**2 + (i+1)*(j-1) + (j-1)**2)
                if B > d:
                    yield half, n, i-j, d, B


def triangular(limit=16, second=True):
    ratios = []
    for half, n, p, d, B in triangular_cases():
        cost = trace_cost(n, 1, d, B, limit)
        if second and p == n-2 and n <= 6:
            cost += trace_cost(n-1, 2, d, B, limit)
        ratios.append((d*(B-d)/cost, half, n, p, B))
    require(len(ratios) == 817, "triangular coverage")
    return max(ratios)


def orbit_checks():
    # Check the reflection formula independently on a finite grid.
    seen = set()
    for i in range(1, 19):
        for j in range(1, 19):
            orbit = {(i, j)}
            while True:
                images = {(-a, a+b) for a, b in orbit} | {(a+b, -b) for a, b in orbit}
                if images <= orbit:
                    break
                orbit |= images
            require(len(orbit) == 6 and seen.isdisjoint(orbit), "orbit collision")
            seen |= orbit
            require({a*a+a*b+b*b for a, b in orbit} == {i*i+i*j+j*j}, "bad energy")
            require({abs(a+b) for a, b in orbit} == {i, j, i+j}, "bad normal index")
    print("PASS diagnostic: 324 reflection orbits, six distinct frequencies each")


def negative_tests():
    # Removing an essential cost or coarsening the remainder must spoil a certificate.
    n, m, r = 3, 2, F(7, 8)
    w = (n*n + r*m*m)*(2*m+1)*r
    require(w > n*n*C(n), "missing horizontal tail went undetected")
    require(triangular(second=False)[0] > 1, "missing second triangular line went undetected")
    require(triangular(limit=8)[0] > 1, "coarse remainder went undetected")
    require(6 > BETA*(C(1)+C(1)), "uncorrected one-cell case went undetected")
    print("PASS negative controls: dropped row, dropped second line, eight terms, uncorrected square")


if __name__ == "__main__":
    fixed_checks()
    print("PASS rational constants and induction bases")
    rectangular()
    ratio, half, n, p, B = triangular()
    require(ratio < BETA, "triangular bound")
    print(f"PASS triangles: 817 cases below 249/250; worst half={half}, n={n}, p={p}, B={B}")
    orbit_checks()
    negative_tests()
    print("PASS all finite proof checks (not an official checker)")
