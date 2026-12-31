"""Finite checks for PC-6790. Python >=3.9, standard library, no file access."""
from fractions import Fraction as Q
from itertools import product


def require(test, message):
    if not test:
        raise AssertionError(message)


def negative(label, test):
    require(not test, "unexpected acceptance of " + label)
    print("REJECT", label)


def gap_of_graph(a, t, function, slope, knots):
    """Exact numerator of (5) for a continuous piecewise affine graph."""
    cuts = [a - t] + [x for x in knots if a - t < x < a + t] + [a + t]
    best = Q(0)
    for l, r in zip(cuts, cuts[1:]):
        z = (l + r) / 2
        best = max(best, function(z) - function(a) - slope(z) * (z - a))
    return best


def check_geometry():
    # Nonuniform cutoff for the defect, despite a bound at each center.
    count = 0
    for a, t, L in product([Q(i, 16) for i in range(-16, 17)],
                           [Q(2)**j for j in range(-8, 4)], [1, 3, 37]):
        num = gap_of_graph(a, t, lambda z: -L*abs(z),
                           lambda z: -L if z > 0 else L, [Q(0)])
        require(num == (2*L*abs(a) if t > abs(a) else 0), "edge formula")
        count += 1
    print("PASS exact reentrant edge cases", count)
    negative("uniformly small defect at moving centers",
             all(2*abs(t/2)/t <= Q(1, 8) for t in (Q(1, 2**i) for i in range(30))))

    # The two directions suffice in one base variable. Check the increment
    # directly without relying on a net for this piecewise affine example.
    knots = [Q(-3, 8), Q(-1, 16), Q(0), Q(1, 32), Q(5, 8)]
    weights = [Q(2), Q(7, 4), Q(11, 5), Q(1, 5), Q(4)]
    M = sum(weights)
    eta = Q(1, 4)

    def h(z):
        return sum(w*abs(z-x) for x, w in zip(knots, weights))

    def dh(z):
        return sum(w*(1 if z > x else -1) for x, w in zip(knots, weights))

    def f(z):
        return 3*abs(z) - h(z) - eta/4*abs(z-knots[1])

    def df(z):
        return (3 if z > 0 else -3) - dh(z) - eta/4*(1 if z > knots[1] else -1)

    checked = bad = 0
    for a in (Q(i, 64) for i in range(-64, 65)):
        totals = [Q(0), Q(0)]
        for j in range(14):
            t = Q(4, 2**j)
            increments = []
            for i, v in enumerate((-1, 1)):
                inc = (h(a+2*t*v) - 2*h(a+t*v) + h(a))/(2*t)
                require(inc >= 0, "convex ray monotonicity")
                increments.append(inc)
                totals[i] += inc
            if gap_of_graph(a, t, f, df, knots) > eta*t:
                require(max(increments) > eta/4, "failed charge")
                bad += 1
            checked += 1
        require(max(totals) <= 2*M, "telescoping budget")
    require(0 < bad < checked, "bad-scale test must be nonvacuous")
    print("PASS exact convex increments and perturbation", checked, "scales,", bad, "bad")
    negative("convex count applied with a concave control function",
             -h(2) + 2*h(1) - h(0) >= 0 and -h(1) + 2*h(0) - h(-1) >= 0)


def check_summation():
    cases = 0
    for k, n, beta in product((2, 5, 11), (2, 3, 6), (1, 2, 5)):
        J = 2**(k*n)
        gain = 1 + Q(1, 16*k*beta*J)
        theta = ((J-1)*gain**(k*beta) + Q(1, 2)**beta)/J
        require(gain**k <= 2 and theta < 1, "block inequality")
        require(gain**(k-1)/4 <= Q(1, 2), "bad step survived")
        cases += 1
    print("PASS exact block parameter cases", cases)
    negative("no discounted child but strict contraction", Q(1)**8 < 1)
    negative("no penalty on a fourfold exceptional step", 4*Q(101, 100)**3 <= Q(1, 2))

    cases = 0
    for m, k in product((1, 2, 4, 7), range(14, 45)):
        # Synthetic log masses at s*2^(-i), checked by two independent sums.
        logs = [-i**2 - 5*i for i in range(k+1)]
        end = (k//m)*m
        total = sum(logs[i-m]-logs[i] for i in range(m, k+1, m))
        require(total == logs[0]-logs[end] <= logs[0]-logs[k], "telescoping")
        cases += 1
    print("PASS exact log-increment identities", cases)
    negative("overlapping increments treated as disjoint",
             sum(i-(i-2) for i in range(2, 7)) == 6)


if __name__ == "__main__":
    check_geometry()
    check_summation()
    print("PASS finite checks only. No PDE or official checker verdict.")
