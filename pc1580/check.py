"""Exact checks of finite calculations in proof.md. No external data or packages."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def require(test, label):
    if not test:
        raise ValueError(label)


def reject(label, test, *args):
    try:
        test(*args)
    except ValueError as e:
        if str(e) != label:
            raise
        print("PASS negative test - rejected", label)
        return
    raise RuntimeError("missed negative test " + label)


def det(a):
    return a[0] * a[3] - a[1] * a[2]


def tr(a):
    return a[0] + a[3]


def mul(a, b):
    x, y, z, w = a
    p, q, r, s = b
    return (x*p + y*r, x*q + y*s, z*p + w*r, z*q + w*s)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def hull(sign=-1):
    mats = list(product((-1, 0, 1), repeat=4))
    for a, b in product(mats, repeat=2):
        total = tuple(x+y for x, y in zip(a, b))
        require(tr(a)*tr(b)-tr(mul(a, b)) == det(total)-det(a)-det(b),
                "polarization")
    weights = (Q(1, 6), Q(1, 3), Q(1, 2))
    for i, a in enumerate(mats):
        group = (a, mats[(i+17) % len(mats)], mats[(3*i+11) % len(mats)])
        avg = tuple(sum(p*x for p, x in zip(weights, col)) for col in zip(*group))
        mixed = sum(weights[j]*weights[k]*det(sub(group[j], group[k]))
                    for j, k in combinations(range(3), 2))
        require(det(avg) == sum(p*det(b) for p, b in zip(weights, group)) + sign*mixed,
                "convex determinant sign")
    print("PASS polarization on 6561 pairs and determinant identity on 81 mixtures")


def hull_warning():
    a, b = (0, 4, 0, 0), (0, 0, 4, 0)
    midpoint = tuple(Q(x+y, 2) for x, y in zip(a, b))
    require(det(a) == det(b) == 0, "nilpotents")
    require(abs(det(midpoint)) <= Q(1, 10000), "endpoint-only determinant test")


def constants(trace_threshold=14, radius_divisor=1600):
    # Worst-case endpoint inequalities for Section 2, not a grid over t.
    delta, tau = Q(1, 100), Q(1, 4)
    eps = (delta/tau)**2
    require(Q(5, 2)*tau + 6*delta < 1, "small trace norm")
    require(1-4*eps >= Q(99, 100)**2, "eigenvalue gap")
    require(6+2 <= 9*Q(99, 100), "small diagonal")
    ud = 9*(1+9*eps)
    require(ud+1 <= 11 and 2*ud+6 <= 25, "mixed entries")
    require(11+25 == 36 and 6**2 == 36, "product bound")
    require(9/tau+80 == 116 and Q(36, 80)+36*delta**2 < 1, "row bounds")
    lower = trace_threshold - 9*delta/tau - 6
    upper = 6 + 9*delta/tau
    require(lower > upper and upper*delta < 1, "cone separation")
    require(Q(1, 20000)+delta**2/2 <= delta**2, "mixture budget")
    require(1-116*delta**2-trace_threshold*delta > 2*delta, "trace oscillation")
    require(Q(16, radius_divisor) <= delta, "diameter divisor")
    require(Q(2, 64) <= Q(1, 16), "tube nesting")
    print("PASS norm, cone, oscillation, diameter and tube constants")


def iterate(x, y, b, c, depth):
    matrix = (1, 0, 0, 1)
    for _ in range(depth):
        matrix = mul((2*x, -b, 1, 0), matrix)
        x, y = x*x+c-b*y, x
    return x, y, matrix


def companion(sign=-1):
    # Evaluate D(P,q), the inverse chart, and the full conjugate separately.
    count = 0
    for b, c, x, y, w, depth in product(
            (Q(1, 3), Q(-1, 4)), (Q(-2, 3), Q(1, 5)),
            (Q(-2, 5), Q(3, 7)), (Q(-1, 4), Q(1, 6)),
            (Q(1, 7), Q(5, 3)), range(1, 6)):
        u, v, a = iterate(x, y, b, c, depth)
        _, _, d = iterate(u, v, b, c, depth)
        require(det(a) == b**depth and a[2] != 0 and d[2] != 0, "sample branch")
        dz = (w/a[2], -w*a[3]/a[2], 0, w)
        dtz = mul(a, dz)
        df = mul((d[2]/w, d[3]/w, 0, 1/w), dtz)
        require(dtz[1] == -b**depth*dz[0] and df[2:] == (1, 0), "inverse chart")
        require(df[1] == sign*b**depth*d[2]*dz[0]/w, "transverse sign")
        count += 1
    print("PASS companion differential on", count, "exact local jets of both signs")


def interpolation():
    # Exact inversion of the system for one-sided differences in Section 3.1.
    count = 0
    for k in range(2, 11):
        for direction in (-1, 1):
            nodes = [direction*i for i in range(k)]
            for degree in range(k):
                coeffs = [0]*k
                for i, a in enumerate(nodes):
                    row = [Q(1)]
                    for j, b in enumerate(nodes):
                        if j == i:
                            continue
                        row = [h-l*b for h, l in zip([0]+row, row+[0])]
                    factor = Q(a**degree, prod(a-b for b in nodes if b != a))
                    coeffs = [h+factor*l for h, l in zip(coeffs, row)]
                require(coeffs == [int(i == degree) for i in range(k)], "node inversion")
                count += 1
    print("PASS two-sided choice of one-sided interpolation on", count, "monomials")


def rates(rate):
    # Rates in units where chi=1, with all subexponential terms omitted.
    require(all(1-k*rate > 0 for k in (1, 3, 4)), "borderline growth rate")


if __name__ == "__main__":
    constants()
    hull()
    companion()
    interpolation()
    rates(Q(249, 1000))
    print("PASS strict exponential margins at branch growth 249/1000 of chi")
    reject("cone separation", constants, 12)
    reject("diameter divisor", constants, 14, 1500)
    reject("convex determinant sign", hull, 1)
    reject("endpoint-only determinant test", hull_warning)
    reject("transverse sign", companion, 1)
    reject("borderline growth rate", rates, Q(1, 4))
    print("PASS finite checks only. No dynamical hypotheses or infinite limits certified.")
