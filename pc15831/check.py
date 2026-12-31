"""Finite regression tests for PC-15831. Python standard library only.

Run with python -B check.py. All geometric tests use exact arithmetic.
This is a companion to the proof and has no role as an official checker.
"""

from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt


def require(value, message):
    if not value:
        raise ValueError(message)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(c, a):
    return c * a[0], c * a[1]


def sub(a, b):
    return add(a, scale(-1, b))


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def primitive(a):
    return gcd(*a) == 1


def square_test():
    # In the unit square development every lattice point is a marked tip.
    # Along a lattice vector the first tip is characterized by gcd = 1.
    r, b = 100, 22
    rays = sorted(
        ((x, y) for x in range(1, r + 1)
         for y in range(1, isqrt(r * r - x * x) + 1)
         if primitive((x, y))),
        key=lambda a: Q(a[1], a[0]),
    )
    short = (r - b) ** 2
    old = sum(dot(v, v) <= short for v in rays)
    internal = 0
    for p, q in zip(rays, rays[1:]):
        require(cross(p, q) == 1, "unexpected lattice gap")
        require(primitive(sub(p, q)), "chord contains a lattice tip")
        if min(dot(p, p), dot(q, q)) > short:
            internal += 1
    require(len(rays) - old <= old + 1 + internal, "run count")
    require(not primitive((4, 6)), "accepted a ray passing through (2,3)")
    require(not primitive(sub((1, 3), (3, 1))), "skipped a cut at (1,1)")
    print("Square first hits", len(rays), "old", old, "new-new gaps", internal)
    print("Negative controls: intermediate tip and nonconsecutive cut rejected")


def axis(t):
    # t = tan(beta/2), unit vector pointing up and left.
    return (t * t - 1) / (1 + t * t), 2 * t / (1 + t * t)


def interior(z, a, d):
    # Barycentric signs for (-d/2,0), (d/2,0), a.
    u, v = (-Q(d, 2), 0), (Q(d, 2), 0)
    return all(cross(sub(q, p), sub(z, p)) > 0
               for p, q in ((u, v), (v, a), (a, u)))


def packing_test():
    # rho = 1. Relative changes in t bound the relative change in beta
    # by concavity for t1 >= t2 and by a factor 2 for small t1 < t2.
    cases = 0
    for r, d, power, sign in product((200, 500), (10, 21, 40),
                                     (7, 20, 80, 350), (-1, 0, 1)):
        h2 = r - 25
        t2 = Q(1, 10**power)
        t1 = t2 * (1 + sign * Q(d, 201 * r * r))
        a, e = scale(h2, axis(t2)), axis(t1)
        require(dot(a, a) == h2**2 and dot(e, e) == 1, "unit circle")
        for s in (Q(1, 10), Q(h2, 2), h2 - 2, h2 - 1):
            require(interior(scale(s, e), a, d), "midpoint containment")
            cases += 1
        z = scale(Q(2 * h2 - 3, 2), e)
        require(dot(sub(a, z), sub(a, z)) < 9, "cone disk comparison")
        require(abs(cross(sub((-Q(d, 2), 0), a),
                          sub((Q(d, 2), 0), a))) == d * a[1], "area")
    a = scale(175, axis(Q(1, 10**8)))
    require(not interior(scale(174, axis(Q(1, 10**6))), a, 10),
            "excessive angular change accepted")
    require(not interior(a, a, 10), "apex treated as interior")
    print("Midpoint containment tests", cases, "including angles below 1e-300")
    print("Negative controls: large angular change and boundary apex rejected")


def reflect(p, edge):
    a, b = edge
    u, v = sub(b, a), sub(p, a)
    return add(a, sub(scale(Q(2 * dot(v, u), dot(u, u)), u), v))


def affine_test():
    # The vertex list has a reflex corner. Test the algebra of the charts
    # on arbitrary words, without assuming any particular word is feasible.
    vertices = [(0, 0), (4, 0), (4, 4), (2, 1), (0, 3)]
    edges = list(zip(vertices, vertices[1:] + vertices[:1]))
    p = (Q(3, 7), Q(8, 5))
    count = 0
    for word in product(edges, repeat=4):
        value = p
        for edge in reversed(word):
            value = reflect(value, edge)
        image = lambda z: z
        for edge in word:
            a, b = map(image, edge)
            previous = image
            image = lambda z, f=previous, e=(a, b): reflect(f(z), e)
        require(value == image(p), "composition order")
        count += 1
    require(reflect(reflect(p, edges[0]), edges[2]) !=
            reflect(reflect(p, edges[2]), edges[0]), "commuting control")
    print("Affine developments on a concave table", count)
    print("Negative control: reversed composition differs")


def feasible(rows):
    # Strict inequalities row . (a,b,c) > 0.
    for _ in range(3):
        positive = [v for v in rows if v[0] > 0]
        negative = [v for v in rows if v[0] < 0]
        keep = {v[1:] for v in rows if v[0] == 0}
        for p, n in product(positive, negative):
            keep.add(tuple(p[0]*y - n[0]*x for x, y in zip(p[1:], n[1:])))
        rows = keep
        if any(not any(v) for v in rows):
            return False
    return not rows


def separator(plus, minus):
    # Alternative test: the normal must have positive dot product with
    # every positive-minus-negative difference. For a nonempty open arc
    # of normals, a boundary ray has all dots nonnegative. Perturb it
    # towards an active constraint if all active vectors point the same way.
    diffs = {sub(p, n) for p, n in product(plus, minus)}
    if (0, 0) in diffs:
        return False
    for d in diffs:
        for sign in (-1, 1):
            if all((sign * cross(d, e), dot(d, e)) > (0, 0) for e in diffs):
                return True
    return False


def word_test():
    valid = 0
    total = 0
    for choices in product((0, 1), repeat=6):
        # An unfolded walk in two copies of a scalene triangle. The line
        # enters across uv and leaves through vw or wu. Label u positive,
        # v negative for a CCW triangle. Reverse the shared edge each step.
        u, v, w = (0, 0), (5, 0), (1, 3)
        plus, minus = {u}, {v}
        for choice in choices:
            if choice:
                plus.add(w)
                x, y, z = v, w, u
            else:
                minus.add(w)
                x, y, z = w, u, v
            u, v, w = y, x, reflect(z, (x, y))
            require(cross(sub(v, u), sub(w, u)) > 0, "chart orientation")
        rows = {(x, y, 1) for x, y in plus}
        rows.update((-x, -y, -1) for x, y in minus)
        ok = feasible(rows)
        require(ok == separator(plus, minus), "feasibility disagreement")
        total += 1
        valid += int(ok)
    require(0 < valid < total, "missing infeasible or feasible example")
    require(not feasible({(1, 0, 1), (-1, 0, -1)}), "strictness lost")
    print("Six-traversal tests", total, "feasible", valid, "infeasible", total-valid)
    print("Negative control: contradictory strict constraints rejected")


def scales_test():
    # Tiny cancellation without a lower bound on the generating numbers.
    eps = Q(1, 10**400)
    generators = (1, 1 + eps, Q(1, 7), Q(1, 7) + eps**2)
    values = {abs(sum(v * c for v, c in zip(generators, coeffs)))
              for coeffs in product(range(-3, 4), repeat=4)}
    values.discard(0)
    bins = {}
    for x in values:
        j = x.numerator.bit_length() - x.denominator.bit_length()
        if x < Q(2)**j:
            j -= 1
        require(Q(2)**j <= x < Q(2)**(j+1), "wrong bin")
        bins[j] = x
    selected = max(([bins[j] for j in sorted(bins) if j % 2 == p]
                    for p in (0, 1)), key=len)
    sums = {Q(0)}
    for x in selected:
        require(x > max(sums), "failed separation")
        sums |= {s + x for s in sums}
    q = len(selected)
    require(len(sums) == 2**q <= (6*q + 1)**4, "subset sum count")
    bad = {a + 2*b + 3*c for a, b, c in product((0, 1), repeat=3)}
    require(len(bad) < 8, "failed to detect subset sum collision")
    print("Occupied bins", len(bins), "selected", q, "distinct subset sums", len(sums))
    print("Negative control: unseparated values 1,2,3 have a collision")


if __name__ == "__main__":
    square_test()
    packing_test()
    affine_test()
    word_test()
    scales_test()
    print("PASS: finite checks only. The theorem requires mathematical review.")
