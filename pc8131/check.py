"""Finite checks for PC-8131. Standard library only, no proof assistant."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import exp, pi


def require(condition, label):
    if not condition:
        raise ValueError(label)


def arc(values):
    # Read off one period of the ordered action list, including repeated entries.
    v = sorted(x % 1 for x in values)
    n = len(v) - 1
    c = v + [1 + x for x in v]
    return min(c[i + n] - c[i] for i in range(n + 1))


def holomorphic_lifts(phases):
    # Full-coordinate exponential maps in flat suspension coordinates.
    # With shift_0 = 0, any competitor of width < 1 has shifts in {-1,0,1}.
    p = [x % 1 for x in phases]
    for rest in product((-1, 0, 1), repeat=len(p) - 1):
        slopes = [a - x for a, x in zip((0,) + rest, p)]
        yield max(slopes) - min(slopes), slopes


def area_from_density(slopes, line):
    # Integrate the pullback of Fubini-Study using the vector and its derivative.
    # The common exponential factor cancels before evaluating the two norms.
    def density(s):
        shift = max(2 * pi * x * s for x in slopes)
        v = [(j + 1) * exp(2 * pi * x * s - shift)
             for j, x in enumerate(slopes)]
        dv = [2 * pi * x * z for x, z in zip(slopes, v)]
        square = sum(z*z for z in v)
        gram = sum((v[i]*dv[j] - v[j]*dv[i])**2
                   for i in range(len(v)) for j in range(i))
        return line / pi * gram / (square * square)

    steps = 12000
    h = 40.0 / steps
    total = density(-20.0) + density(20.0)
    for j in range(1, steps):
        total += (4 if j % 2 else 2) * density(-20.0 + j*h)
    return total * h / 3.0


def rotation_tests():
    count = 0
    for size in (3, 4, 5):
        for p in combinations_with_replacement(range(7), size):
            phases = [Q(i, 7) for i in p]
            expected = min(holomorphic_lifts(phases))[0]
            require(arc(phases) == expected, "lift enumeration")
            require(expected <= Q(size - 1, size), "universal bound")
            count += 1
    print("Exact ordered actions vs integer lifts:", count, "lists (CP^2 to CP^4)")
    for n in range(2, 10):
        phases = [Q(i, n + 1) for i in range(n + 1)]
        require(arc(phases) == Q(n, n + 1), "sharpness")
        require(arc([Q(1, 3)] * (n + 1)) == 0, "identity")
    print("Identity and evenly spaced phases: PASS (n = 2 through 9)")
    line = Q(7, 3)
    for nums in ((0, 2, 5), (0, 0, 3), (0, 0, 0), (1, 2, 9, 9)):
        p = [Q(i, 10) for i in nums]
        _, slopes = min(holomorphic_lifts(p))
        approx = area_from_density(list(map(float, slopes)), float(line))
        target = line * arc(p)
        require(abs(approx - float(target)) < 1e-8, "area density")
        print("FS area, phases in tenths", nums, "integral %.8f" % approx,
              "exact", target)
    p = [Q(0), Q(1, 10), Q(9, 10)]
    require(max(p) - min(p) > arc(p), "failed to reject a fixed real cut")
    require(arc(p) == Q(1, 5), "wraparound")
    print("Negative test: fixed real cut 9/10 rejected, cyclic width 1/5")
    invol = [Q(0), Q(1, 2), Q(1, 2)]
    order = [arc([j*x for x in invol]) for j in range(1, 4)]
    require(order == [Q(1, 2), 0, Q(1, 2)], "involution powers")
    print("Negative test: third iterate width 1/2 exceeds running minimum 0")


def return_tests():
    # Exhaust all candidate powers directly, without selecting a box collision.
    count = 0
    for r in (2, 3, 4):
        for values in combinations_with_replacement(range(13), r - 1):
            p = [Q(0)] + [Q(x, 13) for x in values]
            best = Q(1)
            for m in range(1, 6**(r-1) + 1):
                best = min(best, arc([m*x for x in p]))
                for L in (3, 4, 5, 6):
                    if m == L**(r-1):
                        require(best <= Q(2, L), "finite return bound")
                        count += 1
    print("Exhaustive return-window checks:", count, "PASS")
    old = [Q(0), Q(1, 101)]
    extra = old + [Q(1, 2)]
    require(arc(old) < Q(1, 10) < arc(extra), "extra residue")
    print("Negative test: new orbit residue invalidates a small-arc inference")


def area_and_filter_tests():
    cases = 0
    for k in (1, 2, 3, 7, 37):
        for width in (Q(1, 4), Q(1, 10000)):
            # Map a unit square by (r,t) = (width*s, k*u) or (rho,tau) =
            # (k*width*s, u). Compute both oriented areas by determinants.
            def rectangle_area(a, b):
                corners = [(0, 0), (a, 0), (a, b), (0, b)]
                return sum(x*v-y*u for (x, y), (u, v) in
                           zip(corners, corners[1:] + corners[:1])) / 2
            up = rectangle_area(k*width, 1)
            down = rectangle_area(width, k)
            require(up == down, "cover Jacobian")
            if k > 1:
                require(k*up != down, "extra degree factor")
            for A in (Q(1, 8), Q(400)):
                require(rectangle_area(k*width + 2*A, 1) - up == 2*A,
                        "collar removal")
                cases += 1
    require(max((2, 2)) <= 3 < sum((2, 2)), "positive period sum")
    require(all(rectangle_area(Q(1, k), k) == 1 for k in (2, 9, 150)),
            "diagonal width")
    print("Cover and collar area checks:", cases, "PASS")
    print("Negative tests: extra degree factor and max-period cutoff rejected")
    print("Negative test: width 1/k leaves area 1, so shrinking alone is insufficient")


def chain_tests():
    # Over F2, differential a -> b and c -> d. Input and output homology
    # representatives are u and v. Test all homotopies K on this small model.
    u, a, b, v, c, d = (1 << i for i in range(6))

    def differential(x):
        return (b if x & a else 0) ^ (d if x & c else 0)

    def point(x):
        return v if x & u else 0

    count = 0
    for ku, kb, ka in product((0, c), (0, c), (0,)):
        def homotopy(x):
            return ((ku if x & u else 0) ^ (kb if x & b else 0)
                    ^ (ka if x & a else 0))

        def deformed(x):
            return point(x) ^ differential(homotopy(x)) ^ homotopy(differential(x))

        for x in range(64):
            require(differential(deformed(x)) == deformed(differential(x)),
                    "chain relation")
        for z in (u, u ^ b):
            require(deformed(z) in (v, v ^ d), "representative")
            count += 1
    # A boundary may have much lower action than the surviving output.
    action = {u: 12, b: 8, v: 10, d: 1}
    require(action[u] - action[d] > action[u] - action[v], "wrong endpoint")
    print("Finite chain homotopy representative checks:", count, "PASS")
    print("Negative test: a low-action boundary output gives the wrong area bound")


if __name__ == "__main__":
    rotation_tests()
    return_tests()
    area_and_filter_tests()
    chain_tests()
    print("PASS finite examples only. No analytic moduli-space claim is machine checked.")
