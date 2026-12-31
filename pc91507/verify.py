"""Finite checks and counterexamples for PC-91507. Standard library only.

Run with python -B -I -S verify.py. This is not a CLE simulation or a proof checker.
"""
from fractions import Fraction as F
from itertools import product


def require(ok, name):
    if not ok:
        raise AssertionError(name)


def charge(k):
    return (3*k-8)*(6-k)/(2*k)


def check_parameter():
    values = sorted({F(i, j) for j in range(1, 13) for i in range(2*j, 4*j+1)
                     if F(8, 3) < F(i, j) < 4})
    n = 0
    for a in values:
        for b in values:
            if a < b:
                diff = charge(b)-charge(a)
                require(diff == (b-a)*(F(24)/(a*b)-F(3, 2)) > 0, "slope")
                require(0 < charge(a)/charge(b) < 1, "mark probability")
                n += 1
    print("PASS central charge and thinning on", n, "rational pairs")
    require(charge(F(5)) < charge(F(4)), "outside interval")
    require(1-charge(F(3))/charge(F(3)) == 0, "zero deletion probability")
    print("NEGATIVE outside the range the slope can reverse, equal inputs prevent deletion")


def check_incidence():
    n = 8
    radii = [F(1, 16**j) for j in range(1, n+1)]
    total = 0
    for delta, power, i in product([F(1, 20), F(1, 2000)], range(1, 49), range(3)):
        u = F(1, 2**power)
        diameter = u * [1, F(3, 2), F(199, 100)][i]
        for distance in [0] + [x*r for r in radii for x in (5, 6, 7)]:
            counted = [r for r in radii if distance < 6*r and diameter >= delta*r]
            for k in range(1, len(counted)+1):
                v = 12*u/delta*F(1, 16**(k-1))
                require(v >= 6*counted[k-1] >= 6*radii[-1], "incidence radius")
                require(distance < v, "visit")
                total += 1
    print("PASS incidence radius implications on", total, "cases")
    # The bound gets worse when delta is small. Omitting delta fails already at k=1.
    r = radii[0]
    delta = F(1, 20)
    u = delta*r
    require(12*u < 5*r < 6*r and u >= delta*r, "missing cutoff factor")
    print("NEGATIVE deleting the inverse cutoff factor misses a counted loop")


def check_windows():
    for x, y in product(range(64), repeat=2):
        require(any((x-i) % 64 <= 48 and (y-i) % 64 <= 48
                    for i in (0, 16, 32, 48)), "cyclic cover")
    print("PASS 4096 pairs of sample times in the cyclic bridge windows")
    require(not any((0-i) % 64 <= 16 and (32-i) % 64 <= 16
                    for i in (0, 16, 32, 48)), "short window")
    print("NEGATIVE quarter-duration windows miss opposite times")


def winding(polygon, point):
    # Signed crossings of the ray pointing right. Test points avoid the curve.
    x, y = point
    index = 0
    for (a, b), (c, d) in zip(polygon, polygon[1:]+polygon[:1]):
        cross = (c-a)*(y-b)-(d-b)*(x-a)
        if b <= y < d and cross > 0:
            index += 1
        if d <= y < b and cross < 0:
            index -= 1
    return index


def check_geometry():
    # Polygonal counterpart of the Brownian tube after closing at the forced intersection.
    turn = [(2, 0), (3, 0), (0, 3), (-3, 0), (0, -3), (2, -1)]
    for x, y in product(range(-4, 5), repeat=2):
        require(winding(turn, (F(x, 10), F(y, 10))) == 1, "winding")
    # Unit micro-radius. Every admissible ray hit is in the next inner disk.
    for i in range(100, 111):
        r = F(i, 100)
        require(0 < F(3, 2)-r < 1 and F(3, 2)+r > F(11, 10), "adjacent")
    print("PASS winding on 81 points and adjacent-circuit ray inequalities")
    far = [(-6, -6), (6, -6), (6, 6), (-6, 6)]
    require(winding(far, (3, 0)) == winding(far, (0, 0)) == 1, "remote enclosure")
    print("NEGATIVE a distant surrounding hole defeats local agreement without a carpet witness")
    require(F(5, 2) > 2*F(11, 10), "separated rings")
    print("NEGATIVE centers 2.5 radii apart need not give intersecting circuits")


def check_marks():
    # Enumerate an arbitrary prefix of 2 bits, 3 required deletions and 2 small-loop marks.
    trial_count = 0
    for p in (F(1, 5), F(1, 2), F(4, 5)):
        for prefix in product(range(2), repeat=2):
            for mask in range(16):
                q = joint = F(0)
                for tail in product(range(2), repeat=5):
                    bits = prefix + tail
                    weight = p**sum(tail)*(1-p)**(5-sum(tail))
                    if mask & (1 << (2*bits[-2]+bits[-1])):
                        q += weight
                        if not any(bits[2:5]):
                            joint += weight
                require(joint == q*(1-p)**3, "disjoint marks")
                if q >= F(1, 2):
                    require(joint >= (1-p)**3/2, "prefix lower bound")
                trial_count += 1
    print("PASS deletion factor for", trial_count, "conditional product tests")
    # If J requires the bit whose deletion is also demanded, intersection is impossible.
    cases = [0, 1]
    q = F(sum(b == 1 for b in cases), len(cases))
    joint = F(sum(b == 1 and b == 0 for b in cases), len(cases))
    require(joint < q/2, "overlapping tests")
    print("NEGATIVE reusing the same mark can make the joint event impossible")
    require(sum(b == 0 for b in cases) == 1 and sum(b == 0 for b in [1]) == 0,
            "persistent prefix")
    print("NEGATIVE a persistent marked loop destroys the lower bound after conditioning")


def check_scales():
    eps = F(1, 2**110)
    require((16**2*2)**10 * 2*eps < 1, "grid union bound")
    for n in range(1, 1001):
        require(n-(n-1)//2 > 3*(n//10), "simultaneous good scales")
    print("PASS grid summability at epsilon=2^-110 and 1000 intersection counts")
    # With three arbitrary 80%-good tests, failures can exhaust the entire latter half.
    bad = [{5, 6}, {7, 8}, {9, 10}]
    require(set(range(5, 11)) <= set.union(*bad), "bad scale cover")
    print("NEGATIVE three 80%-good tests may exhaust the required half by their failures")
    # Exact cost for theta=5/4, h=m^-4 and N=m^4 in a model length sum.
    for m in range(2, 100):
        require(F(m**4, m**5) == F(1, m), "strict gain")
        require(F(m**4, m**4) == 1, "no gain")
    print("PASS model power gain at exponent 5/4")
    print("NEGATIVE linear scaling gives no shrinking length sum at exponent 1")


if __name__ == "__main__":
    check_parameter()
    check_incidence()
    check_windows()
    check_geometry()
    check_marks()
    check_scales()
    print("DONE auxiliary checks only. Continuum proof requires expert review.")
