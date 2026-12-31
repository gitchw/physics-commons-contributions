"""Finite checks for PC-15004. Standard library only. Run with python -B."""
from fractions import Fraction as F
from itertools import product


def require(test, name):
    if not test:
        raise AssertionError(name)


# Pairs a + c*sqrt(2) over Q. Projective infinity is represented by None.
def q(a, c=0):
    return F(a), F(c)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c + 2*b*d, a*d + b*c


def neg(x):
    return -x[0], -x[1]


def ratio(x, y):
    if y == q(0):
        require(x != q(0), "undefined projective pair")
        return None
    a, b = y
    t = a*a - 2*b*b
    return mul(x, (a/t, -b/t))


def step(b, z):
    if b == q(0):
        raise ValueError("degree drop")
    if z is None:
        return q(1)
    w = mul(z, z)
    return ratio(add(w, neg(b)), add(w, b))


def orbit(b, z, n):
    path = [z]
    for _ in range(n):
        path.append(step(b, path[-1]))
    return path


def derivative(b, z):
    den = add(mul(z, z), b)
    return ratio(mul(q(4), mul(b, z)), mul(den, den))


def check_family():
    b = q(-1, 1)
    a = neg(b)
    x = orbit(b, q(0), 6)
    y = orbit(b, None, 6)
    require(x == [q(0), q(-1), b, a, a, a, a], "zero itinerary")
    require(y == [None, q(1)] + x[2:], "infinity itinerary")
    require(set(x[1:] + y[1:]) == {q(1), q(-1), b, a}, "postcritical set")
    # Empty return and expanding lists do not make a common tail infinite.
    require(x[2:] == y[2:] and x[3] == x[4], "finite common tail")
    print("NEGATIVE unassigned is not a test for an infinite tail: base orbits merge and end fixed")
    require(derivative(b, a) == q(-2), "fixed multiplier")
    m = q(1)
    for z in x[3:6]:
        m = mul(m, derivative(b, z))
    require(m == q(-8), "third iterate multiplier")
    # Local degree at 0 from R(z)+1 = 2*z^2/(z^2+b), then two regular steps.
    coeff = mul(ratio(q(2), b), mul(derivative(b, q(-1)), derivative(b, b)))
    require(coeff == q(-8), "quadratic jet of the third iterate")
    print("PASS exact base orbit, merger at 2, 4 postcritical points, multipliers -2 and -8")
    print("PASS quadratic coefficient of third iterate at 0 as (1, sqrt(2)) coordinates:", coeff)
    # Sample extra fibers, including a pole at time two. This is a finite check only.
    for t in [q(-1), q(1), q(2), q(3, 2), b]:
        require(orbit(t, q(0), 2)[2] == orbit(t, None, 2)[2], "sample merger")
    require(orbit(q(-1), q(0), 2)[2] is None, "sphere pole")
    print("PASS merger on 5 exact fibers including a pole")
    wrong = orbit(q(1), q(0), 6)
    require(wrong[3] != wrong[6] and wrong[2] == q(0), "nonpersistent relation")
    print("NEGATIVE b=1 has the merger but fails the fixed landing and returns to 0")
    try:
        step(q(0), q(1))
    except ValueError:
        print("NEGATIVE b=0 is excluded by degree loss")
    else:
        raise AssertionError("degree loss accepted")


def check_counts():
    # Synthetic multiplicity lists, without asserting their realization by a rational map.
    tests = 0
    for s in range(1, 7):
        for orders in product(range(1, 4), repeat=s):
            D = sum(orders)
            if D % 2 or max(orders) > D // 2:
                continue
            for k in range(orders.count(1) + 1):
                for r in range(s - k + 1):
                    equalities = [(j, h) for j, m in enumerate(orders) for h in range(1, m)]
                    for j in range(k):
                        equalities.append(("return", j))
                    for j in range(k, s - r):
                        equalities.append(("landing", j))
                    for j in range(s - r + 1, s):
                        equalities.append(("tail", j))
                    require(len(equalities) == D - int(r > 0), "count before last landing")
                    if r:
                        equalities.append(("representative", s-r))
                    require(len(equalities) == D, "final count")
                    tests += 1
    print("PASS formal equation counts for", tests, "synthetic lists with choices of k and r")
    # In dimension 2 the scalar equation x*y = 0 has two curve branches.
    # Appending x^2 = 0 leaves the whole y-axis, despite having two equations.
    for y in range(-5, 6):
        x = 0
        require(x*y == x*x == 0, "redundant system")
    print("NEGATIVE (x*y, x^2) vanishes on x=0, so counting cannot certify isolation")
    # Unseparated phase neighborhoods allow a point to stay at label 1 forever.
    successors = {0: {1}, 1: {0, 1}}
    require(1 in successors[1], "phase ambiguity")
    print("NEGATIVE an extra edge 1->1 permits a phase itinerary avoiding 0")
    # The successor label is forced for disjoint compact cyclic phases.
    for n in range(1, 20):
        for j in range(n):
            visits = [(j+t) % n for t in range(3*n)]
            require(visits.count(0) == 3, "phase visits")
    print("PASS cyclic phase bookkeeping for lengths 1 to 19")


if __name__ == "__main__":
    check_family()
    check_counts()
    print("Scope: exact algebra and finite bookkeeping only. Expert review is required.")
