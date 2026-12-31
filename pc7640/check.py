"""Exact finite checks supporting proof.md. Uses only the Python standard library."""

from fractions import Fraction as Q
from itertools import product
from math import factorial, prod


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def coordinates(pairs):
    """Sign and square of each normalized coordinate from the two products."""
    d = len(pairs)
    sc = [(0, 1), *pairs, (1, 0)]
    result = []
    for j in range(1, d + 2):
        m = sc[j - 1][1] * sc[j][0]
        z = Q(m * m, factorial(j - 1) * factorial(d + 1 - j))
        z *= prod(j - l - sc[l][0] ** 2 for l in range(1, j - 1))
        z *= prod(l + sc[l][0] ** 2 - j for l in range(j + 1, d + 1))
        result.append(((m > 0) - (m < 0), z))
    return result


def flip(v, j):
    return [(-sign if i == j else sign, q) for i, (sign, q) in enumerate(v)]


def check_coordinates():
    tests = 0
    for d in range(1, 10):
        pairs = []
        for i in range(d):
            t = Q((-1) ** i * (i + 1), 2 * d + 3)
            pairs.append((2 * t / (1 + t*t), (-1)**(i // 2) * (1 - t*t) / (1 + t*t)))
        x = coordinates(pairs)
        require(sum(z for _, z in x) == 1, "sphere normalization")
        # Independently compare with the signed interpolation product in BGR (A.7).
        for j, (_, z) in enumerate(x, 1):
            a = prod(j - i - s*s for i, (s, c) in enumerate(pairs, 1))
            b = prod(j - i for i in range(1, d + 2) if j != i)
            require(z == a / b, "interpolation")
        for i, (s, c) in enumerate(pairs):
            for pair, j in [((-s, c), i), ((s, -c), i + 1)]:
                modified = pairs.copy()
                modified[i] = pair
                require(coordinates(modified) == flip(x, j), "single sign")
                tests += 1
        rev = [(c, s) for s, c in pairs[::-1]]
        require(coordinates(rev) == x[::-1], "normalized reversal")
        if d > 1:
            half = coordinates([(-s, -c) for s, c in pairs])
            require(half != [(-a, q) for a, q in x], "naive antipodal lift")
        if d > 1:
            # One branch center in a block, with s_1 = 1 and s_2 = 0.
            special = [(1, 0), (0, 1), *pairs[2:]]
            require(coordinates([(c, s) for s, c in special[::-1]]) ==
                    coordinates(special)[::-1], "branch center")
    print("A.6/A.7 and reversal in dimensions 1..9, individual sign tests:", tests)
    print("Negative: simultaneous half-turns fail the antipodal test in 2..9")


def check_edges():
    # Coordinates in units of pi/2. A center is odd in one slot and even in the next.
    centers = {(i, j) for i in (1, 3) for j in (0, 2)}
    require({((1-j) % 4, (1-i) % 4) for i, j in centers} == centers, "center image")
    require({(j, i) for i, j in centers}.isdisjoint(centers), "plain reversal")
    good = bad = 0
    for n in range(2, 10):
        for cuts in product((0, 1), repeat=n-1):
            endpoints = [0] + [i for i, b in enumerate(cuts, 1) if b] + [n]
            dims = [b-a for a, b in zip(endpoints, endpoints[1:])]
            types = [1 if b else 2 for b in cuts]
            ok = all(types[i] == types[n-2-i] for i in range(n-1))
            require(ok == (dims == dims[::-1]), "palindrome test")
            good += ok
            bad += not ok
    print("Edge types in dimensions 2..9, preserved / rejected:", good, bad)
    print("Negative: reversing without the angular shift misses every center")


def compose(a, b):
    """Row encoding: i-th output is sign(a[i]) times input abs(a[i])-1."""
    return tuple((1 if j > 0 else -1) * b[abs(j)-1] for j in a)


def fixed_sphere(a):
    """A signed permutation has a unit fixed vector iff some cycle is positive."""
    done = set()
    for j in range(len(a)):
        if j in done:
            continue
        sign = 1
        while j not in done:
            done.add(j)
            sign *= 1 if a[j] > 0 else -1
            j = abs(a[j]) - 1
        if sign == 1:
            return True
    return False


def check_spherical():
    passed = failed = 0
    for d in range(2, 11):
        ident = tuple(range(1, d+2))
        anti = tuple(-i for i in ident)
        for signs in product((1, -1), repeat=d+1):
            a = tuple(i*s for i, s in zip(ident[::-1], signs))
            square = compose(a, a)
            cube = compose(a, square)
            require(compose(a, cube) == ident, "fourth power")
            free = all(not fixed_sphere(u) for u in (a, square, cube) if u != ident)
            require(free == (square == anti), "lens criterion")
            passed += free
            failed += not free
    print("Single-sphere signed reversals in dimensions 2..10, free / rejected:", passed, failed)
    # A signed reversal can have order four but have a positive cycle.
    a = (-4, 3, 2, 1)
    require(compose(a, a) != (1, 2, 3, 4) and fixed_sphere(a), "order alone")
    print("Negative: order four alone does not imply freeness")


def check_group():
    # E has three binary coordinates. alpha swaps the first two, w is the last.
    # Factor rows use the reversed basis on each mate as in the proof.
    ident = tuple(range(1, 7))
    def e_map(bits):
        a, b, c = bits
        return tuple(i*(-1)**bit for i, bit in enumerate((a, b, c, b, a, c), 1))
    E = {e_map(bits) for bits in product((0, 1), repeat=3)}
    for twist in (True, False):
        t = (4, 5, -6 if twist else 6, 1, 2, 3)
        group = E | {compose(e, t) for e in E}
        require(len(group) == 16, "faithful order")
        require(all(compose(a, b) in group for a, b in product(group, repeat=2)), "closure")
        require(any(compose(t, e) != compose(e, t) for e in E), "nonabelian")
        # A product of unit spheres has a fixed tuple iff EVERY factor cycle
        # has positive sign. Test via the cycles of the unsigned permutation.
        def fixed_tuple(a):
            return all(a[i] > 0 if abs(a[i]) == i+1 else
                       a[i] * a[abs(a[i])-1] > 0 for i in range(6))
        bad = sum(fixed_tuple(a) for a in group if a != ident)
        require((bad == 0) == twist, "outside involutions")
        print("Order-16 action, twist =", twist, "nonidentity elements fixing points:", bad)


def check_flat():
    n = 5
    def translation(s):
        return tuple((s[i] + s[i-1]) % 2 for i in range(n))

    rows = set()
    for s in product((0, 1), repeat=n):
        if sum(s) % 2:
            continue
        half = translation(s)
        rows.add(s + half)
        if any(s):
            require(any(not s[i] and half[i] for i in range(n)), "fixed torus point")
    require(len(rows) == 16, "holonomy order")
    require(all(tuple(i ^ j for i, j in zip(a, b)) in rows for a, b in product(rows, repeat=2)),
            "affine closure")
    require(all(any(s[i] for s in rows) for i in range(n)), "invariant covector")
    require(not any(translation((1,) * n)), "all-ones translation")
    print("Five-torus: 16 elements, all 15 nonidentity maps free, no invariant covector")
    print("Negative: including the all-ones odd word would give inversion fixing zero")


def check_skew():
    # An affine action with a nonsplit integral involution and an origin shift.
    def A(x):
        return (x[0]+x[1], -x[1], x[2])
    def T(x):
        return (2*x[0]+x[1], x[1], x[2])
    def D(x):
        return (x[0], -x[1], x[2])
    def add(x, y):
        return tuple(a+b for a, b in zip(x, y))
    def scale(a, x):
        return tuple(a*b for b in x)
    def H(x):
        return scale(2, T(x))
    def integral(x):
        return all(a % 1 == 0 for a in x)
    b = (Q(1, 7), Q(-2, 7), Q(1, 2))
    c = scale(Q(1, 2), b)
    u = add(b, add(A(c), scale(-1, c)))
    require(add(b, A(b)) == (0, 0, 1) and b[2] == Q(1, 2), "free involution")
    for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        require(H(A(e)) == D(H(e)), "intertwining")
    require(integral(H(u)) and not integral(H(b)) and not integral(T(u)), "shift and scale")
    # Sheet labels for H: H^-1 z mod 1. Traverse the lattice generators.
    def label(z):
        i, j, k = z
        return (Q(i-j, 4) % 1, Q(j, 2) % 1, Q(k, 2) % 1)
    sheets = {label((0, 0, 0))}
    steps = [label(e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    while True:
        new = {tuple(t % 1 for t in add(a, b)) for a in sheets for b in steps}
        if new <= sheets:
            break
        sheets |= new
    require(len(sheets) == 16, "sheet transitivity")
    print("Skew lattice: all 16 sheets reached by generator loops")
    print("Negative: omitting either recentering or scaling fails equivariance")


if __name__ == "__main__":
    check_coordinates()
    check_edges()
    check_spherical()
    check_group()
    check_flat()
    check_skew()
    print("PASS: exact finite checks only. Dynamics require the written proof.")
