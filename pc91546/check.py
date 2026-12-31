"""Exact auxiliary checks for PC-91546. Run with Python 3.9+ and -B.

The rational matrix examples check algebra only. No random operator theorem
or asymptotic conclusion is verified by finite examples.
"""
from fractions import Fraction as Q
from math import factorial


def test(condition, message):
    if not condition:
        raise AssertionError(message)


def check_segments():
    # For n nodes in a half-measure set, the majorant of the sum
    # of absolute cardinal coefficients has the closed form below.
    for m in range(1, 121):
        bound = sum(Q((6*m)**m, factorial(i)*factorial(m-i))
                    for i in range(m+1))
        test(bound == Q((12*m)**m, factorial(m)), "node sum")
        test(bound <= 128**m, "coefficient budget")
    test(Q(3, 13) < Q(1, 4), "remainder ratio")
    test(-64 + 7*8 < -3 and 3 - 2*8 < -3, "both powers must be small")
    test(-56 + 7*8 >= -3, "negative control: insufficient smallness")
    # Without pole exclusion, a scalar resolvent with a near pole
    # can be large at 0 and arbitrarily small on the imaginary segment.
    # f(w)=d/(d-w), d=L^-65, f(0)=1 and sup_{1<=t<=2}|f(it)| <= d.
    L = 4
    d = Q(1, L**65)
    test(d/d == 1 and d < Q(1, L**64) and d < 16, "near pole obstruction")
    print("PASS  interpolation bounds for 120 node counts and power budgets")
    print("PASS  negative controls: weaker node estimate and pole inside disk")


def check_layers():
    k, eps = 272, Q(1, 4)
    step = Q(1, 3*k)
    for j in range(k):
        a = Q(1, 3) + j*step
        radii = [a + i*step/6 for i in (0, 1, 2, 4, 5, 6)]
        test(all(u < v for u, v in zip(radii, radii[1:])), "annulus order")
        test(radii[-1] <= Q(2, 3), "interior support")
    test(3-k*eps < -64, "layer loss")
    test(3-268*eps == -64, "negative control: equality is insufficient")
    print("PASS  272 nested layers, strict power margin and equality control")


def solve(matrix, rhs):
    rows = [list(map(Q, row)) + [Q(v)] for row, v in zip(matrix, rhs)]
    for j, row in enumerate(rows):
        pivot = row[j]
        test(pivot != 0, "pivot")
        rows[j] = [v/pivot for v in row]
        for i in range(len(rows)):
            if i != j:
                c = rows[i][j]
                rows[i] = [u-c*v for u, v in zip(rows[i], rows[j])]
    return [row[-1] for row in rows]


def multiply(a, x):
    return [sum(u*v for u, v in zip(row, x)) for row in a]


def cutoff_identity(mismatch=False):
    # Algebraic test for two different finite matrices with a common
    # interior. The smaller box has periodic wrap-around entries.
    n, m = 15, 11
    big = [[(5 + i % 3 if i == j else -int(abs(i-j) == 1))
            for j in range(n)] for i in range(n)]
    small = [row[2:-2] for row in big[2:-2]]
    small[0][-1] = small[-1][0] = -1
    small[0][0] += 7
    if mismatch:
        small[m//2][m//2] += 1
    f = [int(i == n//2) for i in range(n)]
    phi = [0, 0, 0, 0, Q(1, 2), 1, 1, 1, 1, 1, Q(1, 2), 0, 0, 0, 0]
    psi = solve(big, f)
    cut = [p*v for p, v in zip(phi, psi)]
    comm = [v-p*u for v, p, u in zip(multiply(big, cut), phi, f)]
    source = solve(small, f[2:-2])
    error = solve(small, comm[2:-2])
    test(source[0] != 0 and error[0] != 0, "nontrivial belt signal")
    return [a+b for a, b in zip(source, error)] == cut[2:-2]


def check_spatial():
    test(cutoff_identity(), "compatible resolvent identity")
    test(not cutoff_identity(True), "interior mismatch must fail")
    print("PASS  exact test of cutoff identity with different boundaries")
    print("PASS  negative control: changing interior potential breaks identity")
    # Test the weight insertion used in (13)-(14) in a simple model
    # with each local cell weight bounded by its centered weighted mass.
    checked = 0
    for i in range(1, 11):
        for j in range(1, 12-i):
            m = [Q(i, 12), Q(j, 12), Q(12-i-j, 12)]
            b = [sum(v/(1+(x-y)**2)**2 for x, v in enumerate(m))
                 for y in range(3)]
            W2 = [v/u for v, u in zip(m, b)]
            for x in range(3):
                for y in range(3):
                    left8 = m[y]**8 * m[x] * m[0]
                    right8 = b[y]**8 * W2[x] * W2[y]**2 * W2[0]
                    test(left8 <= right8, "weighted insertion")
                    checked += 1
    print("PASS  weighted eigenfunction inequality on", checked, "rational cases")


def check_powers():
    # Compute the two power budgets from their separate factors.
    cases = 0
    for q in (Q(3, 4), Q(9, 10), Q(24, 25), Q(999, 1000)):
        h = -2/q  # exponent of L in h
        test(q*h + 2 == 0 and -h < 3, "Wegner scale")
        for eps in (Q(1, 4), Q(1, 8), Q(1, 100)):
            annulus = 2*(1-eps) - 2
            for p in (5, 8, 10, 12, 50, 1000):
                vertical = (p + annulus + 2*h)*q/(2*p)
                horizontal = ((p + annulus + h)*q/2 - 1)/p
                target = q/2 - q*eps/p - Q(2, p)
                test(vertical == horizontal == target, "power accounting")
                test(target < Q(1, 2)-Q(2, p), "strict exponent")
                test(horizontal + Q(1, p) != target, "lost integration factor")
                if (q, eps, p) == (Q(24, 25), Q(1, 4), 10):
                    test(target == Q(32, 125) > Q(1, 4), "example")
                cases += 1
    test(Q(1, 2)-Q(2, 4) == 0, "no positive endpoint at p=4")
    test(Q(1, 2)-Q(2, 10) == Q(3, 10), "limiting order ten")
    print("PASS  independent vertical and horizontal budgets on", cases, "cases")
    print("PASS  p=10, q=24/25, epsilon=1/4 gives 32/125 > 1/4")
    print("PASS  negative controls: omitted spectral width and p=4 endpoint")


def check_cover_and_time():
    # Right intervals at points spaced by MORE than 1/T are disjoint.
    # Their two-sided enlargements must cover the original finite set.
    count = 0
    for exponent in range(1, 9):
        T = 2**exponent
        points = sorted({Q(i*i, 127**2) for i in range(128)})
        chosen = []
        for x in points:
            if not chosen or x - chosen[-1] > Q(1, T):
                chosen.append(x)
        test(all(a+Q(1, T) < b for a, b in zip(chosen, chosen[1:])), "disjoint")
        test(all(any(abs(x-y) <= Q(1, T) for y in chosen) for x in points),
             "cover missed point")
        # For a single spectral atom the time moment of order zero is one.
        # On the frequency side the integral is pi/eta before 1/(2*pi*T).
        test(1/(2*T*Q(1, 2*T)) == 1, "time convention")
        test(1/(2*T*Q(1, T)) != 1, "negative control: doubled damping")
        count += 1
    # Shrinking closed intervals still have interior at every finite scale.
    test(all(Q(1, B) - Q(-1, B) > 0 for B in (10, 1000, 10**9)),
         "shrinking sets need not be singletons")
    print("PASS  disjoint packing and covering on", count, "finite grids")
    print("PASS  scalar time normalization, doubled damping and interval controls")


def check_orientation():
    # A Hermitian triangle with flux. Cofactors suffice, since transposition
    # leaves the determinant unchanged. All entries are small Gaussian integers.
    h = [[0, 1, 1j], [1, 0, 1], [-1j, 1, 0]]
    def adjugate(matrix, z):
        a = [[v-z*(i == j) for j, v in enumerate(row)]
             for i, row in enumerate(matrix)]

        def cofactor(i, j):
            r, s = [k for k in range(3) if k != i]
            t, u = [k for k in range(3) if k != j]
            return (-1)**(i+j)*(a[r][t]*a[s][u]-a[r][u]*a[s][t])

        det = sum(a[0][j]*cofactor(0, j) for j in range(3))
        test(det != 0, "invertible spectral parameter")
        return det, [[cofactor(j, i) for j in range(3)] for i in range(3)]

    reverse = [[v.conjugate() for v in row] for row in h]
    for z in (4, 1j):
        det, a = adjugate(h, z)
        det_rev, b = adjugate(reverse, z)
        test(det == det_rev, "same characteristic polynomial")
        test(all(b[i][j] == a[j][i] for i in range(3) for j in range(3)),
             "exchange endpoints at fixed z")
        if z == 4:
            test(b[0][1] == a[0][1].conjugate(), "real energy")
        else:
            test(b[0][1] == 0 and a[0][1] != 0, "oriented-block countertest")
    print("PASS  field reversal swaps endpoints, same directed block can fail")


if __name__ == "__main__":
    check_segments()
    check_layers()
    check_spatial()
    check_powers()
    check_cover_and_time()
    check_orientation()
    print("Auxiliary arithmetic and algebra only. Expert review required.")
