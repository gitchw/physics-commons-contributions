"""Exact local checks for PC-91619. Run with python -B check.py."""
from fractions import Fraction as F


def require(ok, description):
    if not ok:
        raise AssertionError(description)


def reject(action, expected):
    try:
        action()
    except AssertionError as exc:
        require(str(exc).startswith(expected), str(exc))
        print("PASS negative |", exc)
    else:
        raise AssertionError("negative case escaped detection")


# Each entry is (z, A). A is the weight times the entrance numerator
# sqrt(M*z/(M-z)) in (2). Thus the exit numerator is A*(M-z)/z.
def exit_num(M, knots, t):
    return sum((F(A * (M - z), z) for z, A in knots if t < z), F(0))


def mass(M, knots):
    return sum(A * C * (F(1, max(z, w)) - F(1, M))
               for z, A in knots for w, C in knots)


def entrance(M, knots, i):
    return sum((A * C * (F(1, max(z, w)) - F(1, i + 1))
                for z, A in knots for w, C in knots if max(z, w) <= i), F(0))


def exit_prefix(M, knots, i):
    return sum(F(A * C * (M - z) * (M - w), z * w)
               * (F(1, M - min(i, z, w)) - F(1, M))
               for z, A in knots for w, C in knots)


def triangle(m, knots, offset=1):
    # Strip denominators sqrt(g*(g+1)) from H and sqrt((g-1)*g)
    # from V. Invert each cell starting only with the exit edge.
    M = m + 1
    row = [exit_num(M, knots, t) for t in range(m)]
    G = [v*v / ((m-t)*(M-t)) for t, v in enumerate(row)]
    H2 = [None] * m
    for a in reversed(range(m)):
        next_row = [None] * (a+1)
        y = F(0)
        for t in reversed(range(a+1)):
            g = a - t + 1
            z = row[t]
            h = ((g+1)*y + z) / g
            v = ((g-1)*z - y) / g
            require(t != a or v == 0, "illegal mark at tie")
            next_row[t] = v
            y = h
        H2[a] = y*y / ((a+1)*(a+2))
        row = next_row
    require(sum(G) == sum(H2) == mass(M, knots), "total mass")
    for i in range(m+1):
        require(sum(G[:i]) == exit_prefix(M, knots, i), "exit cut")
        require(sum(H2[:i]) == entrance(M, knots, i+offset-1),
                f"entrance offset {offset} fails at cut {i}")


def example(scale, atoms, factor):
    M = factor * scale
    knots = [(scale * 4**j, 2**j) for j in range(atoms)]
    m = M - 1
    total = mass(M, knots)
    require(m >= 1000 and 3*(knots[-1][0]-1) <= 2*m, "support")
    # Between knots the numerator is constant, and G increases.
    for t in [0] + [z for z, _ in knots[:-1]]:
        val = exit_num(M, knots, t)**2 / ((m-t)*(M-t)*total)
        require(val >= F(1, m), "exit floor")
    return M, knots, total


def join(ratio, atoms, factor=1 << 20):
    M, old, old_total = example(128*ratio, atoms, factor)
    N, new, new_total = example(128, atoms, factor)
    ell = old[-1][0]
    require(2*(M-1) >= 3*(N-1) and ell <= N-1, "separation")
    lower = (1-F(24, M-1)) / old_total
    correction = F(1, 10*(N-1))
    # Sum the old exit squares directly. Fully occupied prefixes
    # i >= ell are automatically feasible by normalization.
    prefix = F(0)
    smallest = None
    for i in range(1, ell):
        if i == 1 or any(i == z+1 for z, _ in old):
            num2 = exit_num(M, old, i-1)**2
        prefix += num2 / ((M-i)*(M-i+1))
        incoming = entrance(N, new, i) / new_total
        require(prefix / old_total >= incoming,
                f"ideal ratio {ratio}, atoms {atoms} fails at cut {i}")
        slack = lower*prefix - incoming - correction
        require(slack > 0, f"physical sufficient bound at cut {i}")
        if smallest is None or (slack, i) < smallest:
            smallest = (slack, i)
    print(f"PASS join | ratio {ratio}, atoms {atoms}, {ell-1} cuts,"
          f" minimum certified slack {smallest[0]} at cut {smallest[1]}")


def scalar_samples():
    # Independently upper-bound the exponential integral in (6).
    # The series after k=64 is bounded by twice the first omitted
    # absolute term, since |2*a*s| <= 4. Here 54 < e^4 < 55.
    count = 0
    for n in (4, 32, 10**6):
        delta = F(1, n*n)
        s = 4-delta
        slopes = {F(j, 32) for j in range(-16, 17)} | {F(1, n), F(-1, n)}
        for a in slopes:
            term = s
            total = F(0)
            for k in range(65):
                total += term
                term *= 2*a*s/(k+2)
            upper = (F(1, 2)-a)**2 * (total+2*abs(term))
            # e^4 > 54, so 1/(16*54) is stronger than c0.
            require(1-upper >= (a*a+delta)/(16*54), "scalar sample")
            count += 1
    require(96*55*F(1, 10**8) < F(1, 32*55), "slope error")
    print(f"PASS scalar samples | {count} rational integral bounds")


def midpoint_obstruction():
    # At the midpoint of the linear ramp, c = 4-8/B is too fast.
    # Use 1-u <= exp(-u) <= 1-u+u^2/2. Integrating the nonnegative
    # quadratic upper bound to infinity costs 96/B^2 in the amplitude.
    # The remaining true tail is at most 2 exp(-B/4) <= 12288/B^4.
    for B in (256, 512, 2048, 8192, 32768):
        c = 4-F(8, B)
        lhs_lower = c-c**3/(3*B)
        rhs_upper = (2-F(8, B)+F(96, B**2)+F(12288, B**4))**2
        require(lhs_lower > rhs_upper, "missed linear-ramp obstruction")
    print("PASS negative | linear ramp at shift 4-8/B fails in five midpoint tests")


def cutoff_bounds():
    # Direct integer inversion of j -> D*j/(D-j).
    seen = 0
    for m in (1000, 1001, 2000, 4095, 32768):
        D = m+1
        for s in (2, 9, m//16, m//4, m):
            for R in (2, 4, 16, 32, 64, 1024):
                ell = D*R*s // (D+R*s)
                if 3*(ell-1) <= 2*m:
                    require(ell >= s//2 and 4*(ell+1) <= 3*D, "exit range")
                    require(R*s < 3*D, "support restriction")
                    seen += 1
    require(seen > 0, "no eligible cutoffs")
    print(f"PASS cutoff bounds | {seen} admissible integer examples")


def compensation():
    # Recompute mark shares from Weyl dimension ratios on rows,
    # independently of the column-product update used by the sweeps.
    d = 17
    cols = [17, 17, 13, 8, 4, 2, 0]

    def share(heights, mark):
        rows = [sum(c > i for c in heights) for i in range(d)]
        i = heights[mark]
        result = F(1, d)
        for j in range(d):
            if j != i:
                gap = rows[i] - rows[j] + j - i
                result *= F(gap+1, gap)
        return result

    require(sum(share(cols, i) for i in range(2, 7)) == 1, "mark law")
    for active in (4, 5):
        after = cols.copy()
        after[active] += 1
        for frozen in (2, 3):
            g = active - frozen + cols[frozen] - cols[active]
            old = share(cols, frozen)
            new = share(after, frozen)
            require(old == (1-F(1, g*g))*new and new-old == new/(g*g),
                    "compensated rotation")
    print("PASS compensation | four Weyl dimension-ratio updates")


def phase_test(drop_phase=False):
    # Exact Gaussian integer entries. U interchanges the basis with
    # a nontrivial phase. On its defining representation W = 1.
    U = ((0, 1j), (1, 0))
    det = -1j
    J = ((0, -1), (1, 0))

    def mul(A, B):
        return tuple(tuple(sum(a*b for a, b in zip(row, col))
                           for col in zip(*B)) for row in A)

    def transpose(A):
        return tuple(zip(*A))

    E = mul(mul(J, U), transpose(J))
    # (I tensor E) vec(U) = vec(U E^T).
    target = 1 if drop_phase else det
    require(mul(U, transpose(E)) == ((target, 0), (0, target)),
            "discarding the determinant phase fails")


if __name__ == "__main__":
    tests = 0
    for m in range(2, 23):
        for z in range(1, m+1):
            triangle(m, [(z, 1)])
            tests += 1
        triangle(m, [(z, z*z+1) for z in range(1, m+1)])
        tests += 1
    print(f"PASS triangular inversion | {tests} arrays, all entrance and exit cuts")
    reject(lambda: triangle(9, [(3, 1), (7, 2)], 0), "entrance offset 0")
    join(12, 3)
    reject(lambda: join(12, 1), "ideal ratio 12, atoms 1")
    reject(lambda: join(16, 3), "ideal ratio 16, atoms 3")
    reject(lambda: join(12, 3, 4096), "physical sufficient bound at cut 11983")
    scalar_samples()
    midpoint_obstruction()
    cutoff_bounds()
    compensation()
    phase_test()
    print("PASS complement | defining representation, determinant -i")
    reject(lambda: phase_test(True), "discarding the determinant")
    print("PASS | local checks only, no official checker")
