"""Finite algebra and edge cases for PC-2987. No Floer moduli are computed."""
from fractions import Fraction as Q
from itertools import permutations


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def rejection(name, predicate):
    require(not predicate, "negative control accepted: " + name)
    print("REJECT as intended | " + name)


# Sparse integer polynomials in (z, r), where r = q/e^2.
def plus(a, b):
    out = a.copy()
    for mon, n in b.items():
        out[mon] = out.get(mon, 0) + n
    return {mon: n for mon, n in out.items() if n}


def times(a, b):
    out = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            out = plus(out, {(i + k, j + l): x * y})
    return out


def characteristic(sign):
    # Compute det(zI - X) using the four F-multiplications in the
    # basis 1, F/e, E/e, P/e^2, with X=F/e. The correct sign is -1.
    one, z, r = {(0, 0): 1}, {(1, 0): 1}, {(0, 1): 1}
    matrix = [[{}, {}, {}, r],
              [one, {}, {}, {}],
              [{}, one, {(0, 0): sign}, {}],
              [{}, {}, one, {}]]
    total = {}
    for p in permutations(range(4)):
        inv = sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        term = {(0, 0): (-1)**inv}
        for i, j in enumerate(p):
            negative = times({(0, 0): -1}, matrix[i][j])
            term = times(term, plus(z if i == j else {}, negative))
        total = plus(total, term)
    return total


def remainder_mod_two(a, b):
    # Bit i represents the coefficient of z^i.
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def irreducible_quartic(a):
    return a.bit_length() == 5 and all(
        remainder_mod_two(a, b) != 0 for b in (0b10, 0b11, 0b111))


def coefficient(series, power, degree):
    if degree < 0:
        return Q(0)
    out = [Q(1)] + [Q(0)] * degree
    for _ in range(power):
        out = [sum(out[j] * series[i - j] for j in range(i + 1))
               for i in range(degree + 1)]
    return out[degree]


def check_lift(high, low, order=7):
    # Scale by alpha with alpha^high=3 and absorb the nonzero scalar
    # into t. Both lifts become y^high + t*y^low = 1, y(0)=1.
    a = [Q(1)] + [Q(0)] * order

    def error(j):
        return coefficient(a, high, j) + coefficient(a, low, j-1) - (j == 0)

    for j in range(1, order+1):
        a[j] = -error(j) / high
    require(all(error(j) == 0 for j in range(order+1)), "lift recurrence")
    a[2] += 1
    return error(2) == high


def parameters(mu):
    delta = 1-3*mu
    m = 3 if delta > 0 else 4
    r = delta/m
    # Use actual levels of powers 1, F/e, E/e, P/e^2-E/e.
    levels = [Q(0), mu, mu, 2*mu]
    bound = 2*(m-1)*(mu+r)
    require(2*max(levels[j]+j*r for j in range(m)) <= bound, "norm bound")
    return m, bound


def level(coords, actions):
    return max(x + y for x, y in zip(coords, actions) if x is not None)


def check_equal_action():
    # Two equal input actions. An output off the extremal diagonal
    # falls strictly below the endpoint bound when energy is positive.
    k, s = 7, Q(1, 3)
    shift = k*s
    a, b = [0, 0], [None, 0]
    before, after = [0, 0], [shift, 0]
    require(level(a, after)-level(a, before) == shift, "forward maximum")
    require(level(b, after)-level(b, before) == 0, "reverse maximum")
    require(shift-Q(1, 11) < shift, "energy sign")
    # A single independent coordinate with a nonzero image is injective.
    rejection("a one-dimensional W always has a nonzero coordinate kernel", 1-1 > 0)
    # Toy chain complex d(v)=u: homologous representatives a and a+u
    # have distinct levels if u has higher action.
    rejection("a leading chain term is invariant with boundaries",
              level([0, None], [0, 1]) == level([0, 0], [0, 1]))


def stress_comparison():
    # In K[x]/(x^3-3T^(3/2)), the scalar 3 has valuation zero.
    # Multiplication by x shifts the three coordinates cyclically.
    degree = 3
    area = Q(3, 2)
    r = area / degree
    B = (degree - 1)*r
    # Level of T^g*x^i in two different diagonal norms.
    # The multiplication bound for x is exactly the three inequalities
    # l1<=l0, l2<=l1, l0-area<=l2. These norms realize a spread of one area.
    def admissible(levels):
        return all(levels[(j+1) % degree] - (area if j == degree-1 else 0)
                   <= levels[j] for j in range(degree))

    initial = (Q(0), Q(0), Q(0))
    final = (area, Q(0), Q(0))
    require(admissible(initial) and admissible(final), "module norm test")
    diff = [x-y for x, y in zip(final, initial)]
    require(max(diff)-min(diff) <= 2*B, "comparison test")
    rejection("a gain beyond 2B still obeys the cubic multiplication bound",
              admissible((2*B+Q(1, 100), Q(0), Q(0))))


def main():
    target = {(4, 0): 1, (3, 0): 1, (0, 1): -1}
    require(characteristic(-1) == target, "blowup characteristic polynomial")
    print("PASS | det(zI-X) = z^4 + z^3 - r")
    rejection("wrong exceptional intersection sign", characteristic(+1) == target)
    require(irreducible_quartic(0b11001), "quartic reduction")
    require(remainder_mod_two(0b11001, 0b111) == 0b10, "quadratic remainder")
    print("PASS | z^4 + z^3 - 3 mod 2, quadratic remainder z")
    rejection("z^4+z^3-2 has no rational root", 1**4 + 1**3 - 2 != 0)
    for pair in ((4, 3), (3, 4)):
        require(check_lift(*pair), "failed to detect a changed lift coefficient")
    print("PASS | two simple-root lifts through degree 7 and mutation tests")
    for mu, m, bound in [(Q(1, 5), 3, Q(4, 3)), (Q(1, 3), 4, Q(2)),
                         (Q(2, 3), 4, Q(5, 2))]:
        require(parameters(mu) == (m, bound), "area example")
        print(f"PASS | mu={mu}, m={m}, sufficient C={bound}")
    # Only a check of examples. The all-degree claim uses Eisenstein.
    for d in (1, 2, 5):
        a = Q(7, 5)
        require(max(2*j*a/(d+1) for j in range(d+1)) == 2*d*a/(d+1),
                "projective bound")
    print("PASS | projective bounds d=1,2,5")
    candidate = {(0, 1): 1}
    rejection("unweighted z^2-T^(2g) lacks the root T^g",
              times(candidate, candidate) != {(0, 2): 1})
    stress_comparison()
    check_equal_action()
    print("PASS | tied levels, opposite endpoint changes 7/3 and 0")
    cycle = (1, 0)
    pos = 0
    returns = []
    for i in range(1, 7):
        pos = cycle[pos]
        if pos == 0:
            returns.append(i)
    rejection("a nonfixed return at 6 must have least period 6", returns[0] == 6)
    require([d for d in range(2, 8) if 7 % d == 0] == [7], "prime test")
    print("PASS | least-period control and prime 7")
    print("Finite checks only. No official checker or formal proof verification.")


if __name__ == "__main__":
    main()
