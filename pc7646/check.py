"""Finite checks for PC-7646. Python 3.9+, standard library, no file I/O."""
from itertools import product, permutations
from math import comb, gcd, factorial
from fractions import Fraction as F


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def member(coeffs, a, b):
    # In the affine chart, a degree-m form lies in <x^a-1, x^b-1>
    # exactly when its support is contained in {0,a,b} and it vanishes at 1.
    return sum(coeffs) == 0 and all(
        not v or j in (0, a, b) for j, v in enumerate(coeffs)
    )


def times_linear(poly, pair):
    constant, slope = pair
    out = [0] * (len(poly) + 1)
    for i, c in enumerate(poly):
        out[i] += c * constant
        out[i + 1] += c * slope
    return out


def stable(m, a, b, q):
    # Homogenize before substitution so that base points at infinity count.
    # J(x) = ((q-1)x+2-q)/(qx+1-q). Keep a common integer scale.
    n, d = q.numerator, q.denominator
    top, bottom = (2*d - n, n - d), (d - n, n)
    require(top[1]*bottom[0] - top[0]*bottom[1] == -d*d, "singular substitution")
    powers = [[1]]
    for _ in range(m):
        powers.append(times_linear(powers[-1], bottom))
    for exponent in (a, b):
        poly = powers[m - exponent]
        for _ in range(exponent):
            poly = times_linear(poly, top)
        if not member([x-y for x, y in zip(poly, powers[m])], a, b):
            return False
    return True


def binary_pencils():
    count, passing = 0, []
    for m in range(4, 33, 2):
        for a in range(1, m):
            for b in range(a+1, m+1):
                weight = a+b-3
                if weight <= 0:
                    continue
                count += 1
                q = F(2*weight, 3*(m-2))
                if stable(m, a, b, q):
                    passing.append((m, a, b))
    require(passing == [(m, m//2, m) for m in range(4, 33, 2)],
            "unexpected limit pencil")
    print(f"PASS  direct binary substitutions: {count} triples, even m=4..32")
    print(f"PASS  survivors: {len(passing)}, exactly (m, m/2, m)")
    require(not stable(8, 4, 8, F(99, 100)), "wrong residue accepted")
    require(not stable(6, 2, 5, F(2, 3)), "wrong base divisor accepted")
    print("PASS  negative controls: wrong residue and wrong base divisor rejected")


def counts():
    tests = 0
    for d in range(2, 257):
        for ell in range(1, d):
            tests += 1
            require(comb(d, ell) >= (ell+1)*gcd(d, ell), "subset inequality")
        if d >= 3:
            require((d//gcd(d, 2))**2 > d-1, "torus degree inequality")
    print(f"PASS  {tests} subset bounds and 254 torus bounds through d=256")
    exceptions = []
    for d in range(2, 101):
        for h in range(2, d//2 + 1):
            size = factorial(d)//(factorial(d-2*h)*2**h*factorial(h))
            if size == comb(d, 2):
                exceptions.append((d, h))
    require(exceptions == [(6, 3)], "missed class size exception")
    print("PASS  involution class sizes through d=100: only exception (6,3)")


def label_transport():
    # Finite independent implementation on label tuples. A conjugated swap
    # with the reserve, followed by an ordinary swap, transfers a cyclic shift.
    cases = 0
    for m, r in product(range(2, 7), range(2, 5)):
        start = (0,)*m
        seen, todo = {start}, [start]
        while todo:
            x = todo.pop()
            for i in range(m-1):
                y = list(x)
                y[i] = (y[i]-1) % r
                y[i], y[-1] = y[-1], y[i]
                y[i] = (y[i]+1) % r
                y[i], y[-1] = y[-1], y[i]
                z = tuple(y)
                if z not in seen:
                    seen.add(z)
                    todo.append(z)
        require(len({v[:-1] for v in seen}) == r**(m-1), "lost label tuples")
        # Shifts alone preserve total sum. Demanding the full product
        # from these shifts would be false.
        require(len(seen) < r**m, "negative control for full independence")
        cases += 1
    print(f"PASS  reserve-coordinate transport in {cases} cyclic models")
    print("PASS  negative control: paired shifts alone miss full tuples")
    # Degree four: S4 acts on the three pair partitions. Its mark
    # stabilizer is transitive, but the kernel on one chosen pair-label
    # partition is not. This is a group model, not a billiard.
    mark = {frozenset((0, 1)), frozenset((2, 3))}
    group = list(permutations(range(4)))
    image = lambda g: {frozenset(g[x] for x in block) for block in mark}
    stab = [g for g in group if image(g) == mark]
    fiber = [g for g in stab if g[0] in (0, 1)]
    require(len({g[0] for g in stab}) == 4 and len({g[0] for g in fiber}) == 2,
            "failed stabilizer control")
    print("PASS  negative control: mark transitivity need not imply fiber transitivity")


def examples():
    # Circle tangent at (u,v), (x,y)=(u,v)+s*(-v,u).
    # The positive real cube root of x^2+y^2 is smooth near the circle.
    for u, v in [(F(1), F(0)), (F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13))]:
        for s in [F(1, 11), F(-2, 9), F(7, 16)]:
            left = (u-s*v)**2 + (v+s*u)**2
            right = (u+s*v)**2 + (v-s*u)**2
            require(left == right == 1+s*s, "circle tangent")
    print("PASS  cubic-root circle integral: 9 rational tangent swaps")
    # (T-x^2)(T-x-1)-y is irreducible by linearity in y with unit coefficient.
    # On y=0 the analytic root x^2 is even at 0. Its companion is not.
    x = F(1, 5)
    root = lambda z: z*z
    trace = lambda z: z*z+z+1
    require(root(x) == root(-x) and trace(x) != trace(-x), "false trace descent")
    print("PASS  negative control: invariant root, unequal traces 31/25 and 21/25")


if __name__ == "__main__":
    binary_pencils()
    counts()
    label_transport()
    examples()
    print("Finite checks only. No official checker or formal proof verification.")
