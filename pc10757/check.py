"""Finite stress tests for proof.md. Python standard library, one thread."""
from cmath import exp, pi
from fractions import Fraction as Q
from itertools import product
from math import factorial


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def field(d, b, a):
    # Homogenize h(v) = product(v-j).  The leading term of v*p-h cancels.
    h = [1]
    for j in range(d + 1):
        h = [(h[k-1] if k else 0) - j*(h[k] if k < len(h) else 0)
             for k in range(len(h)+1)]
    p = [0j]*(d+1)
    p[d] = 1
    p[1] = -1 + 1j*((-1)**(d-1)*factorial(d-1))/8
    p[0] = 1j*a*h[1]
    q = [(p[k-1] if k else 0) - h[k] for k in range(d+1)]

    def evaluate(x, y):
        # Original affine coefficients, with the lower term enabled by b.
        mon = [x**(d-k)*y**k for k in range(d+1)]
        return (sum(z*m for z, m in zip(p, mon)) + b*x**(d-1),
                sum(z*m for z, m in zip(q, mon)) + b*y*x**(d-2))
    return evaluate


def around(evaluate, center, x, steps):
    # Integrate dx/dtheta from v = y/x and the affine ODE itself.
    # Neither the transformed linear ODE nor its solution is used for the step.
    def rhs(t, x):
        offset = (0.5-center)*exp(1j*t)
        v = center + offset
        y = v*x
        P, R = evaluate(x, y)
        return 1j*offset * x*x*P/(x*R-y*P)

    dt = 2*pi/steps
    for k in range(steps):
        t = k*dt
        s1 = rhs(t, x)
        s2 = rhs(t+dt/2, x+dt*s1/2)
        s3 = rhs(t+dt/2, x+dt*s2/2)
        s4 = rhs(t+dt, x+dt*s3)
        x += dt*(s1+2*s2+2*s3+s4)/6
    return x


def check_returns():
    for d, b, a in product((2, 3, 4), (0, 1), (0, 0.002)):
        evaluate = field(d, b, a)
        x = 18+11j

        def endpoints(steps):
            def f(w):
                return around(evaluate, 0, w, steps)

            def g(w):
                return around(evaluate, 1, w, steps)
            return f(x), g(x), f(g(x)), g(f(x)), f(x+1), g(x+1)

        low = endpoints(256)
        high = endpoints(512)
        check(max(abs(s-t) for s, t in zip(low, high)) < 2e-5, 'step refinement')
        fx, gx, fg, gf, fu, gu = high
        expected = exp(2*pi*a)
        other = exp(2*pi*(1/8 + a*((-1)**d*factorial(d)) /
                           ((-1)**(d-1)*factorial(d-1))))
        check(abs(fu-fx-expected) < 2e-6 and abs(gu-gx-other) < 2e-6,
              'two affine slopes')
        if not a:
            check(abs(fu-fx-1) < 2e-6, 'translation slope')
            check((abs(fx-x) > 0.01) == bool(b), 'translation')
        gap = abs(fg-gf)
        check((gap > 0.01 if b else gap < 2e-6), 'commutation control')
        print(f'  d={d} b={b} a={a:.3f} order gap={gap:.5f}')


def check_ends():
    # A split field P=x^d-1, Q=i(y^d-1) has explicit affine roots and
    # one vertical direction missing from the finite slope chart.
    for d in (2, 3, 4, 6):
        roots = [exp(2j*pi*j/d) for j in range(d)]
        points = list(product(roots, repeat=2))
        for x, y in points:
            check(max(abs(x**d-1), abs(1j*(y**d-1))) < 1e-10, 'affine zero')
            check(abs(d*x**(d-1)*1j*d*y**(d-1)) > 1, 'simple zero')
        directions = [(1, 0), (0, 1)] + [
            (1, exp(1j*(-pi/2+2*pi*j)/(d-1))) for j in range(d-1)]
        for index, (x, y) in enumerate(directions):
            check(abs(x*1j*y**d - y*x**d) < 1e-10, 'radial direction')
            for z, w in directions[:index]:
                check(abs(x*w - y*z) > 1e-8, 'distinct directions')
        count = sum(2 for _ in points) + len(directions)
        check(count == 2*d*d+d+1, 'local branch count only')
        print(f'  d={d} affine zeros={len(points)} directions={len(directions)} branches={count}')
    # A continuum of radial directions invalidates the simple-root hypothesis.
    for d in (2, 3):
        x = 2
        check(all(x*(x**(d-1)*y)-y*x**d == 0 for y in range(12)), 'radial top')
    print('  radial leading field rejected by the direction test')


def check_multiplicity():
    # f(z)=z+z^2-t, g(z)=z+c(z^2-s). At a common root all orders matter.
    for z, c in product((Q(0), Q(1, 8), -Q(1, 8)), (1, 2)):
        t = z*z
        f = lambda w: w+w*w-t
        g = lambda w: w+c*(w*w-t)
        check(f(z) == g(z) == z, 'common fixed point')
        check((1+2*z)*(1+2*c*z) != 0, 'invertible germ')
        w = z+Q(1, 32)
        check((f(g(w)) != g(f(w))) == (c != 1), 'noncommutation')
        check((f(z+w)-f(z)-w == w*w) == (z == 0), 'multiplicity two')
        check(z+2*(z*z-(t+1)) != z, 'split parameters')
    # Finite-order agreement does not imply that a return is the identity.
    w = Q(1, 3)
    check(w+w**32 != w, 'high order displacement')
    print('  double root, two simple branches, split and commuting controls passed')


def check_rescaling():
    # Compose actual germs at rational arguments, testing the escape from
    # a transversal orbit that otherwise gives just one normalized point.
    for nonlinear in (False, True):
        values = set()
        for n in range(16):
            w = Q(1, 16)
            for _ in range(n):
                w /= 2
            w = w/3 + nonlinear*w*w
            for _ in range(n):
                w *= 2
                check(abs(w) < Q(1, 8), 'inverse domain')
            values.add(w)
        check(len(values) == (16 if nonlinear else 1), 'normalized contacts')
        check(min(values) >= Q(1, 48) and max(values) < Q(1, 32), 'affine annulus')
        print(f'  nonlinear={nonlinear} distinct normalized contacts={len(values)}')


def check_pruning():
    # Each state is a transverse contact. Delete a fixed finite set of states.
    left = lambda x: x/4
    right = lambda x: x/4+Q(1, 2)
    start = Q(1, 3)
    for bad in (set(), {left(left(left(start))), right(right(left(start)))}):
        active = {start}
        for n in range(1, 12):
            arrivals = [f(x) for x in active for f in (left, right)]
            check(len(arrivals) == len(set(arrivals)), 'disjoint images')
            active = set(arrivals) - bad
            check(len(active) >= 2**(n-1), 'half survive')
        print(f'  deleted={len(bad)} surviving depth-11 nodes={len(active)}')
    check(len({f(start) for f in (left, left)}) < 2, 'overlap control')
    check(not ({left(start), right(start)} - {left(start), right(start)}),
          'early blockage can remove both branches')
    print('  overlap and early blockage detected')


def check_homology():
    # Cellular C_2 -> C_1 on a square grid. Columns are edge bitsets over F_2.
    ids = {}

    def square(i, j):
        corners = [(i, j), (i+1, j), (i+1, j+1), (i, j+1), (i, j)]
        edges = [tuple(sorted(pair)) for pair in zip(corners, corners[1:])]
        return sum(1 << ids.setdefault(edge, len(ids)) for edge in edges)

    def rank(cols):
        basis = {}
        for v in cols:
            while v:
                k = v.bit_length()
                if k not in basis:
                    basis[k] = v
                    break
                v ^= basis[k]
        return len(basis)

    cells = {(i, j): square(i, j) for i in range(13) for j in range(5)}
    holes = [(2, 2), (6, 2), (10, 2)]
    columns = [b for pos, b in cells.items() if pos not in holes]
    circles = [cells[pos] for pos in holes]
    outer = 0
    for i, j in product(range(1, 4), repeat=2):
        outer ^= cells[i, j]
    check(outer & circles[0] == 0, 'disjoint concentric loops')
    base = rank(columns)
    check(rank(columns + circles)-base == 3, 'three independent holes')
    check(rank(columns + [circles[0], outer])-base == 1, 'annulus control')
    check(rank(columns + [cells[0, 0]]) == base, 'filled disk control')
    print('  mod-2 rank gains: separate holes 3, nested pair 1, filled face 0')


if __name__ == '__main__':
    print('Finite checks only. No decision of genericity or proof verification.')
    print('Affine ODE returns (numerical, absolute gaps rounded to five decimals)')
    check_returns()
    print('Local direction count only (split examples need not be generic)')
    check_ends()
    print('Fixed points, binary returns and surface controls')
    check_multiplicity()
    check_rescaling()
    check_pruning()
    check_homology()
    print('PASS')
