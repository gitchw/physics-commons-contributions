"""Finite cross-checks for PC-6618. Standard library only, no files or network."""
from cmath import exp
from fractions import Fraction as Q
from itertools import permutations
from math import isclose, log, pi, sqrt


def require(test, what):
    if not test:
        raise AssertionError(what)


def determinant(mat):
    total = 0
    for perm in permutations(range(len(mat))):
        term = 1
        for i, p in enumerate(perm):
            term *= mat[i][p]
            if sum(q > p for q in perm[:i]) % 2:
                term = -term
        total += term
    return total


def product_test():
    # In Q[t]/(t^k-w) build multiplication by B=t^2+2t+3.
    # Its determinant evaluates the product without choosing or tracing roots.
    count = 0
    for k in range(1, 7):
        for w in (-8, -1, 0, 1, 8):
            mat = [[0] * k for _ in range(k)]
            for j in range(k):
                for power, coeff in enumerate([3, 2, 1]):
                    folds, row = divmod(j + power, k)
                    mat[row][j] += coeff * w**folds
            product = determinant(mat)
            sampled = 1
            for j in range(k):
                t = complex(w)**(1 / k) * exp(2j * pi * j / k)
                sampled *= t*t + 2*t + 3
            require(abs(sampled - product) < 1e-8 * (1 + abs(product)), "root product")
            if not w:
                require(product == 3**k, "multiplicity lost at the origin")
                if k > 1:
                    require(product != 3, "negative control counted just one root")
            count += 1
    print("Root products: %d cases, including orders 1..6 at w=0. PASS" % count)

    # Psi_eps=(z^m, eps*(2+z)), Q=(t,0), |z|<1. The second
    # coordinate cannot vanish for eps>0. At eps=0 every marker z=a
    # meets Q at t=a^m. There is no escaping barrier in the limit.
    for m in (1, 2, 7):
        a = Q(1, 3)
        for eps in (Q(1, 10), Q(1, 10000)):
            require(2*eps - eps > 0, "disjoint approximants")
            t = a**m
            require((a**m, 0) == (t, 0) and t != 0, "limit has a meeting")
        # Instead Q=(t,t), Psi_eps=(z^m, eps*z). Constant nonzero
        # markers avoid Q at eps=0, but every approximant meets at (0,0).
        require((a**m, 0) != (t, t) and (0**m, eps*0) == (0, 0), "disjointness needed")
    print("Local controls: absent marker and intersecting approximants detected. PASS")


def coordinate_test():
    # H=(x^2-3y/5,x), A_t=(x+t*y^5,y). Iterate F_t=A_t H A_t^-1
    # in the original coordinates over exact rationals, including t=0.
    def step(pair, t):
        u, v = pair
        x = u - t*v**5
        return (x*x - Q(3, 5)*v + t*x**5, x)

    def logplus(x):
        return max(0.0, log(abs(x.numerator)) - log(x.denominator)) if x else 0.0

    rates = []
    for t in (Q(0), Q(1, 2), Q(-1, 10**25)):
        z = (Q(4), Q(0))
        for n in range(1, 12):
            z = step(z, t)
        rates.append(max(map(logplus, z)) / 2**n)
    ratios = [r/rates[0] for r in rates]
    require(abs(ratios[1] - 2.5) < .001 and abs(ratios[2] - 2.5) < .025,
            "degree change comparison")
    require(abs(ratios[2] - 1) > 1, "false continuity control")
    print("Exact iterates, floating log ratios at n=11: %.3f, %.3f, %.3f. PASS" %
          tuple(ratios))
    # A=H^-m tests cancellation before the eventual leading direction.
    for m in (1, 2, 4):
        def inv(z):
            x, y = z
            return y, (y*y - x) * Q(5, 3)
        z = (Q(4), Q(0))
        for _ in range(m):
            z = inv(z)
        for _ in range(m):
            z = step(z, Q(0))
        require(z == (4, 0), "exact cancellation")
    print("Coordinate controls: jump at the exceptional fiber and inverse cancellations. PASS")


B = 0.6
P = ((2.0, -3.6), (-3.6, 2.0))
C = -9.76


def henon(z, back):
    x, y = z
    return (y, (y*y + C - x)/B) if back else (x*x + C - B*y, x)


def delta_step(h, i, back, linear=False):
    # Exact difference from P[i], evaluated without subtractive loss.
    x, y = P[i]
    u, v = h
    if back:
        return v, (2*y*v - u + (0 if linear else v*v))/B
    return 2*x*u - B*v + (0 if linear else u*u), u


def norm(v):
    return sqrt(sum(abs(a)**2 for a in v))


def initial(i, back):
    def square(h):
        for j in (i, 1-i):
            h = delta_step(h, j, back, True)
        return h
    (a, c), (b, d) = square((1, 0)), square((0, 1))
    trace = a + d
    det = a*d - b*c
    eigen = (trace - sqrt(trace*trace - 4*det))/2
    require(abs(eigen) > 1 > abs(det/eigen), "two-cycle saddle")
    w = (b, eigen - a)
    return eigen, tuple(v/norm(w) for v in w)


def chart(z, i, back, depth):
    # Koenigs limit: evaluate 2*depth nonlinear steps from a tiny
    # tangent displacement. No one-step normalized weights are used.
    eigen, v = initial(i, back)
    h = tuple(z*x/eigen**depth for x in v)
    for j in range(2*depth):
        h = delta_step(h, (i+j) % 2, back)
    return tuple(x + y for x, y in zip(P[i], h))


def green(z, back, cutoff):
    for n in range(45):
        bound = max(map(abs, z))
        if bound > cutoff:
            # At escape, the dominant variable evolves as c*w^2 + O(w)
            # with c=1/B for the inverse. The summed log(c) tail is
            # log(c)/2^n. Keep this term even for a very large cutoff.
            require(abs(z[int(back)]) == bound, "wrong escape sector")
            return (log(bound) - (log(B) if back else 0.0))/2**n
        z = henon(z, back)
    return 0.0


def tail_test():
    # Estimate the inverse escape rate directly from exact integer
    # iterates far beyond binary64 range. Start on the y axis.
    x, y = Q(0), Q(10**30)
    for _ in range(9):
        x, y = y, (y*y - Q(244, 25) - x) / Q(3, 5)
    direct = (log(abs(y.numerator)) - log(y.denominator)) / 2**9
    approx = green((0., 1e30), True, 1e24)
    raw = log(1e30)
    # The omitted limit tail of the direct finite iterate is about 0.001.
    require(abs(approx - direct) < .002 and abs(raw - direct) > .5, "tail control")
    print("Inverse tail: 9 exact steps reject the uncorrected cutoff. PASS")


def cycle_test(back, angles, depth):
    def radial(i, r, check=False):
        # Start the tests on an independently shifted angular grid.
        # Refine the best sampled sector locally, without assuming a
        # rigorous global maximum or a certified error estimate.
        size = angles + 5 if check else angles
        step = 2*pi/size
        offset = .37 if check else 0.

        def value(theta):
            return green(chart(r*exp(1j*theta), i, back, depth), back,
                         1e60 if check else 1e24)

        best, center = max((value((k+offset)*step), (k+offset)*step) for k in range(size))
        left, right = center-step, center+step
        for _ in range(30):
            a, b = (2*left+right)/3, (left+2*right)/3
            fa, fb = value(a), value(b)
            best = max(best, fa, fb)
            if fa > fb:
                right = b
            else:
                left = a
        return best

    def radius(i):
        lo, hi = 0., 1.
        for _ in range(16):
            if radial(i, hi) > 1:
                break
            hi *= 2
        require(radial(i, hi) > 1, "normalization bracket")
        for _ in range(40):
            mid = (lo + hi)/2
            if radial(i, mid) > 1:
                hi = mid
            else:
                lo = mid
        return (lo + hi)/2

    radii = [radius(i) for i in (0, 1)]
    scales = []
    for i in (0, 1):
        eigen, v = initial(i, back)
        scales.append(norm(delta_step(v, i, back, True))*radii[i]/radii[1-i])
    require(min(scales) > 1 and isclose(scales[0]*scales[1], abs(eigen), rel_tol=1e-9),
            "cycle product")
    errors = []
    for i in (0, 1):
        r = radii[i]
        for n in range(1, 5):
            r /= scales[(i+n-1) % 2]
            errors.append(abs(radial(i, r, True) - 2**(-n)))
    wrong = abs(radial(0, radii[0]/scales[1], True) - .5)
    print("%s two-cycle, %d angles, depth %d: scales %.6f %.6f, error < 1e-8: %s, swapped %.3g" %
          ("Inverse" if back else "Forward", angles, depth, *scales, max(errors) < 1e-8, wrong))
    require(max(errors) < 1e-8, "radial identity")
    require(wrong > .005, "wrong phase should fail")
    return scales


def weight_test():
    # Artificial periodic words, not a realization by Hénon saddles.
    # Both blocks grow. Log weights are positive in every finite word,
    # but a typical shift in the second block has zero limiting weights.
    for m in (16, 64, 256):
        word = [Q(1)]*m + [Q(1, m)]*m
        mean = sum(word)/len(word)
        starts = [k for k in range(len(word))
                  if all(word[(k+j) % len(word)] == Q(1, m) for j in range(8))]
        require(mean > Q(1, 2) and len(starts) == m-7, "nonergodic warning")
    # Two finite prefixes, respectively geometric and harmonic.
    require(sum(Q(1, 2**k) for k in range(1, 65)) < 1, "bounded sum")
    require(sum(Q(1, k) for k in range(1, 65)) > 4, "slow growth")
    print("Synthetic weights: low-growth block survives despite positive mean. PASS")


def run():
    product_test()
    weight_test()
    coordinate_test()
    tail_test()
    for back in (False, True):
        for i in (0, 1):
            actual = henon(P[i], back)
            require(max(abs(x-y) for x, y in zip(actual, P[1-i])) < 1e-12, "orbit")
            h = (.125, -.25)
            moved = henon(tuple(x+y for x,y in zip(P[i], h)), back)
            predicted = delta_step(h, i, back)
            require(max(abs(x-y-z) for x, y, z in zip(moved, actual, predicted)) < 1e-12,
                    "nonlinear step")
        coarse = cycle_test(back, 32, 9)
        fine = cycle_test(back, 128, 14)
        require(max(abs(x-y) for x,y in zip(coarse, fine)) < .002, "grid refinement")
    print("Sampled intrinsic growth and negative phase controls. PASS")
    print("Finite checks only. No official checker and no numerical proof of unbranching.")


if __name__ == "__main__":
    run()
