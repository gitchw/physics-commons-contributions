"""Finite checks of identities and counterexamples. Standard library only."""
from fractions import Fraction as Fr
from itertools import permutations, product
from math import (acos, cos, cosh, exp, factorial, fsum, isclose, log,
                  pi, sqrt, tanh)


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def reject(condition, label):
    require(not condition, "missed negative control " + label)
    print("REJECT", label)


def close(x, y, tol=2e-10):
    return isclose(x, y, rel_tol=tol, abs_tol=1e-16)


def simpson(f, lo, hi, n=4096):
    step = (hi-lo)/n
    return (step/3)*fsum((1 if i in (0, n) else 4 if i % 2 else 2)
                         * f(lo+i*step) for i in range(n+1))


def cut_labels():
    # Independent physical seams, even if two faces coincide.  The
    # ordered, oriented encoding must cover each underlying choice equally.
    # Endpoints are distinguishable boundary circles, even for a loop.
    cases = [
        ([(0, 0)], [0, 0, 0]),          # one repeated nonseparator
        ([(0, 1), (0, 1)], [0, 1]),     # two parallel graph edges
        ([(0, 0), (0, 1)], [1]),        # self seam plus exterior cuff
        ([(0, 1), (0, 2), (1, 2)], [0, 2, 0, 1]),
    ]
    for graph, slots in cases:
        m = len(graph)
        physical = [(u, v, 2*i, 2*i+1) for i, (u, v) in enumerate(graph)]
        enc = set()
        for order in permutations(physical):
            for flips in product((0, 1), repeat=m):
                sides = tuple((b, a) if flip else (a, b)
                              for (_, _, a, b), flip in zip(order, flips))
                enc.add(sides)
                require(sorted(z for pair in sides for z in pair)
                        == list(range(2*m)), "lost boundary copy")
        oriented_tuples = set(product((-1, 1), repeat=len(slots)))
        require(len(enc) == 2**m*factorial(m), "ordered seams")
        require(len(oriented_tuples) == 2**len(slots), "tuple orientations")
    print("PASS cut labels, paired sides, parallel edges and repeated slots")
    reject(2**len(set([0, 0, 0])) == 8, "one orientation per distinct curve")
    reject(2**2*factorial(2) == 2, "two independent cuts for one seam")


def volume_factors():
    # Arbitrary exact data. Each endpoint is read directly from the table.
    def V(g, n):
        return Fr(9*g*g+3*g*n+5*n*n+11, g+n+1)
    total = 0
    for g in (22, 63):
        for r, n in ((0, 2), (0, 8), (1, 1), (1, 5), (2, 2), (5, 3), (7, 9)):
            a = (2*g-r-n)//2
            require(2*a+n == 2*g-r, "genus parity")
            quotient = Fr(1)
            # A3 with the elementary linear factor extracted and restored.
            for j in range(r):
                m = 2*a+n+j-2
                A3 = 4*17*m*V(a, n+j)/V(a, n+j+1)  # symbolic pi^2 = 17
                quotient *= A3*Fr(1, 4*17*(2*g-r+j-2))
            for j in range(g-a):
                b = 2*(g-a-j)
                quotient *= V(a+j, b)/V(a+j+1, b-2)
            require(quotient == V(a, n)/V(g, 0), "ratio path")
            total += 1
    print("PASS telescoping on", total, "rational volume tables/indices")
    reject(5 <= 3*1, "applying n <= 3r to one torus and two extra cuts")
    reject((2*30-1-4) % 2 == 0, "odd residual Euler parity")
    reject(V(28, 4)/V(29, 2) == V(28, 4)/V(30, 0), "missing last diagonal ratio")


def compositions():
    # Compare a recurrence for the total factorial weight with the proposed
    # upper bound. Separately generate all small ordered splits via cut masks.
    values = {(0, 0): 1}
    for a in range(1, 42):
        for s in range(1, a+1):
            w = sum(factorial(j-1)*values.get((a-j, s-1), 0)
                    for j in range(1, a+1))
            require(w*factorial(s-1) <= factorial(a-1), "factorial sum")
            values[a, s] = w
    for n, h in ((12, 3), (16, 4)):
        for bits in range(1 << (n-1)):
            cuts = [0]+[i+1 for i in range(n-1) if bits >> i & 1]+[n]
            parts = [r-l for l, r in zip(cuts, cuts[1:])]
            if max(parts) > n-h:
                require(sum(m > n-h for m in parts) == 1, "unique large piece")
            else:
                attainable = 1
                for m in parts:
                    attainable |= attainable << m
                require(any(attainable >> i & 1 for i in range(h, n-h+1)),
                        "missing balanced subset")
    print("PASS factorial recurrence through 41, all ordered splits at 12 and 16")
    reject(sum(m > 10-6 for m in [5, 5]) == 1,
           "uniqueness without the assumption on N/H")
    reject(any(4 <= s <= 6 for s in (0, 3, 7, 10)),
           "balanced split without the size cap")


def reciprocal_grid():
    for q in (2, 5, 11, 25):
        G = 32*q*q
        # Chebyshev extrema concentrated at each endpoint. In the scaled
        # variable u=G/g the far endpoint u=0 is missing from the sample.
        max_gap = max(1/(32*q*q), G/G - G/(G+1))
        require(2*q*q*max_gap <= 1/16 + 1e-12, "grid spacing")
        for j in range(q+1):
            z = (1+cos(pi*j/q))/2
            end = 32*q*q*G
            k = end if z <= G/end else min(end, max(G, round(G/z)))
            u = G/k
            require(abs(cos(q*acos(2*u-1))) > 0.5, "lost extremum")
    print("PASS reciprocal grid including extrema next to missing zero")
    # Composite quadrature on x=exp(-u) avoids singular endpoint evaluation.
    for s in (0, 1, 2, 8, 18):
        val = simpson(lambda u: exp(-2*u)*u**s, 0, 64, 32768)
        require(close(val, factorial(s)/2**(s+1), 1e-9), "log weight")
    for x in (1e-8, .001, .49, 1.0):
        harmonic = fsum(1/i for i in range(1, min(20000, int(2/x))+1))
        require(harmonic <= 1+log(2/x), "harmonic estimate")
    print("PASS singular edge integrals and truncated harmonic sums")
    reject((1-0.5)**8 >= 0.5, "controlling (1-u)^8 from u >= 1/2 alone")


def spectral_checks():
    # Two representations of the plane integral, in r and in sqrt(u/t).
    # Use the original radial density r*tanh(pi*r)/(2*pi) per unit area.
    for g in (2, 29, 10003):
        A = 4*pi*(g-1)
        for t in (1/16, 1e-3, 1e-8):
            raw = A*simpson(lambda r: r*tanh(pi*r)/(2*pi), 0, sqrt(t))
            ref = (g-1)*simpson(lambda s: 2*t*s*tanh(pi*sqrt(t)*s), 0, 1, 1024)
            require(close(raw, ref), "plane substitution")
            if t == 1e-8:
                require(close(raw/(A*t**1.5), 1/6, 1e-7), "edge coefficient")
    print("PASS area conversion and coefficient 1/6 at ordinary and shrinking widths")
    reject(close(4*pi*2, 4*pi*(2-1)), "using 4*pi*g at genus two")
    reject(close(raw, A*t**1.5/3, 1e-6), "counting both signs of the radial variable twice")
    # Smooth bump on [-1/2,1/2]. Compute f by direct autocorrelation
    # quadrature, independently of the exact threshold argument.
    ys = [j/96 for j in range(-47, 48)]
    ws = [exp(-1/(1-4*y*y)) for y in ys]
    norm = fsum(ws)
    def F(lam):
        r = sqrt(abs(lam-0.25))
        fn = cosh if lam < 0.25 else cos
        folded = fsum(a*b*fn(r*(x+y)) for x, a in zip(ys, ws)
                       for y, b in zip(ys, ws))/(norm*norm)
        direct = (fsum(w*fn(r*x) for w, x in zip(ws, ys))/norm)**2
        require(abs(folded-direct) < 3e-14, "convolution")
        return folded
    levels = [0, .01, .21, .25, .25, .2501, .27, .28, .5, 3, 40, 400, 1000]
    vals = list(map(F, levels))
    B = vals[0]
    for t in (0, .0001, .02):
        y = F(.25+t)
        n = sum(lam <= .25+t for lam in levels[1:])
        hits = sum(v >= y for v in vals)
        require([v >= y for v in vals] == [lam <= .25+t for lam in levels],
                "wrong eigenvalues selected")
        require(hits == n+1, "threshold or zero mode")
    print("PASS bump quadrature, repeated eigenvalues, endpoints and zero mode")
    reject(hits == n, "including the constant eigenfunction")
    reject([v <= y for v in vals] == [lam <= .25+t for lam in levels],
           "reversing the spectral threshold")
    # Weighted Bernstein approximation by the de Casteljau recurrence.
    q, w = 36, 0.10
    y = 0.81*B
    for start in (y-w, y):
        def ramp(x):
            return max(0, min(1, (x-start)/w))
        xs = [B*j/q for j in range(q+1)]
        data = [ramp(x)/x if x else 0 for x in xs]
        lip = 1/(w*(y-w)) + 1/(y-w)**2
        for x in [0, 1e-12, y, B]+[B*k/100 for k in range(1, 100)]:
            u = x/B
            row = data
            while len(row) > 1:
                row = [(1-u)*l+u*r for l, r in zip(row, row[1:])]
            require(abs(x*row[0]-ramp(x)) <= x*lip*B/(2*sqrt(q))+1e-16,
                    "weighted approximation")
    print("PASS weighted Bernstein check down to x=0")
    reject(1e-6 <= 100*1e-12, "absolute error treated as O(x) near zero")


def rare_events():
    # Two-point laws only. No samples of hyperbolic surfaces.
    last = 0
    for k in (1, 3, 6):
        A = 4*pi*(10**k)
        atoms = [(1/A, 1/16), (1-1/A, 1/4)]
        z = [(mass, A**(2/3)*(1/4-lam)) for mass, lam in atoms]
        mean = sum(m*v for m, v in z)
        var = sum(m*(v-mean)**2 for m, v in z)
        pair = sum(m*n*(u-v)**2/2 for m, u in z for n, v in z)
        require(close(pair, var) and var > last, "rare variance")
        require(close(sum(m*max(v, 0)**1.5 for m, v in z), (3/16)**1.5),
                "critical moment")
        last = var
    print("PASS rare-event toy laws, independent-copy variance, p=3/2")
    reject(z[0][1] < 0, "negative sign for a below-edge outlier")


if __name__ == "__main__":
    cut_labels()
    volume_factors()
    compositions()
    reciprocal_grid()
    spectral_checks()
    rare_events()
    print("PASS finite checks only. No proof certification or WP sampling.")
