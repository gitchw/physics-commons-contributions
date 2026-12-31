"""Finite checks for PC-14994. Run with python -B check.py, no packages."""
import cmath
from fractions import Fraction as Q
from math import cos, cosh, pi, sinh
from itertools import groupby


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def reject(condition, label):
    require(not condition, "mutation survived: " + label)
    print("REJECTED", label)


def heights():
    # Add strip widths in the physical order rather than using H_j and Y_j.
    edge = 1 + pi / 2
    centers = []
    for j in range(36):
        b = 4096 * (1 << j)
        edge += 20 * b * (pi / b)
        mid = edge + pi / b
        edge += 2 * pi / b
        edge += (6 * b - 1) * (pi / b)
        y = edge + pi / (2*b)
        edge += pi / b
        centers.append(y)
        require(j+10 < mid < y-10 and y-mid < 25, "target placement")
        require(70*(j+1) < y < 120*(j+1), "height bound")
        require(0.01+(4+j)/b < 1 and 0.01+(pi/2+1.1)/b < 0.011, "cores")
    require(71 < centers[0] < 109, "base parameter disk")
    require(cosh(0.11)*cos(0.89) < 0.7, "trap")
    require(4*10**20 * (13*10**12)**2 < 10**48, "Uyar budget")
    require(1+2*30*Q(2,4096) < 2, "weight")
    require(13/(1-Q(1,20)) < 14 and 2*Q(11,1000) < Q(1,20), "tails")
    print("PASS 36 height blocks, trap, realization budget and contraction margins")
    reject(cosh(0.0)*cos(0.0) < 0.7, "centering the common-amplitude trap at zero")


def schedule():
    # A nonmonotone envelope with h(N) >= floor(N/3).
    word = []
    starts = []
    for k in range(1, 37):
        starts.append(len(word))
        total = k*(k+1)*(2*k+1)//6
        wait = max(k, 3*max(total, 120*(k+1)+1)-len(word))
        word.extend([0]*wait)
        for i in range(1, k+1):
            word.extend([i]*k)
    count = peak = 0
    for t, a in enumerate(word):
        require(a <= t and (not t or a <= word[t-1]+1), "upward step")
        peak = max(peak, 120*(a+1)+1)
        count += int(a != 0)
        bound = t//3 if t % 2 else t+200
        if t >= 3*121:
            require(max(count, peak) <= bound, "envelope")
    for j in range(36):
        n = word.index(j+1)
        require(n >= j+1 and word[n-1] == j, "first hit")
        for t in range(n+1):
            require(word[t] >= j+1-(n-t), "back from terminal")
    # Count every window in late complete stages, including windows across resets.
    for width in (2, 5, 10):
        for level in range(8):
            actual = {tuple(word[t:t+width]) for t in range(starts[15], starts[35])
                      if word[t] == level}
            possible = {(level,)*r + (level+1,)*(width-r) for r in range(1,width+1)}
            require(actual == possible, "late windows")
    print("PASS 36 stages,", len(word), "symbols,", count, "positive times, 24 window sets")
    fast = [x for k in range(1, 18) for x in range(k+1)]
    fragments = [fast[t:t+10] for t, x in enumerate(fast) if x == 0]
    reject(all(len(set(s)) <= 2 for s in fragments), "immediate climbs leave rising limit windows")
    reject(all(t//3 >= sum(x > 0 for x in fast[:t+1]) for t in range(40,len(fast))),
           "dropping the waits violates the sparse envelope")
    reject(all(a == j for j, a in enumerate(word[:20])), "using height as prefix length")
    return word


def inverse_tests():
    # Direct forward cosh(C cosh t) at a representable, reduced amplitude.
    v = 1+84j
    points = (v, 2j, -40+9j, 90+2j, 420j, 3+999j, -200-3j, 1e35+7j)
    for w in points:
        C = 400.0
        lam = v/cosh(C)
        u = (cmath.log(w)-cmath.log(v)+cmath.log(1+cmath.sqrt(1-(lam/w)**2))
             + cmath.log(cosh(C)))
        for shift in (0, 6j*pi):
            z = cmath.acosh((u+shift)/C)
            require(abs(z.imag) < 1.1, "inner core")
            require(abs(lam*cmath.cosh(C*cmath.cosh(z))/w-1) < 1e-11, "forward model")
        # At 10^57 separate C from the correction to avoid losing small digits.
        # Omit terms containing exp(-2C). Cross-check via cosh z - 1 = 2 sinh^2(z/2).
        C = 10**57
        phase = cmath.log(w)-cmath.log(v)+6j*pi
        z = 2*cmath.asinh(cmath.sqrt(phase/(2*C)))
        actual = 2*C*cmath.sinh(z/2)**2
        require(abs(v*cmath.exp(actual)/w-1) < 1e-11, "split phase")
        require(abs(z.imag) < 1.1 and abs(cmath.sinh(z)) > 0, "regular shift")
    print("PASS 16 direct reduced-amplitude forward values and 8 split-phase probes")
    reject(abs(sinh(0)) > 0, "unshifted auxiliary lift at the central critical point")

    # A simple zero in the upper half-plane. Follow the closest root along a line
    # from right to left, independently of the analytic cut formula.
    def tail_sign(height):
        previous = None
        for step in range(4001):
            w = (100-step/20) + height*1j
            p = cmath.sqrt((w-8j)/(w+2j))
            if previous is None or abs(-p-previous) < abs(p-previous):
                p = -p
            if previous is not None:
                require(abs(p-previous) < 0.05, "lift continuity")
            previous = p
        return previous.real > 0
    require(tail_sign(4), "lower band must turn")
    print("PASS sign change under numerical continuation below a simple zero")
    reject(tail_sign(12), "placing the target band above the zero")


def finite_models(word):
    # Rationally invert a finite affine family with disks centered at j.
    # The inverse of j+20(j+2)(x-j) is a contraction, even through a reset.
    levels = [k for k, group in groupby(word) for _ in range(min(9, len(list(group))))]
    levels = levels[:180]
    n = len(levels)-1
    left, right = Q(levels[-1]), Q(levels[-1]+40)
    for t in reversed(range(n)):
        k = levels[t]
        slope = 20*(k+2)
        left = (left+k*(slope-1))/slope
        right = (right+k*(slope-1))/slope
        require(abs(left-k) < 1, "affine routing")
        require(abs(left-right) <= 40*Q(1,20)**(n-t), "suffix estimate")
    print("PASS", n, "exact affine pullbacks including stays and resets")

    # Use a nonlinear surrogate for the growing real maps and test both
    # extreme admissible output magnitudes. These are finite implications only.
    def growth(a):
        return 20000+10000*a+3*a*a
    cases = 0
    for d in (100, 173):
        for x in (-11,-10,-9,0,10,11,20,21,50,d-11,d-10,d-5,d,d+5,d+10,d+11):
            r = abs(x-d)
            lo = growth(r-3)+100 if r >= 5 else 0
            hi = growth(r+2)-100
            signs = (1,-1) if r < 5 else ((1,) if x < d else (-1,))
            for sign in signs:
                for mag in (lo, hi):
                    X = sign*mag
                    if 10 < x < d-10:
                        require(10 < X < growth(d)-10, "interior persists")
                    if x < -10 or x > d+10:
                        require(X < -10 or X > growth(d)+10, "exterior persists")
                    if abs(x) > 20 and abs(x-d) <= 10 and abs(X) > 20:
                        require(10 < X < growth(d)-10 or X < -10, "late entry")
                    cases += 1
        require(0 < growth(0) < growth(1) < growth(d), "surrogate")
    print("PASS", cases, "boundary and ordinary transition cases")
    reject(growth(0) == 0, "omitting the linear segment loses the zero endpoint")


if __name__ == "__main__":
    heights()
    itinerary = schedule()
    inverse_tests()
    finite_models(itinerary)
    print("Finite checks only. No entire function or infinite orbit is numerically certified.")
