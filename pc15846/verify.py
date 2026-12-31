"""Finite exact tests for Sections 2, 4, 5 and 6. Run with python -B verify.py."""

from fractions import Fraction as Q
from math import ceil, floor, isqrt


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def distance(x):
    return abs(x - round(x))


def sector(d=8, contraction=Q(1, 8), lower=Q(1, 64),
           min_input=Q(1, 32), max_input=Q(3, 32), angular=Q(1, 2)):
    require(contraction * d == 1, "area Jacobian")
    # In the preceding normalized band, the current a_j is at 1/d^2.
    require(Q(1, d**2) <= lower < min_input, "identity cap")
    require(Q(1, 4*d) <= min_input <= max_input <= Q(3, 4*d),
            "height plateau")
    require(max_input * d <= Q(3, 4) < Q(7, 8), "endpoint")
    require(0 <= angular <= Q(1, 2), "angular plateau")


def lattice(left, width, q, eta, d=8):
    require(width*q >= 16, "grid size")
    first = ceil((left + width/4)*q)
    last = floor((left + 3*width/4)*q)
    count = last - first + 1
    require(count >= width*q/4, "branching")
    margin = eta/(2*d*q)
    require(left < Q(first, q)-margin and
            Q(last, q)+margin < left+width, "containment")
    require(2*margin < Q(1, q), "separation")
    return first, count, margin


def packing(a_old, a_new, length, step, r, factor=24):
    require(length <= r, "test scale")
    # First count both parents without using the two-case simplification.
    upper = 2*(2+r/step)*min(4*a_old*step, a_new*length)
    require(upper <= factor*a_new*r, "mass bound")


def check_tree():
    # Finite grids test geometry only. No approximation property is assumed.
    count = 0
    for path in range(9):
        left, width, mass = Q(1, 4), Q(1, 4), Q(1)
        x_left, slope, a, q_prev = left, 1, Q(4), 0
        for j in range(1, 15):
            eta = Q(1, 2**(j+6))
            size = slope*width
            q = ceil((16+path)/size) + 3*j
            require(q >= 2*q_prev, "denominator growth")
            first, number, margin = lattice(x_left, size, q, eta)
            ell = 2*margin/slope
            step = Q(1, q*slope)
            a_new = 32*a/eta
            for r in (ell, (ell+step)/2, step, (step+width)/2, width):
                packing(a, a_new, ell, step, r)
                count += 1
            for k in range(first, first+number):
                c = Q(k, q)
                for v in (-margin, Q(), margin):
                    u = q*(8*v)/eta
                    require(abs(u) <= Q(1, 2), "linear strip")
                    require(c + u*eta/(8*q) == c+v, "inverse formula")
                    require(distance(q*(c+8*v)) <= eta/2, "phase")
                for y in (Q(1, 8), Q(1, 4), Q(3, 8)):
                    require(y/8**j/(Q(1, 2)/8**(j-1)) == y/4,
                            "normalized input")
            mass /= number
            require(mass <= a_new*ell, "child mass")
            # Follow left, central, right and alternating branches.
            child = (0, number//2, number-1)[(path+j*(path//3)) % 3]
            center = Q(first+child, q)
            left += (center-margin-x_left)/slope
            width, x_left = ell, center-8*margin
            slope, a, q_prev = 8*slope, a_new, q
            require(Q(1, 4) <= left < left+width <= Q(1, 2), "chart")
    return count


def phase_budget(ratio=Q(1, 4), shifts=4, cap=3):
    require(0 <= ratio < 1, "tail ratio")
    require(Q(1, 2) + 1 + shifts*ratio/(1-ratio) <= cap,
            "union phase budget")


def check_phases():
    # Saturate both signs of the conjugacy tail and wrap at the seam.
    count = 0
    for j in (1, 3, 7, 20):
        eta = Q(1, 2**(j+6))
        for grid in (-2, 0, 1):
            for a in range(-3, 4):
                for b in range(-4, 5):
                    for c in range(-3, 4):
                        start = eta*a/6
                        tail = eta*b/3
                        final = grid + eta*c/3
                        n_phase = final-start-tail
                        require(distance(n_phase) <= 3*eta, "wrapped phase")
                        count += 1
    return count


def window(m, length, threshold, minimum):
    require(threshold >= 2*minimum, "short threshold")
    require(1+isqrt(threshold//2) >= minimum, "growth threshold")
    if threshold <= abs(m)+length and length >= 1+isqrt(abs(m)):
        require(length >= minimum, "window implication")
        return 1
    return 0


def check_windows():
    total = 0
    for j in range(1, 13):
        minimum = j+1
        threshold = 2*minimum**2
        for m in range(-400, 401):
            for length in (1, minimum-1, minimum, 1+isqrt(abs(m)),
                           threshold//2, threshold, 405):
                total += window(m, length, threshold, minimum)
    return total


def check_independent_bounds():
    # Count children by enumeration instead of the endpoint formula.
    from itertools import product
    tests = 0
    for j, lead, offset in product(range(1, 13), range(16, 52), range(19)):
        eta = Q(1, 2**(j+6))
        width = lead + Q((j+lead) % 17, 17)
        x = Q(offset, 19)
        kids = [k for k in range(-1, 55) if width/4 <= k-x <= 3*width/4]
        require(4*len(kids) >= width, "enumerated count")
        require(all(x < k-eta/16 < k+eta/16 < x+width for k in kids),
                "enumerated containment")
        for r in (eta/8, Q(1, 2), 1, width/2, width):
            upper = 2*(1+floor(r+eta/8))*width/len(kids)
            require(upper <= 24*32/eta*r, "enumerated packing")
            tests += 1
    phases = 0
    for j, q in enumerate((11, 31, 71, 151), 1):
        e = Q(1, 2**(j+6))
        tail = 4*sum(e/2**k / (q*2**k) for k in range(1, 27))
        for n in range(1009):
            d = distance(q*Q(37*n, 1009))
            if d <= e/2+q*tail+e:
                require(d <= 3*e, "starting family")
            if d <= 2*e+q*tail:
                require(d <= 10*e/3, "two endpoints")
            phases += 1
    print("PASS enumerated packing comparisons =", tests)
    print("PASS rational phase grid tests =", phases)


def main():
    sector()
    phase_budget()
    print("PASS sector Jacobian, plateaus, protected cap and infinite tail budget")
    print("PASS exact tree and mass estimates, scale tests =", check_tree())
    print("PASS wrapped phase tests =", check_phases())
    print("PASS qualifying signed window tests =", check_windows())
    check_independent_bounds()
    negatives = [
        ("area Jacobian", lambda: sector(contraction=Q(1, 7))),
        ("identity cap", lambda: sector(lower=Q(1, 65))),
        ("height plateau", lambda: sector(max_input=Q(1, 8))),
        ("angular plateau", lambda: sector(angular=Q(51, 100))),
        ("grid size", lambda: lattice(Q(1, 4), Q(1, 4), 63, Q(1, 128))),
        ("mass bound", lambda: packing(1, 4096, Q(1, 1024), Q(1),
                                       Q(1, 1024), factor=1)),
        ("union phase budget", lambda: phase_budget(ratio=Q(1, 3))),
        ("union phase budget", lambda: phase_budget(cap=Q(11, 4))),
        ("short threshold", lambda: window(0, 1, 7, 4)),
        ("growth threshold", lambda: window(0, 1, 10, 5)),
    ]
    for k, (reason, test) in enumerate(negatives, 1):
        try:
            test()
        except ValueError as err:
            require(str(err) == reason, "wrong negative rejection")
            print("REJECT", k, reason)
        else:
            raise RuntimeError("missed negative control")
    print("PASS", len(negatives), "negative controls")
    print("Finite arithmetic checks only. No official checker or orbit simulation.")


if __name__ == "__main__":
    main()
