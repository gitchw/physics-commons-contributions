"""Finite checks for PC-15840. No packages, network, files, or orbit data."""
from fractions import Fraction as F
from math import (atan, asin, cosh, exp, floor, fsum, isqrt, log, pi,
                  sinh, tanh)
from cmath import exp as cexp, phase


def check(condition, label):
    if not condition:
        raise AssertionError(label)
    print("PASS", label)


def reject(condition, label):
    if condition:
        raise AssertionError("negative case accepted: " + label)
    print("REJECT", label)


def exponents():
    # Exponents in section input x: time x^-alpha, differential x^-beta.
    alpha = F(3, 2)
    beta = alpha + 1
    per_flight = beta / alpha
    critical = 1 / per_flight
    section = 2 + 2 * critical
    check(F(5, 8) - F(1, 24) == F(7, 12),
          "gap of scaled center coefficients after common factor = 7/12")
    check(per_flight == F(5, 3) and section == F(16, 5)
          and section + 1 == F(21, 5),
          "flight power 5/3, critical section 16/5, critical flow 21/5")
    check(12 - 4 - 2 - 1 == 5 and 5 - 1 == 4,
          "ambient count 12 -> 8 -> 6 -> 5 -> 4")
    reject(section + 2 <= 5, "extra rotation direction after quotient")
    reject(F(17, 10) * critical <= 1,
           "weaker growth power 17/10 still forces harmonic divergence at 3/5")


def block(radius, angle, sign, distinct=True):
    # Select whole subintervals by angular distance, then iterate rotations.
    h = 2*pi/512.5
    count = floor(2*pi/h)
    rot = cexp(1j*sign*h)
    w = radius*cexp(1j*angle)
    target = -(rot**count)*w
    half_width = asin(radius/2)
    mask = []
    for j in range(count):
        arrow = -1j*sign*cexp(1j*sign*h*(j+0.5))
        inside = abs(phase(arrow*target.conjugate())) + h/2 <= half_width
        mask.append(float(distinct and inside))
    peak = abs(w)
    for center in reversed(mask):
        w = center + rot*(w-center)
        peak = max(peak, abs(w))
    return abs(w), peak


def steering():
    trials = [block(r/8, 2*pi*j/37, sign)
              for sign in (-1, 1) for r in range(9) for j in range(37)]
    end = max(row[0] for row in trials)
    peak = max(row[1] for row in trials)
    check(end < 3*2*pi/512.5 and peak < 9,
          f"ideal forward/backward rotations, {len(trials)} trials, "
          f"max final {end:.6f}, max intermediate {peak:.6f}")
    reject(block(1, 0, 1, distinct=False)[0] < 0.25,
           "coincident rotation centers can steer the unit circle inward")


def transit():
    # Independent numerical quadrature in s, and the elementary antiderivative.
    # Free normal system (A=B=H=0), a=1 by homogeneity.
    def duration(x):
        u = -0.5*log(x)
        return (tanh(u)/cosh(u) + atan(sinh(u)))/(8*x**1.5)

    slopes = []
    for j in (4, 8, 12, 16, 20):
        x = 2.0**(-j)
        size = 8192
        step = -log(x)/size
        def integrand(i):
            s = step*i
            return (x*exp(s)+exp(-s))**(-3)
        simpson = step/3 * fsum((1 if i in (0, size) else 2+2*(i % 2))
                               * integrand(i) for i in range(size+1))
        if abs(simpson/duration(x)-1) > 1e-10:
            raise AssertionError("free flight quadrature")
        dx = x*1e-5
        dt = (duration(x+dx)-duration(x-dx))/(2*dx)
        slopes.append(-dt*x**2.5)
    check(min(slopes) > 0.25 and max(slopes) < 0.4
          and abs(slopes[-1]-3*pi/32) < 1e-7,
          f"free transit quadrature and scaled negative slope, "
          f"last {slopes[-1]:.8f}, limit 3*pi/32")
    reject(2*pi*1 - 2*4 > 1, "phase spacing with overlapping delay windows")


def matching():
    # Illustrative coefficients only. Each main center row uses its inner node.
    A, C0, M, lam, eps = F(2), F(3), F(128), F(32), F(1, 65536)
    center = A/lam + A*(eps+C0/M)
    normal = M*lam*eps
    check(max(center, normal) < F(1, 2),
          f"sample weighted row bounds center={center}, normal={normal}")
    reject(A*lam + A*(eps+C0/M) < 1, "reversed index weight")
    reject(A/lam + A*(eps+C0) < 1, "no scaling of the normal error")


def coupled_chains():
    # Independent direct solve on a finite, linear example with a target
    # letter change. The equations propagate the stable normal ahead
    # and the unstable normal backwards. Fractions keep the solve exact.
    eps = F(1, 65536)
    M, lam, A = 128, 32, 2

    def solve(k, terminal):
        # Unknowns u_i,v_i,w_i, indices -k through k. Equations
        # u_{i+1}=eps*(2 + w_i + terminal_on_last_edge)
        # v_i=eps*(2 - w_{i+1}), w_{i+1}=w_i+u_i+v_i.
        # Boundary data u_{-k}=v_k=w_0=0.
        nodes = list(range(-k, k+1))
        size = 3*len(nodes)
        rows = []

        def eq(terms, rhs=0):
            row = [F(0)]*(size+1)
            for i, j, coefficient in terms:
                row[3*(i+k)+j] += coefficient
            row[-1] = F(rhs)
            rows.append(row)

        eq([(-k, 0, 1)])
        eq([(k, 1, 1)])
        eq([(0, 2, 1)])
        for i in nodes[:-1]:
            eq([(i+1, 0, 1), (i, 2, -eps)], eps*(2+terminal*(i == k-1)))
            eq([(i, 1, 1), (i+1, 2, eps)], 2*eps)
            eq([(i+1, 2, 1), (i, 2, -1), (i, 0, -1), (i, 1, -1)])
        for j in range(size):
            p = next(i for i in range(j, size) if rows[i][j])
            rows[p], rows[j] = rows[j], rows[p]
            rows[j] = [v/rows[j][j] for v in rows[j]]
            for i in range(size):
                if i != j and rows[i][j]:
                    rows[i] = [v-rows[i][j]*u for v, u in zip(rows[i], rows[j])]
        return {i: tuple(rows[3*(i+k)+j][-1] for j in range(3)) for i in nodes}

    long = solve(7, 0)
    delta = 4*eps
    for k in range(1, 7):
        short = solve(k, 1)
        for i, triple in short.items():
            if not all(0 <= u <= delta for u in triple[:2]):
                raise AssertionError("sample normal box")
            du, dv, dw = (abs(x-y) for x, y in zip(triple, long[i]))
            weighted = lam**(k-abs(i))*max(M*du, M*dv, dw)
            if weighted > 8*lam*(M*delta + A*eps):
                raise AssertionError("weighted extension bound")
    check(long[0][0] != solve(1, 1)[0][0],
          "exact coupled example, 6 extensions with changed terminal letters")


def cylinders():
    # Illustrative growth constant and labels. No fitted physical constants.
    C, n0, m, s = 2, 4, 256, 0.62
    def log_growth(n):
        return log(C) + (5/3)*log(n)
    def pressure(upper):
        return fsum(exp(-s*log_growth(n)) for n in range(n0, upper+1))
    z = pressure(m)
    check(z > 1 and s > 3/5, f"example finite sum Z={z:.6f} at s={s:.2f}")
    reject(pressure(6) > 1, "overly short example alphabet has Z > 1")
    total = 0.0
    forced = 0.0
    largest = 0.0
    for k in range(1, 10001):
        j = isqrt(k)
        if j*j == k:
            forced += s*log_growth(m+j)
            total += s*log_growth(m+j)
        else:
            total -= log(z)
        largest = max(total, largest)
        if abs(total - (forced - (k-j)*log(z))) > 1e-7:
            raise AssertionError("prefix accounting")
    check(total < -1000, f"10000 prefixes, max log mass ratio {largest:.5f}, "
                         f"last {total:.5f}")
    reject(forced - isqrt(10000)*log(z) < 0,
           "alternating forced and free positions give the same cost control")


if __name__ == "__main__":
    print("PC-15840 | auxiliary finite checks only")
    exponents()
    steering()
    transit()
    matching()
    coupled_chains()
    cylinders()
    print("DONE | no physical threshold, analytic theorem or official verdict tested")
