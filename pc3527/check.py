"""Exact scalar inequalities for proof.md. No PDE evolution is simulated."""
from fractions import Fraction as Q
from math import comb


def require(condition, message):
    if not condition:
        raise ValueError(message)


def binomial(n):
    return Q(comb(2 * n, n), 4**n)


def atan_bounds(x):
    terms = [(-1)**k * x**(2*k + 1) / (2*k + 1) for k in range(9)]
    return sum(terms[:8]), sum(terms)


def multipliers(n, b):
    lower = sum(binomial(k) * binomial(k+n) * b**(2*k+n)
                for k in range(24))
    return lower, lower + b**(48+n)/(1-b*b)


def contained(label, interval, lo, hi):
    require(lo < interval[0] <= interval[1] < hi, label)
    print(f"PASS {label} inside ({lo}, {hi})")


def spectrum(b, moment_n, cross_sign):
    x, y = atan_bounds(Q(1, 5)), atan_bounds(Q(1, 239))
    pi = (16*x[0]-4*y[1], 16*x[1]-4*y[0])
    require(Q('3.14159') < pi[0] < pi[1] < Q('3.14160'), 'pi')
    intervals = [multipliers(n, b) for n in (1, 4, 8)]
    for n in (4, 8):
        s = sum(Q(2, 2*j-1) for j in range(2, n+1))
        intervals.append((s/pi[1], s/pi[0]))
    if moment_n != 4 or binomial(moment_n)/2 != Q(35, 256):
        raise ValueError('multipole')
    i1, i4, i8, d4, d8 = intervals
    u4 = (i1[0]/b-d4[1], i1[1]/b-d4[0])
    w4 = (d4[0]-b*b*i1[1], d4[1]-b*b*i1[0])
    diff = max(abs(u4[0]-w4[1]), abs(u4[1]-w4[0]))
    # The off-diagonal product is negative and equals -b*I_4(b)^2.
    upper_disc = diff**2 + cross_sign*4*b*i4[0]**2
    require(upper_disc < -Q(1, 50), 'discriminant')
    gap = (d8[0]-b*b*i1[1]) - (i1[1]/b-d8[0])
    require(gap > 0 and gap**2 > 4*b*i8[1]**2, 'high modes')
    return intervals


def scales(rho, b0, degree):
    require(Q(3, 4) < rho < 1, 'time ratio')
    q = 1/rho
    a0 = (1+q)/2
    require(1 < a0 < q < b0, 'gap ratios')
    beta = 1+(1-rho)/4
    nu = 1-beta*rho
    require(nu == (1-rho)*(1-rho/4) > 0, 'growth')
    require(degree == 1+2+4, 'transfer degree')
    require(2/b0-nu > 0 and 9-(1+b0)*nu > 1, 'field errors')
    require(degree*(1-rho)-2*nu > 0, 'propagated entry')
    require(degree-2*nu > 0 and degree*nu-nu > 0, 'waiting')
    return nu


def reject(reason, function, *args):
    try:
        function(*args)
    except ValueError as error:
        require(str(error) == reason, 'unexpected rejection')
        print(f"PASS rejected {reason}")
        return
    raise ValueError(f"missed negative test for {reason}")


if __name__ == '__main__':
    b = Q(7, 10)
    data = spectrum(b, 4, -1)
    print("PASS Machin bounds, fourth coefficient, discriminant < -1/50, high-mode gap")
    for label, pair, lower in zip(('I1', 'I4', 'I8', 'D4', 'D8'),
                                  data, (445, 88, 15, 430, 650)):
        contained(label, pair, Q(lower, 1000), Q(lower+1, 1000))
    # These are stress cases only. Uniform positivity is proved symbolically in the text.
    for rho in (Q(3, 4)+Q(1, 10**9), Q(9, 10), 1-Q(1, 10**50)):
        scales(rho, Q(3, 2), 7)
    print("PASS three exact scale stress cases, including rho = 1 - 10^(-50)")
    reject('discriminant', spectrum, b, 4, +1)
    reject('multipole', spectrum, b, 3, -1)
    reject('time ratio', scales, Q(1), Q(3, 2), 7)
    reject('gap ratios', scales, Q(9, 10), Q(10, 9), 7)
    reject('transfer degree', scales, Q(9, 10), Q(3, 2), 6)
    print("PASS arithmetic only. Analytic estimates and the PDE limit require review.")
