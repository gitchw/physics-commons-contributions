"""Rational checks of Zhang (3.2), (3.4) and constants in (3.5)."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from verify import A_HIGH, A_LOW, M, P, enclose, require, series, signature


def polynomial(a, y, s, active):
    x, t = y*y-4, s*s-4
    u, v = (x-4)/8, (t*t-12)/4
    p = (3267 + u*(8692+u*(-12549+u*(7273-1813*u)))
         + v*(-4541+u*(-3078+3134*u)+3468*v))
    mult = 16*s*t**3*p/10**8
    r = t-2*s*(s-a)
    if active:
        return (y+s)**2*(t*t+r*(x+2*t)+mult*(x+t)**2)+4*t**3
    return t*t+r*(x-2*t)+mult*(x-t)**2


def bernstein(samples):
    # Forward differences on the i/n grid give Newton coefficients.
    n = len(samples)-1
    power, basis = [0]*(n+1), [Q(1)]
    for j in range(n+1):
        for k, c in enumerate(basis):
            power[k] += samples[0]*c
        samples = [v-u for u, v in zip(samples, samples[1:])]
        basis = [(n*b-j*c)/(j+1) for b, c in zip([0]+basis, basis+[0])]
    return [sum(power[k]*comb(i, k)/comb(n, k) for k in range(i+1))
            for i in range(n+1)]


def split(row):
    left, right = [], []
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(x+y)/2 for x, y in zip(row, row[1:])]
    return left, right[::-1]


def positive(table, depth=0):
    if min(map(min, table)) >= 0:
        return 1
    require(depth < 18, "Bernstein depth")
    halves = zip(*(split(row) for row in table))
    return sum(positive(list(zip(*half)), depth+1) for half in halves)


def scalar():
    # After clearing denominators and the repeated root, degree <=14
    # in y and <=21 in s. The box overlaps in y around the kink.
    require((Q("2.613")**2-4)**2 < 8 and Q("2.8285")**2 > 8, "s range")
    require(Q("1.7") < A_LOW < A_HIGH < Q("1.8"), "kink")
    for a, active in product((A_LOW, A_HIGH), (False, True)):
        lo, hi = (Q("1.7"), Q(4)) if active else (Q(0), Q("1.8"))
        array = []
        for i in range(15):
            y = lo+(hi-lo)*i/14
            array.append(bernstein([polynomial(a, y, Q("2.613")+Q("0.2155")*j/21, active)
                                    for j in range(22)]))
        table = [bernstein(col) for col in zip(*array)]
        require(positive(table) > 0, "interpolation")
    print("PASS Zhang (3.2), two branches and both endpoints")


def areas(m):
    total = first = second = 0
    for word in product(range(4), repeat=m):
        if word.count(0) != word.count(1) or word.count(2) != word.count(3):
            continue
        pt, key = signature(word)
        require(pt == (0, 0), "nonreturn")
        area = sum(abs(v) for x, y, v in key)
        total += 1
        first += area
        second += area*area
    require(total == comb(m, m//2)**2, "returns")
    return first, second


def long_returns():
    moments = {m: areas(m) for m in range(4, 11, 2)}
    err = 2*20000*M**4*Q(4, 11)**M
    require(Q(4, 11)*Q(M+1, M)**4 < Q(1, 2), "tail ratio")
    signs = []
    for a in (A_LOW, A_HIGH):
        S, c, b = series(a)
        B, star, slope = -24*(b[0]+4*b[2]), enclose(0), enclose(0)
        F, N = Q(0), Q(0)
        for m in range(0, M, 2):
            r = comb(m, m//2)**2
            slope += r*(8*c[m]+48*b[m])
            if m:
                star += r*b[m-1]/4
            if m < 4:
                continue
            first, second = moments.get(m, (r*Q(m*m, 16), r*Q(m*m, 16)**2))
            B -= 24*r*abs(b[m])
            F += 16*second*abs(S[m])
            N += first*(32*abs(c[m])+192*abs(b[m])+104*abs(b[m-1]))
        slope -= 16*star
        B -= 56*star
        require(Q(B.lo, P)-err >= Q(18900, 10**6), "B")
        require(Q(star.lo, P)-err >= Q(120, 10**6), "star")
        require(F+err <= Q(57, 10**6), "F")
        require(N+err <= Q(1266, 10**6), "N")
        signs.append(1 if Q(slope.lo, P) > err else -1 if Q(slope.hi, P) < -err else 0)
    require(signs[0]*signs[1] == -1, "slope signs")
    require(4*450*903 >= 1266**2, "mixed term")
    print("PASS Zhang (3.4)-(3.5), slope bracket, area moments and four budgets")


if __name__ == "__main__":
    scalar()
    long_returns()
