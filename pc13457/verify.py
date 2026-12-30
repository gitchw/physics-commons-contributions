"""Exact, finite checks of Sections 1-2. Python 3. No external data."""
from fractions import Fraction as F


# Pairs are a + b sqrt(3). The angle unit is pi/6.
def n(a=0, b=0):
    return (F(a), F(b))


def add(*xs):
    return tuple(sum(y, F(0)) for y in zip(*xs))


def mul(x, y):
    a, b = x
    c, d = y
    return a*c + 3*b*d, a*d + b*c


def scale(a, x):
    return mul(n(a), x)


def check(condition, name):
    if not condition:
        raise ValueError(name)


sin = [n(), n(F(1, 2)), n(0, F(1, 2)), n(1), n(0, F(1, 2)), n(F(1, 2))]
sin += [scale(-1, x) for x in sin]
cos = sin[3:] + sin[:3]
cot = n(0, 1)


def mean(xs):
    return scale(F(1, len(xs)), add(*xs))


def elimination(z, phase):
    # q = 12, polar angle t_i = phase*pi/12 + i*pi/6.
    f, df = [], []
    for i in range(12):
        terms, derivatives = [], []
        for a, (x, y) in z.items():
            j = (a*(phase+2*i)) % 12
            terms.append(add(scale(2*x, cos[j]), scale(-2*y, sin[j])))
            derivatives.append(add(scale(-4*a*x, sin[j]), scale(-4*a*y, cos[j])))
        f.append(add(*terms))
        df.append(add(*derivatives))
    g = [add(scale(2, df[i]), mul(cot, add(f[i-1], scale(-1, f[(i+1) % 12]))))
         for i in range(12)]
    check(mean(g) == n(), "unexpected linear resonance")

    # Solve the cyclic second difference directly by two primitive sums.
    jumps = []
    last = n()
    for gi in g:
        last = add(last, scale(-1, gi))
        jumps.append(last)
    avg = mean(jumps)
    jumps = [add(x, scale(-1, avg)) for x in jumps]
    v = [n()]
    for j in jumps[:-1]:
        v.append(add(v[-1], j))
    avg = mean(v)
    v = [add(x, scale(-1, avg)) for x in v]
    for i in range(12):
        check(add(scale(2, v[i]), scale(-1, v[i-1]), scale(-1, v[(i+1) % 12]))
              == g[i], "cycle residual")
    direct = mean([mul(f[i-1], f[i]) for i in range(12)])
    gain = scale(F(1, 2), mean([mul(x, x) for x in jumps]))
    area = n(2*sum(x*x+y*y for x, y in z.values()))
    return add(direct, gain, scale(-1, area)), gain, area


def fourier(z, phase):
    # Signed ordered products in (5). Only a+b = 0 or +/-6 can survive.
    zz = dict(z)
    zz.update({-a: (x, -y) for a, (x, y) in z.items()})

    def d(a):
        p = mul(cot, sin[(2*a) % 12])
        check(p[1] == 0, "non-rational multiplier")
        return 2*a - p[0]

    ans = n()
    for a, (x, y) in zz.items():
        s2 = mul(sin[a % 12], sin[a % 12])
        check(s2[1] == 0 and s2[0] > 0, "denominator")
        for b, (u, v) in zz.items():
            if (a+b) % 6:
                continue
            j = ((a+b)*phase) % 12
            real = add(scale(x*u-y*v, cos[j]), scale(-x*v-y*u, sin[j]))
            coeff = add(cos[(2*a) % 12], n(-d(a)*d(b)/(2*s2[0])))
            if a+b == 6:
                check(coeff[1] == 0 and coeff[0] < 0, "sum sign")
            ans = add(ans, mul(real, coeff))
    return add(ans, n(-2*sum(x*x+y*y for x, y in z.values())))


def main():
    z = {2: (1, 1), 3: (1, 0), 4: (1, 0)}
    values = []
    for phase in range(3):
        actual, gain, area = elimination(z, phase)
        predicted = fourier(z, phase)
        check(actual == predicted, "quadratic formula")
        check(predicted != add(actual, scale(-2, gain)), "wrong elimination sign accepted")
        check(predicted != add(actual, area), "omitted area divisor accepted")
        check(actual[1] == 0, "irrational output")
        values.append(actual[0])
    check(values[0] == values[2] != values[1], "resonant phase")
    print("q=12, N=4, direct cycle elimination = Fourier coefficient")
    print("u = 0, pi/12, pi/6:", ", ".join(map(str, values)))
    print("Negative controls rejected: reversed quadratic gain, missing area correction")

    # L=1 for q=3, p=1. Original angle 2*pi/3. The transformed
    # sequence advances by pi/3, closes after six steps and doubles action.
    y = [(-4*i + 6*i) % 12 for i in range(7)]
    check(y[3] != y[0] and y[6] == y[0], "odd return")
    check(scale(6, sin[2]) == scale(2, scale(3, sin[4])), "odd action alias")
    print("Odd reversal: 3 steps antipodal, 6 steps closed, doubled action")
    # Conservative rational check using the classical pi < 22/7.
    p = F(22, 7)
    check(7*(1-p*p/392)/p > F(205, 100), "ell=3 cutoff")
    check(8/p > F(205, 100) and 4/p > F(12, 10), "other cutoffs")
    print("Window constants: rational lower bounds pass")
    print("Finite identities only. No test of the general rigidity assertions.")


if __name__ == "__main__":
    main()
