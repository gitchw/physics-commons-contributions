"""Integer interval certificate for PC-90750. Run without -O."""
from functools import lru_cache
from math import comb, factorial, prod
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")

SCALE = 10**32


class I:
    """Closed interval in units of 1/SCALE."""
    __slots__ = ('l', 'u')

    def __init__(self, l, u):
        assert l <= u
        self.l, self.u = l, u

    def __add__(self, b):
        b = num(b)
        return I(self.l+b.l, self.u+b.u)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.u, -self.l)

    def __sub__(self, b):
        return self + (-num(b))

    def __rsub__(self, b):
        return num(b) + (-self)

    def __mul__(self, b):
        if type(b) is int:
            a, c = self.l*b, self.u*b
            return I(min(a, c), max(a, c))
        b = num(b)
        p = (self.l*b.l, self.l*b.u, self.u*b.l, self.u*b.u)
        return I(min(p)//SCALE, -(-max(p)//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if type(b) is int:
            assert b > 0
            return I(self.l//b, -(-self.u//b))
        b = num(b)
        assert b.l > 0
        return self * I(SCALE**2//b.u, -(-SCALE**2//b.l))

    def __pow__(self, n):
        assert n >= 0
        return prod([self]*n, start=ONE)


def num(v):
    if isinstance(v, I):
        return v
    assert type(v) in (int, str, F)
    x = F(v)*SCALE
    return I(x.numerator//x.denominator, -(-x.numerator//x.denominator))


ZERO, ONE = num(0), num(1)


def logz(z):
    assert SCALE <= z.l <= z.u <= 5*SCALE
    v = (z-1)/(z+1)
    term, ans = v, ZERO
    for k in range(1, 180, 2):
        ans += 2*term/k
        term *= v*v
    return ans + I(0, (2*term/181/(1-v*v)).u)


@lru_cache(None)
def moments(x):
    # The series is for exp(3 x t^2/2), before normalization.
    a = 3*num(x)/2
    assert 0 <= a.l <= a.u <= 3*SCALE
    tail = (2*num(3)**61/factorial(61)).u
    terms = [ONE]
    for j in range(1, 61):
        terms.append(terms[-1]*a/j)
    w = [sum(t/(2*j+2*k+1) for j, t in enumerate(terms))
         + I(0, tail) for k in range(11)]
    return logz(w[0])-num(x)/2, [h/w[0] for h in w]


# Dense polynomials in z = D/d on [0,1], constant coefficient first.
def add(a, b):
    c = [ZERO]*max(len(a), len(b))
    for p in (a, b):
        for j, v in enumerate(p):
            c[j] += v
    return c


def scale(a, b):
    return [v*b for v in a]


def mul(a, b):
    c = [ZERO]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            c[i+j] += u*v
    return c


def power(a, k):
    c = [ONE]
    for _ in range(k):
        c = mul(c, a)
    return c


def bern(a):
    n = len(a)-1
    return [sum(a[k]*comb(j, k)/comb(n, k) for k in range(j+1))
            for j in range(n+1)]


def multi(k, n=5):
    if n == 1:
        yield (k,)
    else:
        for i in range(k+1):
            for b in multi(k-i, n-1):
                yield (i,)+b


def fact(a):
    return prod(factorial(i) for i in a)


def convolve(p, q):
    out = {}
    for a, v in p.items():
        for b, u in q.items():
            if sum(a)+sum(b) <= 10:
                k = tuple(i+j for i, j in zip(a, b))
                out[k] = out.get(k, ZERO) + v*u
    return out


@lru_cache(None)
def tensors(x):
    g, m = moments(x)
    r = (3*m[1]-1)/2

    @lru_cache(None)
    def raw(i, j, k):
        if (i | j | k) % 2:
            return ZERO
        a, b, c = i//2, j//2, k//2
        angle = F(factorial(2*a)*factorial(2*b),
                  4**(a+b)*factorial(a)*factorial(b)*factorial(a+b))
        return sum(m[c+h]*((-1)**h*comb(a+b, h)) for h in range(a+b+1))*angle

    def moment(alpha):
        # (s3^2-m1, s3 s1, s3 s2, s1^2-s2^2, s1 s2)
        a, b, c, e, f = alpha
        if (b+f) % 2 or (c+f) % 2 or (b == c and e % 2):
            return ZERO
        return sum(comb(a, i)*(-m[1])**(a-i)*comb(e, j)*(-1)**(e-j) *
                   raw(b+f+2*j, c+f+2*(e-j), b+c+2*i)
                   for i in range(a+1) for j in range(e+1))

    s, p = {}, {}
    metric = (num('1.5'), num(2), num(2), num('.5'), num(2))
    for k in range(2, 11):
        for alpha in multi(k):
            v = moment(alpha)/fact(alpha)
            if v.l == v.u == 0:
                continue
            s[alpha] = v
            if k <= 5:
                p[alpha] = v*prod(t**i for t, i in zip(metric, alpha))
    q = dict(p)
    for a, v in convolve(p, p).items():
        q[a] = q.get(a, ZERO)-v/2
    return g, r, s, q


def lower(x, w, J):
    g, r, s, q = tensors(x)
    drift = add(scale(J, 2*r/3), [-num(x)])
    base = add(scale(J, r*r/3), [g-num(x)*r])
    # w = 1/n. choose stands for binom(n,j) w^j.
    # Contract the Taylor polynomial with the exponential generating function.
    power_s = {(0,)*5: ONE}
    choose = [ONE]
    for j in range(6):
        coeff = {}
        for a, v in q.items():
            for ell in range(a[0]+1):
                u = power_s.get((a[0]-ell,)+a[1:])
                if u is not None:
                    k = sum(a)-ell
                    assert k >= 2*j
                    key = (ell, k)
                    coeff[key] = coeff.get(key, ZERO)+v*fact(a)*u/factorial(ell)
        for (ell, k), t in coeff.items():
            term = mul(mul(choose, power(w, k-j)), mul(power(J, k), power(drift, ell)))
            base = add(base, scale(term, t/2))
        if j < 5:
            power_s = convolve(power_s, s)
            choose = scale(mul(choose, add([ONE], scale(w, -j))), ONE/(j+1))
    return base


def smallest(p):
    return min(t.l for t in bern(p))


def lattice():
    # E P^(2k) <= (2k-1)!! w^k, w <= 1/60.
    def odd(k):
        return prod(range(1, 2*k, 2))
    short = sum(F(odd(k), 60**(k-3)) for k in range(3, 12))
    assert short < 18
    assert 64*odd(24) < ((18-short)*60**9)**2
    print("Lattice remainder after w+3w^2 < 18w^3 for 2d >= 60")


def setup(d):
    w = [ZERO, ONE/(2*d)]
    j = [num('6.81219'), num('2.045')/d]
    k = [ZERO, w[1], 2*w[1]**2, num('10.5')*w[1]**3, 9*w[1]**4]
    return w, j, k


def certificate():
    w, j, k = setup(30)
    kmax = sum(k)
    assert (num('.039')-kmax-num('.147')**2).l > 0
    assert (num('.26')**2-num('.048')-kmax).l > 0
    assert (num('.016')+kmax/3-ONE/3).u < 0
    assert (j[0]-num('6.8')).l > 0 and (sum(j)-7).u < 0
    g, r, _, _ = tensors('1.95')
    assert (g+r*(2*num('6.8')*r/3-num('1.95'))-num('.40')).l > 0
    assert F(40, 100)/14 > F(26, 1000)
    low, high = (lower(x, w, j) for x in ('0', '1.95'))
    for p in (low, high):
        assert (sum(p)-num('.01751')).l > 0 and (sum(p)-num('.01752')).u < 0

    print("At d=30 both trial bounds lie strictly between 0.01751 and 0.01752")

    # Endpoints in thousandths. Each cell has its own fixed entropy field.
    bands = [(147, 192, '1.04', '.013', 8),
             (192, 225, '1', '0', 4),
             (225, 260, '.9', '.016', 5)]
    for start, stop, kap, eth, step in bands:
        margins = []
        for left in range(start, stop, step):
            right = min(left+step, stop)
            x = F(454*(left+right), 200000)
            g = moments(x)[0]
            for end in (left, right):
                r = num(end)/1000
                h = num(kap)
                slope = add([h*r*r/3+(1-h)*num(eth)],
                            scale(k, h*h*(1-r*r)/6+(1-h)/3))
                upper = add(mul(j, slope), [g-num(x)*r])
                # Compare derivatives via the secants of the true trials.
                sec = add(mul(j, slope), scale(mul(w, power(j, 2)), -num(9)/70))
                assert smallest(add(sec, scale(low, 2))) > 0
                assert smallest(add([num('.026')], scale(slope, -1))) > 0
                for trial in (low, high):
                    margins.append(smallest(add(trial, scale(upper, -1))))
        assert min(margins)*100000 > 3*SCALE
        print("r in [%d,%d]/1000: %d comparisons, floor of minimum lower "
              "Bernstein bound in millionths = %d" %
              (start, stop, len(margins), min(margins)*10**6//SCALE))
    assert F(16-13, 1000) == F(3, 1000)
    assert F(2, 3)*F(192, 1000) == F(128, 1000)
    assert F(2, 3)*F(225, 1000) == F(150, 1000)
    print("Both slope tests pass throughout. Jump >= 0.003 in J, "
          "order cutoffs 0.128 and 0.150.")


def overlap(a, b):
    assert max(a.l, b.l) <= min(a.u, b.u)
    assert max(a.u-a.l, b.u-b.l)*10**18 < SCALE


def axis_control():
    # One biased neighbour. Condition on squared axial components u,v.
    # Interpolate the azimuth-averaged polynomial in v at six points.
    x, j0 = num('1.95'), num('6.88')
    g, mu = moments('1.95')
    r = (3*mu[1]-1)/2
    nodes = [num(i)/5 for i in range(6)]
    p = [ZERO]
    for idx, v in enumerate(nodes):
        basis = [ONE]
        for k, node in enumerate(nodes):
            if k != idx:
                basis = scale(mul(basis, [-node, ONE]), num(F(5, idx-k)))
        c0 = -j0*(ONE/3+r*(v-ONE/3))+3*x*mu[1]/2
        c1 = j0*v-3*x/2
        c2 = j0*(1-v)
        c3 = 4*j0*j0*v*(1-v)
        y = ZERO
        for t in range(2, 6):
            for i, j, k, z in multi(t, 4):
                if z % 2:
                    continue
                h = z//2
                a, b = j+h, k+h
                angle = num(F(comb(2*b, b), 4**b))
                val = sum(((-1)**l*comb(b, l))*mu[a+l] for l in range(b+1))
                y += c0**i*c1**j*c2**k*c3**h*angle*val/fact((i, j, k, z))
        p = add(p, scale(basis, y))
    q = add(p, scale(mul(p, p), -ONE/2))
    expected = g-x*r+j0*r*r/3+sum(t*m for t, m in zip(q, mu))/2
    overlap(expected, sum(lower('1.95', [ONE], [j0])))
    print("Biased one-neighbour angular check passes")


def pair_control():
    # Two uniform neighbours. Diagonalize their mean using their mutual
    # cosine u. Integrate each coefficient of J directly under two sphere laws.
    def df(k):
        return prod(range(1, 2*k, 2))
    p = {}
    for k in range(2, 6):
        for a, b, c in multi(k, 3):
            weight = F(df(a)*df(b)*df(c), df(k+1)*fact((a, b, c)))
            for i in range(a+1):
                for j in range(b+1):
                    v = weight*comb(a, i)*comb(b, j)
                    v *= F(1, 6)**(a+b-i-j)*F(-1, 3)**c*F(1, 2)**i*F(-1, 2)**j
                    p[k, i+j] = p.get((k, i+j), 0)+v
    q = dict(p)
    for (i, a), t in p.items():
        for (j, b), v in p.items():
            q[i+j, a+b] = q.get((i+j, a+b), 0)-t*v/2
    actual = lower('0', [ONE/2], [ZERO, ONE])
    for k in range(11):
        expected = sum(x/(2*(a+1)) for (j, a), x in q.items() if j == k and a % 2 == 0)
        overlap(actual[k], num(expected))
    print("Two-neighbour check passes for all eleven coefficients")


def controls():
    # One neighbour, isotropic. Y=t^2-1/3 by rotation.
    p = sum(sum(F(comb(j, i), 2*i+1)*F(-1, 3)**(j-i)
                for i in range(j+1))/factorial(j) for j in range(2, 6))
    overlap(sum(lower('0', [ONE], [ONE])), num((p-p*p/2)/2))

    # At zero drift the term linear in w is J^2 tr(Sigma^2)/4.
    for x in ('0', '1.95'):
        _, m = moments(x)
        r = (3*m[1]-1)/2
        t = num(6) if x == '0' else 3*num(x)/(2*r)
        a, b, c = 3*(m[2]-m[1]**2)/2, m[1]-m[2], (1-2*m[1]+m[2])/4
        overlap(lower(x, [ZERO, ONE], [t])[1], t*t*(a*a+2*b*b+2*c*c)/4)
    print("Scalar one-neighbour and both covariance checks pass")

    # Three dimensions. Enumerate closed walks of length at most six by counts.
    def returns(q):
        return sum(F(factorial(2*q), fact(a)**2*6**(2*q))
                   for a in multi(q, 3))
    assert [returns(q) for q in (1, 2, 3)] == [F(1, 6), F(90, 6**4), F(1860, 6**6)]
    kmin = num((F(1, 6)+sum(returns(q) for q in (1, 2, 3)))/2)
    t = num('6.8')
    g, r, _, _ = tensors('.95')
    assert (r-num('.192')).l > 0 and (r-num('.225')).u < 0
    ceiling = t*(r*r/3+kmin*(1-r*r)/6)+g-num('.95')*r
    assert (ceiling-num('.237')).l > 0
    for x in ('0', '1.95'):
        g, r, _, _ = tensors(x)
        trial_cap = t*t/35*(r*r+(1-r*r)/6)+(g-num(x)*r)/2
        assert (trial_cap-num('.221')).u < 0
    print("Negative control d=3: information upper > 0.237, "
          "both actual trials < 0.221 at J=6.8, r=G'(.95)")

    # Deliberately extrapolate the comparison polynomials, without claiming
    # the lattice estimate below its certified domain.
    w, j, k = setup(29)
    r, x = num('.208'), num('.208')*num('4.54')
    g = moments(F(208*454, 100000))[0]
    upper = sum(j)*(r*r/3+sum(k)*(1-r*r)/6)+g-x*r
    for h in ('0', '1.95'):
        assert (sum(lower(h, w, j))-upper).u < 0
    print("Negative control d=29: extrapolated central comparison fails")
    print("PASS: author arithmetic checks only")


if __name__ == "__main__":
    lattice()
    certificate()
    pair_control()
    axis_control()
    controls()
