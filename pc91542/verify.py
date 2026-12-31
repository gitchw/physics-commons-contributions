"""Offline exact checks for the finite calculations in proof.md. Python 3.9+."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
import sys


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def parts(n, cap):
    if not n:
        yield ()
    for i in range(min(n, cap), 1, -1):
        for rest in parts(n-i, i):
            yield (i,) + rest


def gram(c, n):
    @lru_cache(None)
    def ev(word):
        if not word:
            return F(1)
        if word[0] <= 1 or word[-1] >= -1:
            return F(0)
        i = next(i for i, m in enumerate(word) if m <= 0) - 1
        p, q = word[i:i+2]
        a, b = word[:i], word[i+2:]
        return (ev(a+(q, p)+b) + (p-q)*ev(a+(p+q,)+b)
                + (F(c*p*(p*p-1), 12)*ev(a+b) if p+q == 0 else 0))
    basis = list(parts(n, n))
    return [[ev(tuple(reversed(p))+tuple(-a for a in q)) for q in basis]
            for p in basis]


def vacuum(c, d, N):
    def overlap(w):
        r, n = 1, sum(w)
        for m in w:
            r *= n-m+(m-1)*d
            n -= m
        return F(r)

    def entry(n):
        rhs = [overlap(p) for p in parts(n, n)]
        mat = [row+[x] for row, x in zip(gram(c, n), rhs)]
        for i, row in enumerate(mat):
            require(row[i] > 0, 'Gram pivot')
            mat[i] = [x/row[i] for x in row]
            for j, other in enumerate(mat):
                if j != i:
                    mat[j] = [x-other[i]*v for x, v in zip(other, mat[i])]
        return sum((x*row[-1] for x, row in zip(rhs, mat)), F(0))
    return [entry(i) for i in range(N+1)]


def to_t(z):
    # t^j = z^(2j) (1-z)^(-j)
    rem = z.copy()
    a = [rem[0]]
    for j in range(1, len(z)//2+1):
        require(not rem[2*j-1], 'odd residual')
        x = rem[2*j]
        a.append(x)
        for n in range(2*j, len(z)):
            rem[n] -= x*comb(n-j-1, j-1)
    return a


def fock_gram(rank, n):
    # Independent integer-c oscillator model. Key entries are (colour, frequency).
    def create(m, poly):
        out = {}
        def add(key, a):
            k = tuple(sorted(key))
            out[k] = out.get(k, 0) + a
        for key, a in poly.items():
            for i, (colour, r) in enumerate(key):
                add(key[:i]+key[i+1:]+((colour, r+m),), a*r)
            for colour in range(rank):
                for r in range(1, m):
                    add(key+((colour, r), (colour, m-r)), a*F(1, 2))
        return out

    def vec(part):
        p = {(): F(1)}
        for m in reversed(part):
            p = create(m, p)
        return p

    def norm(key):
        v = 1
        for x in set(key):
            k = key.count(x)
            v *= factorial(k)*x[1]**k
        return v

    def dot(p, q):
        return sum(a*q[key]*norm(key) for key, a in p.items() if key in q)

    vs = [vec(part) for part in parts(n, n)]
    return [[dot(p, q) for q in vs] for p in vs]


def evaluate(poly, x):
    return sum(a*x**i for i, a in enumerate(poly))


def shifted(poly, s):
    return [sum(a*comb(i, k)*s**(i-k) for i, a in enumerate(poly) if i >= k)
            for k in range(len(poly))]


# Ascending order in c. These are the tested identities, not inputs to the Gram calculation.
CASES = {
    1: (10, [10, -1], [0, 22, 5]),
    2: (44, [176, -4], [0, 22, 5]),
    3: (100, [-56856, 192162, 8829, -108], [0, -1496, 2498, 953, 70]),
    4: (87, [-1540992, 110671552, 50074608, -1788824, 20736, -80],
        [0, -206448, -12820, 706096, 274897, 31025, 1050])
}


def identity(d, num, den):
    N = max(4, 2*d)
    # A product of the even-level Gram determinants clears denominators.
    # Each term has degree at most the sum of the lengths of all basis words.
    degree = sum(len(p) for n in range(2, N+1, 2) for p in parts(n, n))
    tests = degree + max(len(den), len(num))
    for c in range(2, tests+2):
        z = vacuum(c, d, N)
        a = to_t(z)
        value = a[N//2] + (a[2] if d == 3 else 0)
        require(value*evaluate(den, c) == evaluate(num, c), 'rational identity')
        require(a[2] == F(d*d*(10*d*d+4*d-4-c), c*(5*c+22)), 'level four')
        require(z[3] == z[2] == F(2*d*d, c), 'stress descendants')
    return tests


def signs(d, s, num, den):
    u, v = shifted(num, s), shifted(den, s)
    require(min(v) > 0, 'denominator')
    require((u[0] == 0 if d <= 2 else u[0] < 0) and max(u[1:]) < 0,
            'numerator threshold')
    return u


def binomial_power(a, r):
    if r < 0:
        return 0
    if a >= 0:
        return (-1)**r * comb(a, r)
    return comb(-a+r-1, r)


def crossed(d, j, k, jacobian=True):
    # [x^k](1+x)(1-x)^(2d-2j-1)
    a = 2*d-2*j-1
    return binomial_power(a, k) + jacobian*binomial_power(a, k-1)


def crossing(D, jacobian=True):
    count = 0
    for d in range(1, D+1):
        for j in range(1, 2*d+1):
            # Use each basis polynomial t^l, including nonsingular low powers.
            for l in range(2*d+1):
                val = sum(crossed(d, j, k, jacobian) *
                          binomial_power(2*l-2*d, l-j-k)
                          for k in range(l-j+1))
                require(val == (l == j), 'change of variable')
                count += 1
        for n in range(2*d+1):
            weights = [max(2, d)] if d == 1 or d%2 == 0 else [d-1, d]
            w = sum(crossed(d, j, 2*d-j-n) for j in weights)
            require(w >= 0 and (n or w > 0), 'crossed positivity')
    return count


def radial(J, normalization=16):
    for j in range(1, J+1):
        total = F(0)
        for m in range(1, j+1):
            # Coefficient of r^(2m) from the normalized stress family, d^2/c=1.
            n = 2*m
            R = F(48*n, n*n-1)
            w = F((-1)**(j-m)*m*comb(2*j, j-m), j*normalization**j)
            total += R*w
        require(total == F((-1)**(j-1)*12, j*(2*j+1)*comb(2*j, j)),
                'radial transform')
        require(comb(2*j, j)**2*(2*j+1) <= 16**j, 'binomial bound')


def determinants():
    # Certify nonsingularity on c>=10 without consulting a determinant formula.
    def det(mat):
        ret = F(1)
        for i, row in enumerate(mat):
            require(row[i] > 0, 'determinant pivot')
            ret *= row[i]
            for j in range(i+1, len(mat)):
                factor = mat[j][i]/row[i]
                mat[j] = [x-factor*y for x, y in zip(mat[j], row)]
        return ret
    for n in range(2, 9):
        degree = sum(len(w) for w in parts(n, n))
        vals = [det(gram(10+i, n)) for i in range(degree+1)]
        # Newton interpolation in x=c-10. basis = binom(x,k).
        coeffs = [F(0)]*(degree+1)
        basis = [F(1)]
        for k in range(degree+1):
            for i, a in enumerate(basis):
                coeffs[i] += vals[0]*a
            basis = [(x-k*y)/(k+1) for x, y in zip([0]+basis, basis+[0])]
            vals = [y-x for x, y in zip(vals, vals[1:])]
        require(min(coeffs) > 0, 'vacuum determinant')


def radial_check():
    # Change z=4r/(1+r)^2 directly, using also odd z powers.
    for d in range(2, 7):
        N = 2*d
        harmonic = sum(F(1, m) for m in range(1, N+1))
        c = 8192*d**3*N  # at least the sufficient threshold
        z = vacuum(c, d, N)
        a = to_t(z)
        require((a[d] if d%2 == 0 else a[d]+a[d-1]) < 0, 'combined sign')
        R = [sum(4**i*z[i]*binomial_power(-2*i, n-i)*(-1)**(n-i)
                 for i in range(n+1)) for n in range(N+1)]
        require(R[0] == 1 and not any(R[1::2]), 'radial parity')
        Y = max(n*R[n] for n in range(2, N+1, 2))
        for n in range(2, N+1, 2):
            single = F(48*n*d*d, n*n-1)
            rhs = single
            for m in range(2, n):
                if m%2:
                    term = (n-m-1)*(n-m)*R[n-m-1]
                else:
                    term = (n-m+2*m*d)**2*R[n-m]
                rhs += F(12, m**3-m)*term
            require((c-12*n*n)*R[n] <= rhs, 'mode inequality')
            require(0 <= n*(c*R[n]-single) <= 640*d*d*harmonic*Y, 'remainder')
        for j in range(1, d+1):
            s = sum((-1)**(j-m)*m*comb(2*j, j-m)*R[2*m] for m in range(1, j+1))
            require(a[j] == s/(j*16**j), 'two radial expansions')


def reject(label, target, f):
    try:
        f()
    except ValueError as e:
        require(str(e) == target, 'unexpected failure')
        print('REJECT', label, '-', e)
        return
    raise ValueError('accepted mutation: '+label)


def main():
    print('PC-91542 | local exact arithmetic | no official checker')
    for c in (2, 3):
        for n in range(2, 9):
            require(gram(c, n) == fock_gram(c, n), 'free boson Gram matrix')
    print('PASS independent free boson Grams: c=2,3 levels 2..8')
    determinants()
    print('PASS vacuum determinant polynomials: levels 2..8, c >= 10')
    for d, (s, u, v) in CASES.items():
        tests = identity(d, u, v)
        print('PASS d=%d: %d interpolation points, c >= %d, shifted numerator' %
              (d, tests, s), signs(d, s, u, v))
    print('PASS crossed basis identities:', crossing(20))
    radial_check()
    print('PASS direct vs radial expansion and mode estimates: d=2..6, c=16384*d^4')
    radial(80)
    print('PASS stress coefficient and binomial inequality: j=1..80')
    # The sign certificate fails immediately below the integer endpoints for d=3,4.
    for d in (3, 4):
        s, u, v = CASES[d]
        require(evaluate(u, s-1) > 0 and evaluate(v, s-1) > 0, 'edge case')
    print('PASS opposite vacuum signs at (d,c)=(3,99),(4,86)')
    s, u, v = CASES[4]
    reject('perturb level-eight numerator', 'rational identity',
           lambda: identity(4, [u[0]+1]+u[1:], v))
    reject('lower d=4 threshold to 86', 'numerator threshold',
           lambda: signs(4, 86, u, v))
    reject('omit crossed Jacobian factor', 'change of variable',
           lambda: crossing(4, False))
    reject('replace radial 16 by 8', 'radial transform', lambda: radial(3, 8))
    print('PASS finite checks only. The general estimates and CFT argument require review.')


if __name__ == '__main__':
    sys.stdout.reconfigure(newline='\n')
    main()
