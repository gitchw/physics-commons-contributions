"""Small exact arithmetic checks for PC-6613. Python 3.9+."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, factorial, isqrt


def require(ok):
    if not ok:
        raise ValueError("test failed")


def negative(label, test):
    try:
        test()
    except ValueError:
        print("rejected:", label)
    else:
        raise ValueError("negative control accepted")


def prime(p):
    return p > 1 and all(p % j for j in range(2, isqrt(p) + 1))


def residues(k):
    return [r for r in range(1, (k + 1)//2) if gcd(k, r) == 1]


def field(k):
    for p in range(k+1, 2000, k):
        if prime(p):
            for z in range(2, p):
                if pow(z, k, p) == 1 and all(pow(z, j, p) != 1
                                             for j in range(1, k) if k % j == 0):
                    return p, z
    raise ValueError("no field")


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j * x * det([r[:j]+r[j+1:] for r in a[1:]])
               for j, x in enumerate(a[0]))


def cot(k, r, n):
    # cot(nt) divided by i
    p, z = field(k)
    w = pow(z, r*n, p)
    return (w+1)*pow(w-1, -1, p) % p


def weight(k, r, a):
    c = cot(k, r, 1)
    d = lambda b: c - b*cot(k, r, b)
    return -d(a)*d(k-a) % field(k)[0]


def diff(k, r, a):
    return (weight(k, r, a)-weight(k, 1, a)) % field(k)[0]


def minor(k, kind, outer=None, verbose=True):
    p, z = field(k)
    m = k//2

    def row(r):
        a, b = diff(k, r, m), diff(k, r, m-1)
        if kind == 'products':
            c = diff(k, r, m-2)
            return [a*b, a*c, b*c]
        if kind == 'outer':
            x = diff(k, r, outer)
            return [x*a, x*b]
        return [a, b]

    for rows in combinations(residues(k)[1:], 3 if kind == 'products' else 2):
        value = det([row(r) for r in rows]) % p
        if value:
            if verbose:
                print("minor", k, kind, outer, "p,z", p, z, "rows", rows, "det", value)
            return
    raise ValueError("no witness")


def rank_checks():
    minor(7, 'central')
    for k in (15, 21):
        # N>=12 and 5<=2N-k<=N-2
        for n in range(max(12, (k+6)//2), k-1):
            minor(k, 'outer', n)
    for k in (20, 24, 30):
        minor(k, 'products')
    require([k for k in range(14, 339) if k % 2 and len(residues(k)) < 7] == [15, 21])
    require([k for k in range(20, 163, 2) if len(residues(k)) < 5] == [20, 24, 30])
    require(min(len(residues(k)) for k in range(14, 73, 2)) >= 3)
    print("small totient lists checked")
    negative("three products at k=18 with only two difference rows",
             lambda: minor(18, 'products', verbose=False))


def forcing(k, r, h):
    # Coefficient of i*(-1)^r in G_k from the two terms of partial_V L3.
    p, _ = field(k)
    c = cot(k, r, 1)
    raw = paired = 0
    for a in h:
        b = k-a
        if b not in h:
            continue
        y = cot(k, r, a)
        raw -= b*(c-a*y)*(c+b*y)*h[a]*h[b]
        paired += weight(k, r, a)*h[a]*h[b]
    require((2*raw-k*paired) % p == 0)
    return raw*pow(k, -1, p) % p


def tail_checks():
    h = {a: a*a+3*a+5 for a in range(2, 13)}
    checks = 0
    for k in range(13, 25):
        p, _ = field(k)
        g = forcing(k, 1, h)
        for r in residues(k):
            t = forcing(k, r, h)
            delta = sum(diff(k, r, a)*h[a]*h[k-a] for a in h if k-a in h)
            require((2*(t-g)-delta) % p == 0)
            checks += 1
    print("ordered forcing and translated pair sums, N=12:", checks)
    k = 22
    p, _ = field(k)
    g = forcing(k, 1, h)
    require(g != 0)
    negative("ignore second-order tail at the anchor", lambda: require(g*g % p == 0))
    negative("reverse completion sign", lambda: require((2*g)**2 % p == 0))
    negative("retain anchor as a phase row", lambda: require(diff(k, 1, 11) != 0))


def series():
    # Cotangent by series division and by its differential equation.
    b = [F(1)]
    for j in range(1, 13):
        b.append(F((-1)**j, factorial(2*j)) -
                 sum(b[i]*F((-1)**(j-i), factorial(2*(j-i)+1)) for i in range(j)))
        require((2*j+1)*b[j] == -int(j == 1)-sum(b[i]*b[j-i] for i in range(1, j)))
        require(b[j] < 0)

    def q(j, n):
        return sum(b[i]*b[j+1-i]*(1-n**(2*i))*(1-n**(2*(j+1-i)))
                   for i in range(1, j+1))

    for n in range(2, 28):
        x = n*n
        require(q(1, n) == F((x-1)**2, 9))
        require(q(2, n) == F(2*(x-1)*(x*x-1), 135))
        # Direct W2 expansion from A^3 and A^4 U on f_n=f_-n=1.
        a = -F(2, 9)*(x-1)**2
        u = F(4+16*x, 9)*(x-1)**2
        require(-3*a/36 + (4*a+u)/120 == q(2, n))
        require(all(q(j, n)>0 for j in range(1, 13)))
    print("cotangent orders 1..12 and first curvature rows, n=2..27")
    negative("wrong derivative sign in U", lambda: require(
        -3*a/36 + (4*a+F(4-16*x, 9)*(x-1)**2)/120 == q(2, n)))


def phase_test(real_only=False):
    # Direct derivative of the cubic integrand modulo quadratic columns.
    # Use a finite field with a square root of -1 for signed Fourier data.
    p, n = 1009, 12
    require(prime(p))
    unit = next(a for a in range(p) if a*a % p == p-1)
    modes = list(range(2, n+1))
    signed = modes+[-a for a in modes]
    f = {a: (1+a*a + (0 if real_only else unit*(a**3 + a))) % p for a in signed}
    triples = [(a, b, -a-b) for a in signed for b in signed if -a-b in f]
    basis = {}
    for x in range(2, 50):
        if any(pow(x, a, p) == 1 for a in modes+[1]):
            continue

        def y(a):
            w = pow(x, a, p)
            return unit*(w+1)*pow(w-1, -1, p) % p

        c = y(1)
        d = {a: (c-a*y(a)) % p for a in signed}
        u = {a: d[a]*f[a] % p for a in signed}
        v = {a: -unit*y(a)*u[a] % p for a in signed}
        grad = {a: 0 for a in modes}
        for a, b, l in triples:
            # Six times the cubic. Differentiate each of its signed factors.
            t = (-c*u[a]*u[b]*u[l] - 3*u[a]*u[b]*f[l]
                 + 6*c*u[a]*v[b]*unit*l*f[l] - 3*l*l*v[a]*v[b]*f[l]) % p
            for h in (a, b, l):
                grad[abs(h)] += unit*t*(1 if h > 0 else -1)
        require(sum(a*grad[a] for a in modes) % p == 0)
        row = [d[a]**2 % p for a in modes]+[grad[a] % p for a in modes]
        for j in range(len(row)):
            if row[j] == 0:
                continue
            if j not in basis:
                inv = pow(row[j], -1, p)
                basis[j] = [e*inv % p for e in row]
                break
            row = [(a-row[j]*b) % p for a, b in zip(row, basis[j])]
    require(len(basis) == 2*n-3)
    print("direct quadratic and cubic phase rank, N=12 mod 1009:", len(basis))


if __name__ == "__main__":
    rank_checks()
    tail_checks()
    series()
    phase_test()
    negative("full phase rank on a reflection axis", lambda: phase_test(True))
    print("PASS (finite algebra only)")
