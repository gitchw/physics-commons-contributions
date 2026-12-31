"""Rational enclosure of the signed first variation in Section 3. Python 3.9+."""
from math import comb, isqrt, lcm

D = 2**44
N = 32768
K = lcm(*range(1, 21))
Q = 10**32


def primitive(c):
    # c is the numerator of c/D. Returns coefficients for K D^5 F.
    a = [0] * 21
    for i in range(6):
        for j in range(10):
            n = 6 + i + j
            a[n] += ((-1)**(i+j) * comb(5, i) * comb(9, j)
                     * c**(5-i) * D**i * (K//n))
    return a


def value(a, k):
    # Exact K D^5 N^20 F(k/N).
    v = 0
    for j in range(20, -1, -1):
        v = v*k + a[j]*N**(20-j)
    return v


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def bracket():
    lo, hi = 0, D
    while hi-lo > 1:
        m = (hi+lo)//2
        if sum(primitive(m)) < 0:
            lo = m
        else:
            hi = m
    return lo, hi


def bound(lo, hi):
    a, b = primitive(lo), primitive(hi)
    require(0 < lo < hi < D and sum(a) < 0 <= sum(b), "invalid balance bracket")
    require(a[6] == K//6*lo**5 and a[20] == K//20*D**5, "primitive")
    require(value(b, N) == sum(b)*N**20, "endpoint")
    scale = K*D**5*N**20
    low = high = 0
    for i in range(N):
        j = i+1
        # The true primitive peaks at the balanced c. In a cell that
        # could contain c, F <= 1 by the pointwise integrand bound.
        fl = max(0, min(value(a, i), value(a, j)))
        fh = max(value(b, i), value(b, j)) if j*D <= lo*N or i*D >= hi*N else scale
        require(0 <= fl <= fh, "energy enclosure")
        yl = isqrt(fl*Q**2//scale)
        yh = isqrt(fh*Q**2//scale)+1
        pl = i**2 * (N-j)**4 * yl
        ph = j**2 * (N-i)**4 * yh
        tl, th = (i*D-hi*N)**3, (j*D-lo*N)**3
        low += min(pl*tl, ph*tl)
        high += max(pl*th, ph*th)
    return low, high, N**10 * D**3 * Q


def check(data):
    a, b, den = data
    require(den > 0 and a <= b and b < 0, "negative sign not certified")


def main():
    lo, hi = bracket()
    data = bound(lo, hi)
    check(data)
    a, b, den = data
    print(f"balance c in [{lo}, {hi}] / {D}")
    print(f"integral in [{a*10**15//den}, {-((-b)*10**15//den)}] / 10^15")
    print(f"negative sign certified on {N} cells")
    for name, test in [
        ("shifted bracket", lambda: bound(lo-2, hi-2)),
        ("reversed sign", lambda: check((-b, -a, den))),
        ("zero upper bound", lambda: check((a, 0, den))),
    ]:
        try:
            test()
        except ArithmeticError:
            print(f"negative test rejected: {name}")
        else:
            raise ArithmeticError(f"failed negative test: {name}")


if __name__ == "__main__":
    main()
