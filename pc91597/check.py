"""Exact finite checks for PC-91597. Python 3.9+, standard library only."""

from fractions import Fraction as F
from math import comb, factorial


def require(test, detail):
    if not test:
        raise ValueError(detail)


def add(*polys):
    out = {}
    for poly in polys:
        for j, a in poly.items():
            out[j] = out.get(j, 0) + a
    return {j: a for j, a in out.items() if a}


def scale(p, a):
    return {j: a*b for j, b in p.items() if a*b}


def mul(p, q):
    return add(*({j+k: a*b for k, b in q.items()} for j, a in p.items()))


def integrate(p):
    return sum(a*F(2, j+1) for j, a in p.items() if j % 2 == 0)


def legendre_dd(n):
    # Rodrigues expansion, differentiated twice.
    out = {}
    for k in range(n+1):
        j = 2*k - n
        if j >= 2:
            out[j-2] = F((-1)**(n-k)*comb(n, k)*factorial(2*k),
                           2**n*factorial(n)*factorial(j-2))
    return out


def kernel(n):
    # [w^n](1-2xw+w^2)^(3/2), directly by the binomial theorem.
    out = {}
    coeff = F(1)
    for k in range(n+1):
        j = 2*k - n
        if j >= 0:
            out[j] = coeff*comb(k, j)*(-2)**j
        coeff *= (F(3, 2)-k)/(k+1)
    return out


def forward(change=0):
    weight = {0: 1, 2: -2, 4: 1}
    for n in range(4, 25):
        lam = n*(n-1)*(n-2)*(n-3)
        p = legendre_dd(n-2)
        k = mul(weight, p)
        require(kernel(n) == scale(k, F(3+change, lam)), "kernel scale")
        require(integrate(mul(k, p)) == F(2*lam, 2*n-3), "basis norm")


def window(r):
    return {2*i: (-1)**i*comb(r, i) for i in range(r+1)}


def inverse_coeffs(b):
    # Coefficients of the unnormalized ordinary Legendre basis.
    lo = max(0, min(b)-12)
    d = {}
    for j in range(lo, max(b)-3):
        d[j] = F(2*j+1, 12)*sum(
            (2*n-3)*((n-2)*(n-1)-j*(j+1))*a for n, a in b.items()
            if n >= j+4 and (n-j) % 2 == 0)
    return add(d)


def inverse(power=6):
    b = mul(window(power), {1: 2, 3: 1, 4: -2, 8: 3})
    mu = add(*(scale(legendre_dd(n-2), a*F(2*n-3, 6))
               for n, a in b.items() if n >= 4))
    for x in (-1, 1):
        require(sum(a*x**j for j, a in mu.items()) == 0, "endpoint")
    for n in range(25):
        require(integrate(mul(mu, kernel(n))) == b.get(n, 0), "inverse")
    d = inverse_coeffs(b)
    require(integrate(mul(mu, mu)) ==
            sum(a*a*F(2, 2*j+1) for j, a in d.items()), "inverse norm")


def leading(change=0):
    # Extract each cubic coefficient by a third difference, independently
    # of the leading-term summation formula. Include shifts outside support.
    out = {}
    for k in range(-12, 14, 2):
        def term(j):
            b = mul(window(6), {j+k: 1})
            return F(2*j+1, 12)*sum(
                a*(2*n-3)*((n-2)*(n-1)-j*(j+1))
                for n, a in b.items() if n >= j+4)
        seq = [term(20+j) for j in range(5)]
        for _ in range(3):
            seq = [b-a for a, b in zip(seq, seq[1:])]
        require(seq[0] == seq[1], "degree")
        if seq[0]:
            out[-k] = seq[0]/6
    require(out == scale(window(4), F(4+change, 3)), "leading symbol")


def norm_demo():
    # Cross-check (15) against exact finite projections. This example
    # replaces J by the test weight (1+x/3)^2 in (9).
    packet = {-1: -1, 0: 2, 2: 3, 3: -2}
    symbol = scale(mul(mul(window(4), packet),
                       {0: 1, 1: F(1, 6), -1: F(1, 6)}), F(4, 3))
    predicted = sum(a*a for a in symbol.values())
    last = 1
    for n in (100, 1000, 10000):
        b = mul(mul(window(6), packet), {n: 1})
        d = inverse_coeffs(b)
        # Multiply by (1+x/3) via the Legendre recurrence.
        e = add(d, *({j+1: a*F(j+1, 6*j+3), j-1: a*F(j, 6*j+3)}
                     for j, a in d.items()))
        exact = sum(a*a*F(2, 2*j+1) for j, a in e.items())/n**5
        error = abs(exact/predicted-1)
        require(error < last and error < F(60, n), "finite norm example")
        print(f"N={n:5d}  relative norm-squared error {float(error):.6e}")
        last = error


def inner(change=0):
    # On |z|=sigma use the coordinate u=z/sigma. Both sides are
    # Laurent lists. Multiply the real sine signal by i to stay rational.
    n = 31
    a = {-3: 2, -1: 1, 0: 3, 2: -2}
    left = mul(a, {n: 1})
    right = {-j: v for j, v in left.items()}
    signal = mul({1: 1, -1: -1}, add(left, right))
    shifted = mul(signal, {-n: 1})
    low = {k: v for k, v in shifted.items() if abs(k) <= 6}
    require(low == mul({1: 1, -1: -1+change}, a), "inner modulation")
    require(all(abs(k) < 2*n-6 for k in signal), "second harmonic")
    require(all(signal.get(-k) == -v for k, v in signal.items()), "reality")


def jets(sign=1):
    # Quadratic contribution to (19). Parameters here are algebraic
    # test inputs, not numerical estimates of the physical annulus.
    sigma, rho = F(1, 9), F(1, 3)
    z = -rho
    q0, q1, q2 = F(3, 5), F(-7, 3), F(11, 2)
    def second(n):
        # Coefficient of h^2 after scaling out S_N^2 and multiplying
        # by N^2. Use T(z+h)*(z+h)^(-N) as a difference of two powers.
        def one(k):
            return z**(-k)*(q2-k*q1/z+F(k*(k+1), 2)*q0/z**2)
        return sign*(-1)**(n+1)*rho**n*(one(n)-sigma**2*one(n+2))
    lead = (second(12)-2*second(11)+second(10))/2
    require(lead == -q0*(1-sigma**2/z**2)/(2*z**2), "jet sign")


def phase(step=F(1, 2)):
    for omega in (F(1, 7), F(3, 5), F(9, 10)):
        p = omega/(1+omega)
        require((1+omega)*p == omega, "exponential cancellation")
        require((1-p)*(1+omega)*step == F(1, 2), "half winding")


def main():
    forward()
    inverse()
    leading()
    print("Kernel and basis norms for n=4..24, inverse through n=24,")
    print("two endpoints and cubic coefficients for 13 shifts passed.")
    norm_demo()
    inner()
    jets()
    phase()
    print("Inner modulation, quadratic jet and phase identities passed.")
    mutations = [(forward, 1), (inverse, 5), (leading, 1),
                 (inner, 1), (jets, -1), (phase, F(1))]
    for test, arg in mutations:
        try:
            test(arg)
        except ValueError as exc:
            print(f"Rejected {test.__name__} mutation ({exc}).")
        else:
            raise RuntimeError(f"Mutation passed in {test.__name__}")
    print("All finite checks passed. The analytic argument needs review.")


if __name__ == "__main__":
    main()
