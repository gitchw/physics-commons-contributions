"""Local consistency checks for proof.md. No numerical PDE claim."""
from fractions import Fraction as F
from math import cosh, log, pi, sin, tanh


def require(value, msg):
    if not value:
        raise ValueError(msg)


def reject(label, function, *args):
    try:
        function(*args)
    except ValueError as e:
        print("REJECT", label, "-", e)
        return
    raise RuntimeError("unexpected acceptance: " + label)


def spectral(p):
    # Multiply the lower bound on ||b_1||^2 and the upper bound
    # on ||D||^2 by 2*pi^4, using sum_{n>=2} n^-2 <= 3/4.
    require(0 <= p <= 1 and p > 3 * (1-p), "no strict slice margin")


def rates(s, cutoff):
    # Powers of delta, with s standing for the exponent on the strip width.
    flux = F(1, 2) - F(3, 2)*s
    moments = F(1, 4) - F(5, 4)*s
    require(flux >= moments, "current error dominates")
    middle = moments - s
    exact_sq = min(s, s/3, middle)
    defect = min(s/2, middle, 2-2*s)
    require(exact_sq/4 >= F(1, 144), "insufficient core rate")
    require(defect/2 >= F(1, 48), "insufficient residual rate")
    require(cutoff < F(1, 48), "k times radius need not vanish")
    require(F(1, 288) < exact_sq/4, "annulus error too large")
    return exact_sq/4, defect/2, F(1, 48)-cutoff


def orientation(sign):
    # In (11), grad G = J v - t v. Check (J grad G).v < 0.
    for x, z in [(2, 3), (0, 1), (-1, 5)]:
        for t in [F(-7, 3), F(0), F(9)]:
            gx, gz = -sign*z-t*x, sign*x-t*z
            require(-gz*x + gx*z == -x*x-z*z, "wrong conjugate sign")


def kernel(factor):
    # Independent transverse sine expansion for P e_n:
    # int_0^1 sqrt(2) sin(m*pi*x) B_n(x) dx
    # = 2 sqrt(2) m / [pi (m^2+n^2)] for odd m and zero for even m.
    # Bound the omitted sum by 8/(pi^2 M) with room for rounding.
    M = 20000
    for n in [1, 2, 5, 12]:
        k = pi*n
        c = tanh(k/2)/k + factor/cosh(k/2)**2
        partial = sum(8*m*m/(pi*pi*(m*m+n*n)**2)
                      for m in range(1, M+1, 2))
        require(-1e-11 <= c-partial <= 8/(pi*pi*M)+1e-11,
                "side kernel coefficient outside tail allowance")


def log_series():
    # Dirichlet tail bound for the cosine series of -log(2 sin(t/2)).
    N = 5000
    for z, s in [(0.01, 0.02), (0.4, 0.35), (0.1, 0.92)]:
        u, v = pi*(z+s)/2, pi*abs(z-s)/2
        value = sum(2*sin(n*pi*z)*sin(n*pi*s)/(pi*n)
                    for n in range(1, N+1))
        bound = (1/sin(u)+1/sin(v))/(pi*(N+1))
        require(abs(value-log(sin(u)/sin(v))/pi) <= bound+1e-11,
                "logarithmic kernel normalization mismatch")


if __name__ == "__main__":
    print("PC-15048 local checks only. No official checker or existence test.")
    spectral(F(751, 1000))
    reject("slice threshold equality", spectral, F(3, 4))
    orientation(1)
    reject("reverse rotation", orientation, -1)
    kernel(0.5)
    reject("doubled kernel term", kernel, 1.0)
    log_series()
    a, b, margin = rates(F(1, 12), F(1, 60))
    print("Rates in A: core", a, "residual", b, "cutoff margin", margin)
    reject("overly narrow strip", rates, F(1, 8), F(1, 60))
    reject("overly fast mode growth", rates, F(1, 12), F(1, 40))
    print("PASS: slice, conjugate, two kernel comparisons, powers, 5 negatives.")
