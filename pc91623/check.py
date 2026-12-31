"""Independent finite checks of identities in proof.md. Run with python -B check.py."""
from fractions import Fraction as F
from itertools import permutations
from math import comb, factorial, prod


def require(ok, name):
    if not ok:
        raise ValueError(name)


def arctan_bounds(q, n=20):
    terms = [F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n+1)]
    a = sum(terms[:-1])
    return sorted((a, a+terms[-1]))


def log4_bounds(n=26):
    # log 4 = 4 atanh(1/3). Bound the tail by a geometric majorant.
    a = sum(F(4, (2*j+1)*3**(2*j+1)) for j in range(n))
    return a, a+F(4, (2*n+1)*3**(2*n+1))*F(9, 8)


def zeta_bounds(s, n=64):
    # Euler transform of eta. The inner difference is the integral of
    # (1-x)^j against (-log x)^(s-1)/(s-1)! on [0,1], hence in [0,1].
    a = sum(sum(F((-1)**i * comb(j, i), (i+1)**s) for i in range(j+1))
            / 2**(j+1) for j in range(n))
    f = 1-F(1, 2**(s-1))
    return a/f, (a+F(1, 2**n))/f


def show_bounds(name, low, high, places=14):
    scale = 10**places
    i, j = int(low*scale), -((-high*scale)//1)
    require(0 < low < high and 0 < j-i <= 2, name+" width")
    def fixed(v):
        return f"{v//scale}.{v%scale:0{places}d}"
    print(f"{name} in [{fixed(i)}, {fixed(j)}]")


def constants():
    a, b = arctan_bounds(5)
    c, d = arctan_bounds(239)
    p, q = 16*a-4*d, 16*b-4*c  # Machin identity
    l, u = log4_bounds()
    z, Z = zeta_bounds(3)
    w, W = zeta_bounds(5)
    cl, ch = 45/(256*q**4), 45/(256*p**4)
    fl, fh = (l+2*z/q**2-15*W/p**4)/256, (u+2*Z/p**2-15*w/q**4)/256
    lo, hi = 45/(q**4*u+2*q**2*Z-15*w), 45/(p**4*l+2*p**2*z-15*W)
    require(max(lo, cl/fh) < min(hi, ch/fl), "ratio consistency")
    show_bounds("scalar CT", cl, ch)
    show_bounds("scalar F0 (quoted calibration)", fl, fh)
    show_bounds("scalar CT/F0", lo, hi)
    require(2*cl/fh > hi and ch/(2*fl) < lo, "Ward or MI rescaling")
    require(-fh < -fl < 0, "constant sign")
    print("PASS: wrong CT factor, missing half in MI, reversed F0 sign excluded")
    # Coefficient of x^2 y^2 in (1+x^2+y^2)^(-3/2), times 2! 2!.
    deriv = 4*F(-3, 2)*F(-5, 2)
    require(deriv == 15 and 4*F(3, 16)**2*deriv == F(135, 64), "OPE")
    print("PASS: transverse derivative 15 and leading coefficient 135/64 in units of c")


def cycles(p):
    seen = set()
    count = 0
    for v in range(len(p)):
        if v not in seen:
            count += 1
            while v not in seen:
                seen.add(v)
                v = p[v]
    return count


def determinants():
    # With 2l orthonormal creation labels, the squared determinant norm
    # divided by l! counts signed permutations weighted by species cycles.
    for l in range(1, 9):
        poly = [0]*(l+1)
        for p in permutations(range(l)):
            n = cycles(p)
            poly[n] += (-1)**(l-n)
        def value(m):
            return sum(b*m**j for j, b in enumerate(poly))
        # l+1 distinct points fix this degree-l polynomial.
        for m in range(l+1):
            require(value(m) == prod(m-j for j in range(l)), "cycle count")
        require(value(l) == factorial(l), "nonzero coefficient")
        if l >= 2:
            require(value(F(2*l-3, 2)) < 0, "fractional witness")
    print("PASS: determinant cycle polynomials for orders 1..8")
    print("PASS: negative norms at multiplicities 1/2, 3/2, ..., 13/2")


def parity():
    # In two qubits, |ij><kl| is invariant under the simultaneous sign
    # if i+j=k+l mod 2, and under independent signs if i=k and j=l.
    global_fixed = set()
    independent = set()
    for a in range(4):
        for b in range(4):
            if (a.bit_count()-b.bit_count()) % 2 == 0:
                global_fixed.add((a, b))
            if a == b:
                independent.add((a, b))
    xx = {(a, 3-a) for a in range(4)}
    require(len(global_fixed) == 8 and len(independent) == 4, "sign dimensions")
    require(xx <= global_fixed and xx.isdisjoint(independent), "odd product")
    print("PASS: finite sign analogy rejects equality of joint and independent invariants")


if __name__ == "__main__":
    constants()
    determinants()
    parity()
    print("Local arithmetic and finite examples only. No official checker.")
