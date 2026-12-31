"""Finite consistency tests for proof.md, using the Python standard library."""
from fractions import Fraction as F
from itertools import combinations


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def weight(m):
    return abs(m) ** 3 - abs(m)


def skew(d):
    return all((1 - m) * d(m + 1) + (m + 2) * d(m) == 0
               for m in range(-4096, 4097))


def energy(correction):
    # Divide by pi and multiply by sqrt(N) before evaluating.
    for n in (2, 3, 4, 7, 16, 63, 128, 256):
        modes = sum(F(weight(2**j), 2**(3*j)) for j in range(1, n + 1))
        if modes != n - correction * (1 - F(1, 4**n)):
            return False
    return True


def zoom(inverse_weight):
    # Rational parametrization of the unit circle by tan(x/2).
    cases = 0
    for k in (4, 7, 13, 25):
        r = F(1, 2**k)
        p = (1 - r) / (1 + r)
        for t in (F(0), r/3, -r, 2*r, -3*r, F(1, 2), F(-1), F(4096)):
            x = (1-t*t)/(1+t*t)
            y = 2*t/(1+t*t)
            den = (1-p*x)**2 + (p*y)**2
            real = ((x-p)*(1-p*x)-p*y*y)/den
            imag = y*(1-p*p)/den
            u = t/r
            require((real, imag) == ((1-u*u)/(1+u*u), 2*u/(1+u*u)),
                    "angular zoom")
            # Direct derivative with respect to radial dilation at radius 1.
            derivative = (1-p*p)/den
            scale = r*(1+t*t)/(r*r+t*t)
            if derivative != (1/scale if inverse_weight else scale):
                return False
            for h in (r/11, -r/11, F(0)):
                a, b = x*(1+h), y*(1+h)
                num2 = (a-p)**2 + b*b
                den2 = (1-p*a)**2 + (p*b)**2
                require(num2-den2 == (1-p*p)*(a*a+b*b-1), "collar")
                cases += 1
    return cases == 96


def interaction(sign):
    # Finite supermodular set function with pair and triple interactions.
    # The bits indicate removed patches. Independent linear terms cancel.
    def value(mask):
        elems = [i for i in range(6) if mask & (1 << i)]
        linear = sum(i-4 for i in elems)
        pairs = sum((i+1)*(j+1) for i, j in combinations(elems, 2))
        triples = sum(i+j+k+1 for i, j, k in combinations(elems, 3))
        return 1 + linear + sign * (pairs + triples)

    values = [value(i) for i in range(64)]

    def cross(a, b):
        return values[a | b] + values[0] - values[a] - values[b]

    for a in range(64):
        for b in range(64):
            if a & b:
                continue
            if cross(a, b) < 0:
                return False
            for j in range(6):
                bit = 1 << j
                if not ((a | b) & bit) and cross(a | bit, b) < cross(a, b):
                    return False
    return True


def disk_order():
    # Use 3 < pi < 22/7, a geometric log series and integral bounds.
    n = 16
    log_lo = sum(F(2, (2*k+1)*3**(2*k+1)) for k in range(n))
    log_hi = log_lo + F(2, (2*n+1)*3**(2*n+1))*F(9, 8)
    z = sum(F(1, j**3) for j in range(1, n+1))
    zlo, zhi = z + F(1, 2*(n+1)**2), z + F(1, 2*n**2)
    scalar_lo = 4*3**2*log_lo - 6*zhi
    scalar_hi = 4*F(22, 7)**2*log_hi - 6*zlo
    dirac_lo = 4*3**2*log_lo + 6*zlo
    require(0 < scalar_lo < scalar_hi < dirac_lo, "disk denominators")


if __name__ == "__main__":
    require(skew(weight), "infinitesimal invariance")
    require(energy(F(1, 3)), "lacunary sum")
    require(zoom(False), "zoom")
    require(interaction(1), "interaction")
    disk_order()
    print("PASS 8193 adjacent-mode identities and 8 lacunary sums")
    print("PASS 32 rational angular/derivative checks and 96 collar identities")
    print("PASS interaction sign and nesting for all disjoint six-bit pairs")
    print("PASS scalar denominator and scalar/Dirac order by elementary bounds")
    require(not skew(lambda m: abs(m)**3), "missing first-harmonic term")
    require(not energy(F(1, 4)), "wrong geometric sum")
    require(not zoom(True), "inverse transport")
    require(not interaction(-1), "reversed supermodularity")
    print("PASS negative controls rejected: cubic only, wrong sum, inverse weight, reversed sign")
    print("Local algebraic checks only. No CFT finite parts or hypotheses are tested.")
