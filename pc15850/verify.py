"""Exact finite cross-checks for the quartic normalizer. Python 3.10+, stdlib.

All polynomial jets have total degree <= CAP. The analytic continuation and
the universal optimality statement in proof.md are proved without this script.
"""

from fractions import Fraction as F
from math import comb, factorial


class Failed(Exception):
    pass


def require(test, label):
    if not test:
        raise Failed(label)


def reject(name, label, operation):
    try:
        operation()
    except Failed as exc:
        if str(exc) != label:
            raise
        print("REJECT", name, "->", label)
    else:
        raise Failed("mutation escaped: " + name)


def arithmetic(radical=2, small=96):
    count = 0
    for i in range(-20, 21):
        for j in range(-20, 21):
            if i or j:
                require(i*i - radical*j*j != 0, "frequency norm")
                count += 1
    for r, d, b, e, k in [(F(1, 100), F(97, 100), small, F(99, 100), 190),
                           (F(1, 50), F(93, 100), 46, F(98, 100), 90)]:
        require(0 < d and d*d < 1 - 4*r, "sigma lower bound")
        require(4*r / (1+d)**2 < F(1, b), "b estimate")
        require(0 < e and e*e < 1 - F(1, b), "xi lower bound")
        require(1 / (b*(1+e)) < F(1, k), "xi estimate")
    # R*epsilon = 2 sqrt(2)/(3 pi). Use 3 < pi < 22/7.
    require(F(9, 32)**2 < 8 / (9*F(22, 7)**2) < F(8, 81) < F(3, 8)**2,
            "comparison examples")
    return count


def time_sign(sine_sign):
    # At positive time zero, initial displacement r=2 and momentum zero.
    # d/dtheta=(0,sine_sign*r), d/dA=(1/r,0), so the wedge is -sine_sign.
    r = F(2)
    require(-sine_sign*r*(1/r) == 1 and sine_sign*r == -r, "time orientation")


def boundary(factor=2):
    # epsilon=2. On the imaginary line the true boundary is 2u^2+2v=1.
    count = 0
    for j in range(1, 15):
        u = F(j, 20)
        v = (1-2*u*u) / factor
        require(v > 0 and -(u*u+v*v)/2 + u**4/2 == -F(1, 8), "singular energy")
        require(-u*u-v*v+2*u**4 < 0, "transverse crossing")
        count += 1
    return count


CAP = 16
N = CAP // 2
ONE = {(0, 0): F(1)}
x = {(1, 0): F(1)}
p = {(0, 1): F(1)}


def add(*terms):
    out = {}
    for poly in terms:
        for key, value in poly.items():
            out[key] = out.get(key, 0) + value
    return {k: v for k, v in out.items() if v}


def scale(poly, c):
    return {k: v*c for k, v in poly.items() if v*c}


def mul(*terms):
    out = ONE
    for poly in terms:
        prod = {}
        for (i, j), a in out.items():
            for (k, ell), b in poly.items():
                if i+j+k+ell <= CAP:
                    key = i+k, j+ell
                    prod[key] = prod.get(key, 0) + a*b
        out = {k: v for k, v in prod.items() if v}
    return out


def powers(poly, n):
    out = [ONE]
    for _ in range(n):
        out.append(mul(out[-1], poly))
    return out


def deriv(poly, axis):
    out = {}
    for key, c in poly.items():
        if key[axis]:
            indices = list(key)
            indices[axis] -= 1
            out[tuple(indices)] = c*key[axis]
    return out


def cutoff(poly, degree):
    return {k: v for k, v in poly.items() if sum(k) <= degree}


def raised(poly, exponent):
    """Binomial series for a jet with constant term 1."""
    require(poly.get((0, 0)) == 1, "unit series")
    base = add(poly, scale(ONE, -1))
    out = term = ONE
    for i in range(1, CAP+1):
        term = scale(mul(term, base), (exponent-i+1)/F(i))
        if not term:
            break
        out = add(out, term)
    return out


def moment(n):
    # Average of lambda^n, lambda=2*cos(alpha)^4, epsilon=1.
    return F(comb(4*n, 2*n), 8**n)


def root_coeff(n):
    return F((-1)**n * comb(2*n, n), 4**n)


def check_action(twist=F(3, 8)):
    # Independent radial solution J=E-c J^2 by Catalan numbers.
    a = [F(0)]
    for n in range(N):
        radial = F((-1)**n * comb(2*n, n), n+1) * moment(n) / 2**n
        integrated = root_coeff(n) * moment(n) * 2**n / (n+1)
        require(radial == integrated, "radial derivative")
        a.append(radial)
    # Compose the published Duffing energy jet B(A(E)) through E^4.
    coeff = [0, 1, twist, -F(17, 64), F(375, 1024)]
    series = {(i, 0): v for i, v in enumerate(a) if v}
    test = add(*(scale(u, coeff[n]) for n, u in enumerate(powers(series, 4))))
    require(cutoff(test, 4) == x, "known energy coefficients")


def map_checks(phase_sign=-1, shifted=0):
    # Compute in independent (x,p) before substituting x=x(q).
    X, T = mul(x, x), add(mul(x, x), mul(p, p))
    xx, tt = powers(X, N), powers(T, N)
    g = add(*(scale(xx[n], (-1)**n*moment(n)) for n in range(N+1)))
    D = add(*(scale(tt[n], root_coeff(n)*moment(n)) for n in range(N+1)))
    A_ratio = add(*(scale(tt[n], root_coeff(n)*moment(n)/(n+1))
                    for n in range(N+1)))
    # Expand the s integral in (6). The three indices correspond to the
    # inner square root, inner resolvent, and outer square root.
    terms = []
    for a in range(N):
        for b in range(N-a):
            for d in range(N-a-b):
                coeff = (phase_sign * root_coeff(a) * (-1)**b * root_coeff(d)
                         * moment(a+b+d+1) / (2*(a+b+1+shifted)))
                terms.append(scale(mul(x, p, tt[a+d], xx[b]), coeff))
    K = add(*terms)
    LK = add(mul(x, deriv(K, 1)), scale(mul(p, deriv(K, 0)), -1))
    require(LK == add(g, scale(D, -1)), "angular primitive")
    beta = mul(K, raised(D, -1))
    beta_power = powers(beta, N)
    cosine = add(*(scale(beta_power[n], F((-1)**(n//2), factorial(n)))
                   for n in range(0, N+1, 2)))
    sine = add(*(scale(beta_power[n], F((-1)**(n//2), factorial(n)))
                 for n in range(1, N+1, 2)))
    dilation = raised(A_ratio, F(1, 2))
    Q = mul(dilation, add(mul(x, cosine), scale(mul(p, sine), -1)))
    P = mul(dilation, add(mul(x, sine), mul(p, cosine)))
    require(add(mul(Q, Q), mul(P, P)) == mul(T, A_ratio), "action identity")

    # Reinterpret the first indeterminate as q. Substitute x(q) explicitly.
    xq = mul(x, raised(add(ONE, scale(X, F(1, 2))), F(1, 2)))
    xpowers = powers(xq, CAP)
    ppowers = powers(p, CAP)

    def original(poly):
        return add(*(scale(mul(xpowers[i], ppowers[j]), c)
                     for (i, j), c in poly.items()))

    degree = CAP - 2
    require(cutoff(mul(original(g), deriv(xq, 0)), degree) == ONE, "Jacobian density")
    Q, P = original(Q), original(P)
    determinant = add(mul(deriv(Q, 0), deriv(P, 1)),
                      scale(mul(deriv(Q, 1), deriv(P, 0)), -1))
    require(cutoff(determinant, degree) == ONE, "symplectic determinant")
    # Check (9) in the original variables, using the real product of
    # conjugate-coefficient polynomials, not pointwise complex conjugation.
    require(add(ONE, scale(original(T), 2)) ==
            add(mul(add(ONE, X), add(ONE, X)), scale(mul(p, p), 2)),
            "cut factorization")
    return len(Q), len(P)


def main():
    print("PASS integer norm sample", arithmetic(), "and both repaired root bounds")
    time_sign(-1)
    print("PASS positive-time harmonic orientation and", boundary(), "boundary crossings")
    check_action()
    print("PASS radial action through E^8 and inverse composition through E^4")
    sizes = map_checks()
    print("PASS primitive and action through degree 16, determinant through degree 14")
    print("PASS cut factorization and Cartesian Q,P jet term counts", *sizes)
    reject("resonant radical", "frequency norm", lambda: arithmetic(radical=1))
    reject("overstrong small-disc bound", "b estimate", lambda: arithmetic(small=100))
    reject("positive sine in positive time", "time orientation", lambda: time_sign(1))
    reject("shifted boundary", "singular energy", lambda: boundary(factor=3))
    reject("reversed twist", "known energy coefficients", lambda: check_action(-F(3, 8)))
    reject("reversed rotation", "angular primitive", lambda: map_checks(phase_sign=1))
    reject("incorrect s integration", "angular primitive", lambda: map_checks(shifted=1))
    print("PASS 7 mutation tests. These finite checks do not prove convergence.")


if __name__ == "__main__":
    main()
