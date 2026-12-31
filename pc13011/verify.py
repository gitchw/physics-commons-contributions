#!/usr/bin/env python3
"""Small local checks for the end-parameter paper. Standard library only."""

from fractions import Fraction as F
from itertools import product
from math import exp, log, sqrt

D = range(4)
ZERO = F(0)


def require(ok):
    if not ok:
        raise AssertionError("Local regression failed")


def diagonal_ricci(g, dg, ddg):
    """Coordinate Christoffel symbols and derivatives, then contract Riemann.

    g[i] is g_ii. Indices after i in dg and ddg are derivative indices.
    This routine knows nothing about the vacuum equations or the weights.
    """
    def numerator(k, i, j, d):
        return ((d[j][i] if k == j else ZERO)
                + (d[i][j] if k == i else ZERO)
                - (d[i][k] if i == j else ZERO))

    G = {(k, i, j): numerator(k, i, j, dg) / (2 * g[k])
         for k, i, j in product(D, repeat=3)}

    def deriv(l, k, i, j):
        d = [ddg[s][l] for s in D]
        return (numerator(k, i, j, d) / 2 - G[k, i, j] * dg[k][l]) / g[k]

    def curvature(k, i, l, j):
        return (deriv(l, k, j, i) - deriv(j, k, l, i)
                + sum(G[k, l, s] * G[s, j, i] - G[k, j, s] * G[s, l, i]
                      for s in D))

    ric = [sum(curvature(k, i, k, j) for k in D)
           for i, j in product(D, repeat=2)]
    return ric, [curvature(i, j, i, j) for i in D for j in D if i < j]


def blank():
    return ([[ZERO for _ in D] for _ in D],
            [[[ZERO for _ in D] for _ in D] for _ in D])


def weyl(r, u, v, h, j, defect=ZERO):
    # General compatible jets of f, with u=f_r, v=f_z, h=f_rr, j=f_rz.
    f = [u, v]
    ff = [[h, j], [j, -h-u/r]]
    k = [r*(u*u-v*v), 2*r*u*v]
    kk = [[(u*u-v*v)*(l == 0) + 2*r*(u*ff[0][l]-v*ff[1][l])
           for l in range(2)],
          [2*u*v*(l == 0) + 2*r*(ff[0][l]*v+u*ff[1][l])
           for l in range(2)]]
    require(kk[0][1] == kk[1][0])
    kk[0][0] += defect
    # Arbitrary positive values at the point, log lengths from (11).
    g = [F(7), F(7), F(3), 5*r*r]
    dg, ddg = blank()
    for i in D:
        def length_deriv(s, b, logr):
            return (b-s, b-s, s, logr-s)[i]
        L = [length_deriv(f[p], k[p], F(p == 0)/r) for p in range(2)]
        for p, q in product(range(2), repeat=2):
            H = length_deriv(ff[p][q], kk[p][q], -F(p == q == 0)/(r*r))
            dg[i][p] = 2*g[i]*L[p]
            ddg[i][p][q] = 2*g[i]*(H+2*L[p]*L[q])
    return diagonal_ricci(g, dg, ddg)[0]


def kasner(p):
    # At t=1 use only the diagonal metric t^(2p), differentiated twice.
    g = [F(1)]*4
    dg, ddg = blank()
    for i, b in enumerate(p, 1):
        dg[i][0] = 2*b
        ddg[i][0][0] = 2*b*(2*b-1)
    return diagonal_ricci(g, dg, ddg)


def corners():
    for x, y, h_r, h_z in [(F(2), F(3), F(1, 4), F(-2)),
                            (F(1, 20), F(3), F(1), F(2, 3)),
                            (F(7), F(1, 50), F(-1, 7), F(9))]:
        s = x*x+y*y
        def gradient(u, v):
            dr, dz = x*y*(u*u-v*v), 2*x*y*u*v
            return y*dr+x*dz, x*dr-y*dz
        p, q = y/(x*s), 1/s
        a, b = gradient(p, q)
        require((a, b) == (1/x-x/s, -y/s))
        c, d = gradient(h_r, h_z)
        e, f = gradient(p+h_r, q+h_z)
        require((e-a-c, f-b-d) == (2*y*h_r, -2*y*h_z))


def torus():
    # Direct squared norms, t = R^7 gives weights (-2,3,6)/7.
    def norm(v, R):
        x, y, z = v
        return (x/R**2)**2 + (y*R**3)**2 + (z*R**6)**2
    def good(x, y, z):
        return x+2*y-z, y+3*z, z
    def bad(x, y, z):
        return x, y+2*x, z
    def distort(R, matrix):
        R = F(R)
        worst = ZERO
        for a, b, c in product((-1, 0, 1), repeat=3):
            if not (a or b or c):
                continue
            v = (a*R**2, b/R**3, c/R**6)
            worst = max(worst, abs(norm(matrix(*v), R)/norm(v, R)-1))
        return worst
    require(distort(16, good) < distort(4, good)/30)
    require(distort(16, bad) > 1000*distort(4, bad))
    # Same shear between equal-weight directions stays visible.
    for R in (2, 16):
        require(F((3*R**2)**2+(R**2)**2, R**4) == 10)
    # Integral twist change, tested without a rational-independence assumption.
    xi = (F(1, 3), F(1, 5))
    xp = (xi[0]+2*xi[1]-1, xi[1]+1)
    def coords(v, twist):
        a, b, c = v
        return (a, b+twist[0]*a, c+twist[1]*a)
    for v in product((-2, 0, 1), repeat=3):
        z, x, y = v
        m = (z, z+x+2*y, y-z)
        l, n, o = coords(v, xi)
        require(coords(m, xp) == (l, n+2*o, o))
    require(coords((1, -xi[0], -xi[1]), xp)[1:] != (0, 0))


def log_model():
    # Numerically integrate arclength with v=u^2, then invert by bisection.
    def time(w, K, a):
        n = 512
        step = sqrt(w)/n
        def integrand(i):
            x = i*step
            return 2*K*x*x*exp(a*x*x)
        return step*(integrand(n)+sum((2 if i%2 == 0 else 4)*integrand(i)
                                     for i in range(1, n)))/3
    def invert(t, K, a):
        lo, hi = 0.0, 50.0
        require(time(hi, K, a) > t)
        for _ in range(46):
            mid = (lo+hi)/2
            if time(mid, K, a) < t:
                lo = mid
            else:
                hi = mid
        return (lo+hi)/2
    for w in (10, 20, 35):
        t = time(w, 1, 1)
        w2 = invert(t, 2, 1)
        # Same limiting central ratio, but a nonvanishing w difference.
        require(0.6 < w-w2 < log(2.0))
        require(abs(invert(t, 1, 1)-w) < 1.e-9)
        require(invert(t, 1, 2)/w < 0.6)
    # Cover with projected lattice index d and central index e.
    for d, e in [(2, 1), (2, 2), (6, 3)]:
        t0 = time(4, 1, 1)
        m = F(d, e)
        factor = e*sqrt(d)
        K = factor*factor/float(m)
        mu = d*e
        t1 = time(4/e**2, K, mu/float(m))
        require(abs(t0/t1-1) < 1.e-10)
        require(d % e == 0)


def quotient_checks():
    # Work in universal angular coordinates. Check the entire angular basis.
    def tau(v):
        return v[0]+1, -v[1], -v[2]
    def move(v, i):
        return tuple(x+int(j == i) for j, x in enumerate(v))
    p = (F(1, 7), F(2, 5), F(-1, 3))
    require(tau(tau(p)) == (p[0]+2, p[1], p[2]))
    for i in (1, 2):
        require(tau(move(p, i)) != move(tau(p), i))
        require(move(tau(move(p, i)), i) == tau(p))
    for sign, expected in [((-1, -1), 0), ((1, 1), 2), ((1, -1), 1)]:
        fixed = [tuple(s*x for s, x in zip(sign, e)) == e for e in [(1, 0), (0, 1)]]
        require(sum(fixed) == expected)
        require((sign[0]*sign[1] == 1) == (expected != 1))


def main():
    jets = [(2, 1, 3, -2, 7), (1, 0, 0, 2, 3), (7, -5, 1, 4, -3),
            (3, F(7, 11), F(-1, 4), F(2, 5), F(4, 7))]
    for jet in jets:
        args = list(map(F, jet))
        require(not any(weyl(*args)))
        require(any(weyl(*args, defect=F(1, 2))))
    print("PASS  Weyl coordinate Ricci: 4 exact jets, 4 perturbed Hessians rejected")
    corners()
    print("PASS  corner derivatives: ordinary point and both near-axis limits sampled")
    for num, den in [(1, 2), (1, 3), (7, 8), (1, 100), (99, 100), (0, 1), (1, 1)]:
        a = F(num, den)
        d = a*(1-a)
        triple = tuple(i/(1-d) for i in (-d, a, 1-a))
        ric, entries = kasner(triple)
        require(not any(ric))
        if a in (0, 1):
            require(not any(entries))
        else:
            require(all(entries))
            require(entries == entries[::-1])
            require(len(set(entries[:3])) == (2 if a == F(1, 2) else 3))
    require(any(kasner((F(-1, 3), F(2, 3), F(3, 4)))[0]))
    print("PASS  Kasner curvature: 5 invertible, 2 flat boundaries, 1 invalid rejected")
    print("PASS  complementary planes agree, repeated pair and simple spectra distinguished")
    quotient_checks()
    print("PASS  quotient: square translation, noncommutation, angular invariants and controls")
    torus()
    print("PASS  direct norm and twist tests: lower-weight shear, reverse, tied weights, marking")
    log_model()
    print("PASS  log arclength: matched inputs, changed K or a, finite cover rescaling")
    print("Local checks only. No machine verdict for the geometric theorems.")


if __name__ == "__main__":
    main()
