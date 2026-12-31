"""Finite checks of coefficients, projections and countertests. Python 3.9+."""
from fractions import Fraction as F
from itertools import product
from math import cos, sin, sqrt, pi, fsum
import cmath


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def close(a, b, label):
    check(abs(a - b) < 2e-10 * (1 + abs(b)), label)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def covariance():
    # Start with the FOUR-index stress tensor, using a unit noise prefactor.
    I = range(3)
    stress = {(i, j, l, m): int(i == l and j == m)
              + int(i == m and j == l) - F(2, 3)*int(i == j and l == m)
              for i, j, l, m in product(I, repeat=4)}
    for K in (0, 1, 2, 3):
        total = F(0)
        for k in product(range(-K, K+1), repeat=3):
            d = dot(k, k)
            if d == 0:
                continue
            P = [[int(i == j) - F(k[i]*k[j], d) for j in I] for i in I]
            C = [[sum(k[j]*k[m]*stress[i, j, l, m]
                      for j, m in product(I, repeat=2)) for l in I] for i in I]
            for i, j in product(I, repeat=2):
                val = sum(P[i][s]*C[s][t]*P[t][j] for s, t in product(I, repeat=2))
                check(val == d*P[i][j], "stress projection")
                if i == j:
                    total += val/2
        # Unit noise prefactor means theta*nu = 1/2.
        check(total == K*(K+1)*(2*K+1)**3, "Ito power")
        print(f"stress contraction K={K}  Ito power={total}")


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def unit(a):
    return tuple(x / sqrt(dot(a, a)) for x in a)


def gradient_projection():
    # Direct quadrature of all 52 real gradient fields on the K=1 cube.
    # With nu=1 the basis gradient norms are the diagonal of L.
    basis = []
    for k in product(range(-1, 2), repeat=3):
        if k <= (0, 0, 0):
            continue
        e = unit(cross(k, (1, 0, 0) if k[1:] != (0, 0) else (0, 1, 0)))
        for b in (e, unit(cross(k, e))):
            outer = tuple(sqrt(2)*y*z for y in b for z in k)
            for trig in (cos, sin):
                basis.append((k, outer, trig))
    check(len(basis) == 52, "real dimension")
    coeff = [((11*i + 3) % 17 - 8)/23 for i in range(len(basis))]
    n = 9
    D = [dot(k, k) for k, _, _ in basis]
    checks = ("zero", "constant", "signed", "out-of-band")
    traces = [0.0]*4
    masses = [0.0]*4
    Hx = [[0.0]*len(basis) for _ in checks]
    for j in product(range(n), repeat=3):
        r = tuple(2*pi*z/n for z in j)
        weights = (0., 1., .25 + cos(r[0]) - sin(r[1]), cos(3*r[0]))
        grad = [tuple(t*trig(dot(k, r)) for t in outer) for k, outer, trig in basis]
        u = [dot(coeff, col) for col in zip(*grad)]
        tr = sum(dot(g, g) for g in grad)
        close(tr, sum(D), "pointwise Ito correction")
        products = [dot(g, u) for g in grad]
        for l, a in enumerate(weights):
            masses[l] += a*a*dot(u, u)/n**3
            traces[l] += a*tr/n**3
            for i, v in enumerate(products):
                Hx[l][i] += a*v/n**3
    for j, label in enumerate(checks):
        close(traces[j], (0, 1, .25, 0)[j]*sum(D), "weighted divergence")
        projected = sum(y*y/d for y, d in zip(Hx[j], D))
        check(projected <= masses[j]+1e-10, "gradient cost")
        if j < 2:
            close(projected, masses[j], "constant equality")
        else:
            check(projected < masses[j]-.01, "strict projection")
        if j == 3:
            close(projected, 0, "orthogonal frequencies")
        print(f"gradient {label}  projected={projected:.8f}  raw={masses[j]:.8f}")


def likelihood():
    # Independent density ratio for one Gaussian increment with frozen drift.
    theta, step = F(3, 7), F(1, 29)
    D, x = (2, 5), (F(3, 4), F(-2, 5))
    H = ((F(3, 7), F(-1, 3)), (F(-1, 3), F(2, 3)))
    y = [dot(row, x) for row in H]
    delta = (F(1, 8), F(7, 11))
    drift = [-D[0]*x[0]-x[1], -D[1]*x[1]+x[0]]
    new = [b + 2*v for b, v in zip(drift, y)]

    def log_kernel(b):
        return -sum((z-step*m)**2/(4*theta*d*step)
                    for z, m, d in zip(delta, b, D))

    linear = sum((z-step*b)*v/d for z, b, v, d in zip(delta, drift, y, D))
    cost = step*sum(v*v/d for v, d in zip(y, D))
    check(theta*(log_kernel(new)-log_kernel(drift)) == linear-cost, "Gaussian tilt")
    check(linear+cost != linear-cost, "reject wrong cost sign")

    def jac(t):
        return ((1+t*(2*H[0][0]-D[0]))*(1+t*(2*H[1][1]-D[1]))
                - t*t*(2*H[0][1]-1)*(2*H[1][0]+1))
    rate = (jac(step)-jac(-step))/(2*step)
    check(rate == 2*(H[0][0]+H[1][1])-sum(D), "volume derivative")
    print(f"Gaussian increment and volume derivative exact  divergence={rate}")


def cutoff_sign():
    # A 3D field independent of x3. Compute the projected drift from raw
    # samples by a 2D DFT. Obtain the energy flux separately in physical space.
    n = 13
    pts = [(2*pi*i/n, 2*pi*j/n) for i, j in product(range(n), repeat=2)]
    u, conv, pressure = [], [], []
    for x, y in pts:
        a, b = sin(x), sin(x+y)
        c, d = cos(x), cos(x+y)
        v = (-b, a+b)
        jac = ((-d, -d), (c+d, d))
        u.append(v)
        conv.append(tuple(dot(row, v) for row in jac))
        # Solve Delta p = -tr((grad u)^2) with zero spatial mean.
        p = -cos(y)-cos(2*x+y)/5
        close(cos(y)+cos(2*x+y), -sum(jac[i][j]*jac[j][i]
              for i, j in product(range(2), repeat=2)), "Poisson equation")
        pressure.append(p)
    for K in (1, 2):
        drift = [[0., 0.] for _ in pts]
        for k in product(range(-K, K+1), repeat=2):
            if k == (0, 0):
                continue
            phase = [cmath.exp(1j*dot(k, p)) for p in pts]
            raw = [sum(a*z.conjugate() for a, z in zip(col, phase))/n**2
                   for col in zip(*conv)]
            for j in range(2):
                projected = raw[j]-k[j]*dot(raw, k)/dot(k, k)
                for row, z in zip(drift, phase):
                    row[j] -= (projected*z).real
        for s in (0, 1, -1):
            weak = fsum(-(1+s*cos(x))*dot(v, dv)
                        -s*sin(x)*v[0]*(dot(v, v)/2+p)
                        for (x, _), v, dv, p in zip(pts, u, drift, pressure))/n**2
            # At K=1 the missing projected mode is (-1/10,1/5) sin(2x+y).
            expected = F(-3*s, 40) if K == 1 else F(0)
            close(weak, float(expected), "local balance sign")
            if expected:
                check(abs(weak) > .07 and weak*float(expected) > 0, "nonzero leakage")
            print(f"cutoff K={K}  test=1{ s:+d}cos(x)  drift defect={expected}")


def harmonic():
    # Maximize the two-cell linear-minus-quadratic expression directly.
    # Grid spacing 1/60 includes the optimizers in the positive test cases.
    J = F(1)
    cases = (("flat", (J, J), True), ("mixed", (F(3, 4), F(3, 2)), True),
             ("loss", (2*J, 3*J), True), ("mean-only", (F(1, 2), F(3, 2)), False),
             ("dry", (0*J, 2*J), False))
    for label, rho, accept in cases:
        optimum = sum(max(J*(2*a-1)-r*a*a for a in (F(i, 60) for i in range(-60, 181)))
                      for r in rho)/2
        check((optimum <= 0) == accept, "tilt grid test")
        check(sum(rho) >= 2*J, "all pass global test")
        if accept:
            check(sum(max(J-r, 0)**2 for r in rho) <= J*(sum(rho)-2*J),
                  "negative-part budget")
        if label == "mixed":
            check(min(rho) < J and optimum == 0, "signed excess at equality")
        print(f"two cells {label}  maximum on grid={optimum}  accepted={accept}")



def path_tests():
    # Equal path probabilities. The two labels can be separated by bounded
    # continuous functions of one coordinate times a radial cutoff.
    labels = (-1, 1)
    remainder = (F(1, 3), F(-1, 3))
    check(sum(remainder) == 0 and dot(labels, remainder)/2 == -F(1, 3),
          "unconditional cancellation is insufficient")
    # One observed velocity and two equiprobable unresolved outcomes.
    # On two equal cells take J=1. Conditional averaging eliminates a
    # sign-flipping error while keeping the reciprocal constraint.
    raw = ((F(3, 4), F(3, 2)), (F(3, 2), F(3, 4)))
    mean = tuple(sum(col)/2 for col in zip(*raw))
    defects = (F(1, 8), F(1, 8))
    for cell in range(2):
        errors = [r[cell]-1-defects[cell] for r in raw]
        check(sum(errors) == 0 and min(abs(x) for x in errors) > 0,
              "conditional cancellation without vanishing")
    check(sum(1/r for r in mean)/2 == F(8, 9), "conditional harmonic bound")
    print("path tests reject mean-only cancellation and permit conditional cancellation")


def moving_point():
    for power, regular in ((1, True), (.5, True), (.25, False)):
        ratios = []
        for n in (64, 256, 1024, 4096):
            h = 1/n
            # Use the actual diameters of a monotone trajectory t**power.
            ratios.append(fsum((min(1, (i+1)*h)**power -
                                max(0, (i-1)*h)**power+h)**6
                               for i in range(n+1)) / h**2)
        check((ratios[-1] < ratios[0]) == regular, "mesh factor boundary")
        print(f"mesh t^{power}  scaled diameter sum {ratios[0]:.6g} -> {ratios[-1]:.6g}")
    # Signed point pair annihilates time-only tests, yet fails on 1-cos(x).
    charges = (1, -1)
    check(sum(charges) == 0 and dot(charges, (0, 2)) == -2, "two-point obstruction")
    # A derivative of a point mass also annihilates constants.
    check(-cos(0) < 0, "derivative acting on 1+sin(x)")
    print("two-point and derivative distributions reject a global-only argument")


if __name__ == "__main__":
    covariance()
    gradient_projection()
    likelihood()
    cutoff_sign()
    harmonic()
    path_tests()
    moving_point()
    print("PASS finite diagnostics only. No stochastic limit or PDE theorem is certified.")
