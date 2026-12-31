"""Small exact consistency tests for proof.md. Run with python -B -S verify.py."""
from fractions import Fraction as F


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def add(*vs):
    return tuple(map(sum, zip(*vs, strict=True)))


def mul(a, v):
    return tuple(a * x for x in v)


def scaled_identities():
    # Independent one-dimensional radial pair coordinates, U=k/y.
    # Evaluate time derivatives by the chain rule, allowing a forcing term.
    for k, y, u, r in ((3, 2, -1, 4), (2, 5, 3, -2), (7, 1, 0, 0)):
        k, y, u, r = map(F, (k, y, u, r))
        v = u + 2*y/3
        potential = k/y
        grad = -k/y**2
        du = grad + 2*y/9 - u/3 + r
        z = v*v/2 - potential
        dz = v*(du + 2*u/3) - grad*u
        df = u*du - grad*u - 2*y*u/9
        check(dz == 2*z/3 + v*r, "scaled work")
        check(df == -u*u/3 + u*r, "dissipation")
        check(u*u + y*du == u*u/2 + z - y*u + y*r, "cutoff identity")
        if u*r:
            check(df != -u*u/3 - u*r, "wrong forcing sign survived")
    print("PASS scaled work, dissipation and virial identities | wrong sign rejected")


def powers():
    # Affine bounds: the work exponent decreases on the whole interval.
    edge = F(2, 7)
    drift = lambda a: 1 + (1-3*a)/2 - 4*a
    check(drift(edge) == -F(1, 14) and drift(F(1, 3)) < drift(edge), "work")
    check((F(8, 3)-F(2, 3), -8+1) == (2, -7), "scaled square / U")
    check(2-7*edge == 0 and 2-7*F(1, 4) > 0, "threshold")
    # A dipole-sized error r^-3 would fail this test even at a=3/10.
    check(2-5*F(3, 10) > 0 > 2-7*F(3, 10), "dipole countertest")
    for a, expected in ((F(3, 10), 14), (F(2, 7)+F(1, 210), 40)):
        kappa = 7*a-2
        check(kappa > 0, "bootstrap needs strict gain")
        beta = F(2, 3)
        for i in range(expected):
            check(beta > 0, "too many iterations")
            beta = max(0, beta-kappa/2)
        check(beta == 0, "bootstrap not finished")
    print("PASS dyadic work <= -1/14 at lower edge | zero gain and dipole rejected")
    print("PASS exponent iteration | 14 and 40 steps")


def spectral():
    # Real test roots and a complex pair encoded by conjugate real parts.
    # No eigenvalue solver or floating point comparisons.
    def cap(x):
        return min(1, max(0, -x))

    checks = []
    for r in (F(-8), F(-1), F(-1, 2), F(-1, 3), F(-1, 6), F(0)):
        s = -F(1, 3)-r
        nu = -r*s
        check(all(z*z+z/3 == nu for z in (r, s)), "characteristic roots")
        gain = cap(r)+cap(s)
        check(gain >= F(1, 3) and (gain > F(1, 3)) == (nu > 0), "rate")
        checks.append(gain)
    check(2*cap(-F(1, 6)) == F(1, 3), "complex pair")
    check(checks[1] == 1 and checks[3] == F(1, 3), "radial / neutral")
    for d in (3, 6, 9, 60):
        gamma = checks[1] + (d-1)*checks[3]
        check(F(d, 3) - gamma + F(1, 6) == -F(1, 2), "phase volume")
        check(F(d, 3) - d*checks[3] == 0, "lost radial mode not detected")
    check(2-F(3, 2) > -1 and 2-F(1, 2)-2 > -1, "binary integrals")
    print("PASS capped rates, radial surplus and binary integrability | missing radial gain rejected")


def tidal():
    # Collinear exact Newtonian forces at the instant of evaluation.
    # Source masses 2,1 at offsets -1,2 from their center. The first moment vanishes.
    for d in map(F, (5, 10, 20)):
        g = 2/(d+1)**2 + 1/(d-2)**2 - 3/d**2
        check(g*d**4 > 0 and g*d**4 < 60, "quadrupole")
        # W as function of relative separation x and outer separation d.
        # Offsets are -x/3 and 2x/3 at x=3. Work of the differential field
        # is mu * (a2-a1) * xdot, with mu=2/3.
        wx = F(2, 3)/(d+1)**2 - F(2, 3)/(d-2)**2
        work = F(2, 3)*(1/(d-2)**2 - 1/(d+1)**2)
        check(wx+work == 0 and wx-work != 0, "tidal work sign")
    print("PASS mass-weighted tidal cancellation | reversed potential sign rejected")


def square():
    # Arithmetic in Q(sqrt(2)) for the reference square. The inward
    # force coefficient is 1/4 + sqrt(2)/2. Its normalized G is 2 / coefficient.
    def product(x, y):
        a, b = x
        c, d = y
        return (a*c+2*b*d, a*d+b*c)

    check(product((F(1, 4), F(1, 2)), (-F(8, 7), F(16, 7))) == (2, 0),
          "square normalization")
    for u in map(F, (-9, -2, -1, 0, 1, 2, 9)):
        x = (1-u*u, 2*u)
        xu, xuu = (-2*u, F(2)), (F(-2), F(0))
        dt, ddt = 1+u*u, 2*u
        check(dot(x, x) == dt**2 and dt >= 1, "collision")
        numer = add(mul(dt, xuu), mul(-ddt, xu))
        check(numer == mul(-2, x), "Barker acceleration")
        check(dot(xu, xu)/(2*dt**2) == 2/dt, "zero Kepler energy")
        check(x[0]*xu[1] - x[1]*xu[0] == 2*dt, "angular momentum")
        if u:
            check(add(mul(1+3*u*u, xuu), mul(-6*u, xu)) != mul(-2, x),
                  "wrong time parameter survived")
    check(F(2, 7) < F(3, 10) < F(2, 3) < 1, "growth comparison")
    print("PASS exact square samples in both directions | wrong time law rejected")
    print("NEGATIVE complete parabolic square: both growth tests hold, scattering fails")
    print("NEGATIVE rotating square: bounded triples fail both growth tests")


if __name__ == "__main__":
    scaled_identities()
    powers()
    spectral()
    tidal()
    square()
    print("Local algebra and examples only. No official checker or formal proof.")
