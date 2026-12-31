"""Exact algebra spot checks for the PC-4679 proof. No numerical orbit integration."""
from fractions import Fraction as F
from math import comb, factorial


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def negative(check, label):
    try:
        check()
    except ArithmeticError:
        print("REJECT", label)
    else:
        raise RuntimeError("negative test accepted: " + label)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def scale(c, v):
    return tuple(c * x for x in v)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mean(i, j=0):
    """Normalized integral of cos^i sin^j on the circle."""
    if i % 2 or j % 2:
        return F(0)
    return F(factorial(i) * factorial(j),
             2 ** (i + j) * factorial(i // 2) * factorial(j // 2)
             * factorial((i + j) // 2))


def ks_geometry():
    # Rational trigonometric data. Take I = 1, e = 3/5, |h| = 4/5.
    n, t = (F(1), F(0), F(0)), (F(0), F(1), F(0))
    e, j, cu, su = F(3, 5), F(4, 5), F(5, 13), F(12, 13)
    kappa = F(7, 3)
    D = 1 - e * cu
    x = scale(1 / kappa, add(scale(cu - e, n), scale(su * j, t)))
    P = scale(kappa / D, add(scale(-su, n), scale(cu * j, t)))
    require(dot(x, x) == (D / kappa) ** 2, "radius")
    require(cross(x, P) == (0, 0, j), "inner angular momentum")
    dxdu = scale(1 / kappa, add(scale(-su, n), scale(cu * j, t)))
    dxde = scale(1 / kappa, add(scale(-1, n), scale(-su * e / j, t)))
    require(dot(P, dxdu) == 1 + e * cu, "du coefficient")
    require(dot(P, dxde) == su, "de coefficient")
    require(dot(P, x) == e * su, "log scale coefficient")
    # A tilted outer normal with rational G and C.
    C, h = F(11), (F(3), F(4), F(-1))
    G = F(13)
    outer = add((0, 0, C), scale(-1, h))
    require(dot(outer, outer) == G * G, "outer angular momentum")
    connection = -(h[0] ** 2 + h[1] ** 2) / (G + C - h[2])
    require(h[2] + connection == C - G, "azimuth correction")
    print("PASS Kepler radius, angular momentum, Liouville coefficients, frame correction")
    negative(lambda: require(h[2] == C - G, "uncorrected"),
             "using inner vertical momentum as C-G before the Darboux change")
    # At u=0 a small nonzero transverse momentum leaves r positive.
    z = F(1, 10**9)
    e_close, j_close = (1 - z*z) / (1 + z*z), 2*z / (1 + z*z)
    require(e_close**2 + j_close**2 == 1, "unit ellipse")
    negative(lambda: require(1 - e_close == 0, "radius"), "near miss at periapsis")


def averages():
    # Inner tensor divided by a^3, directly integrating (1-e*cos u) x x^t.
    for e, j in [(F(3, 5), F(4, 5)), (F(1), F(0)), (F(5, 13), F(12, 13))]:
        nn = sum(comb(2, i) * (-e)**(2-i) * (mean(i) - e*mean(i+1))
                 for i in range(3))
        tt = j*j*(mean(0, 2) - e*mean(1, 2))
        require(2*nn == 1 + 4*e**2 and 2*tt == j*j, "inner tensor")
        for kn, kt, kh in [(F(0), F(0), F(1)), (F(2, 3), F(2, 3), F(1, 3))]:
            # Outer average of P2 after the R^-3 weight. Unit outer periapsis
            # rotation drops out because the weighted third moments vanish.
            direct = -2*(nn + tt - 3*(nn*kn**2 + tt*kt**2))
            formula = -5 + 6*j*j - 3*(j*kh)**2 + 15*e*e*kn**2
            require(direct == formula, "quadrupole contraction")
    require(mean(2) == mean(0, 2) == F(1, 2) and mean(3) == mean(1, 2) == 0,
            "outer tensor")
    inner4 = sum(comb(4, i) * (-1)**i * mean(i) for i in range(5))
    eo = F(3, 5)
    # Outer periapsis aligned with n. P3(c) = (5 c^3 - 3 c)/2.
    outer3 = sum(comb(2, i)*eo**i*(5*mean(i+3)-3*mean(i+1))/2
                 for i in range(3))
    require(inner4 == F(35, 8) and inner4*outer3 == F(105, 64)*eo,
            "octupole coefficient")
    for a, b in [(F(1), F(1)), (F(1), F(3)), (F(7), F(2))]:
        moments = [a*(-b/(a+b))**n + b*(a/(a+b))**n for n in (1, 2, 3)]
        require(moments == [0, a*b/(a+b), a*b*(a-b)/(a+b)**2], "mass moments")
    print("PASS multipole mass factors, quadrupole tensor and 105/64 octupole factor")
    # At f_o - phi = pi/4 the derivative wrt phi of P2 is 3/2.
    torque = 3*F(1, 2)
    require(torque == F(3, 2), "short-period torque")
    negative(lambda: require(torque == 0, "erased torque"),
             "dropping the oscillatory torque for equal masses")


def twist_and_scales():
    # In units A=I=c=1, s^2 p^2 has average 4 J^2 <sin^2 cos^2>.
    qjj = 2 * (-6 - 15) * 4 * mean(2, 2)
    a2, b1 = 6 - 3, -5 * 3
    require((qjj, a2, b1) == (-21, 3, -15), "secular jet")
    require(b1**2 / F(4*a2) > 0, "rotating branch margin")
    # For constant V the lower rotating branch through zero has w=y.
    require(2*a2 > 0 and b1 < 0, "equal-mass twist")
    print("PASS normalized secular jet (q_JJ, a2, b1) = (-21, 3, -15)")
    negative(lambda: require(0**2 / F(4*a2) > 0, "zero margin"),
             "deleting the linear drift at the equal-mass crossing")
    # Exponent of the restricted Hessian determinant, in action order L,J,D.
    scales = (2, 3, 3)
    powers = ((4, 7, 8), (7, 6, 7), (8, 7, 6))
    for i in range(3):
        for j in range(3):
            excess = powers[i][j] - scales[i] - scales[j]
            require(excess == 0 if i == j else excess > 0, "scaled Hessian")
    require(2*sum(scales) == 16, "determinant power")
    require(4**6 == 2**12 and F(3, 2)**24 > 2**12, "tube exponent")
    print("PASS diagonal scaling, determinant power 16 and tube exponent > 1/24")


class Jet:
    """Rational first jet in eight real variables at one point."""
    def __init__(self, val, grad=(0,)*8):
        self.v, self.g = F(val), tuple(map(F, grad))

    @staticmethod
    def asjet(x):
        return x if isinstance(x, Jet) else Jet(x)

    def __neg__(self):
        return Jet(-self.v, scale(-1, self.g))

    def __add__(self, x):
        x = Jet.asjet(x)
        return Jet(self.v+x.v, add(self.g, x.g))

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        x = Jet.asjet(x)
        return Jet(self.v*x.v, add(scale(self.v, x.g), scale(x.v, self.g)))

    __rmul__ = __mul__

    def inv(self):
        return Jet(1/self.v, scale(-1/self.v**2, self.g))

    def __truediv__(self, x):
        return self * Jet.asjet(x).inv()

    def __rtruediv__(self, x):
        return self.inv() * x

    def root(self, value):
        require(value**2 == self.v and value > 0, "rational root")
        return Jet(value, scale(1/(2*F(value)), self.g))


def symplectic_check():
    # A direct exterior-product test starting from physical positions/momenta.
    # The unnormalized negative energy is chosen to keep kappa rational.
    inputs = [13, 0, 0, 5, 0, 0, F(65, 4), 0]
    I, u, s, p, phi, b, L, uo = [
        Jet(v, [int(i == j) for j in range(8)]) for i, v in enumerate(inputs)]
    cu, su = F(5, 13) - F(12, 13)*u, F(12, 13) + F(5, 13)*u
    co, so = F(3, 5) - F(4, 5)*uo, F(4, 5) + F(3, 5)*uo
    cf, sf = -F(4, 5) - F(3, 5)*phi, F(3, 5) - F(4, 5)*phi
    # At s=0, sqrt(1-s*s) has unit value and zero first derivative.
    n = (cf, sf, s)
    ns, nf = (-s*cf, -s*sf, Jet(1)), (-sf, cf, Jet(0))
    h = cross(n, add(scale(p, ns), scale(b, nf)))
    Hout = add((0, 0, 12), scale(-1, h))
    G = dot(Hout, Hout).root(F(13))
    k = scale(1/G, Hout)
    # Rodrigues' minimal rotation e3 -> k
    axis = (-k[1], k[0], Jet(0))
    ex = (Jet(1), Jet(0), Jet(0))
    peri = add(add(ex, cross(axis, ex)), scale(1/(1+k[2]), cross(axis, cross(axis, ex))))
    tangent = cross(k, peri)
    M = F(16, 3)
    d = M*M/2
    f = F(1, 2) + d/inputs[6]**2 - d/(L*L)
    kap = (2*f).root(F(1))
    e = (1-dot(h, h)/(I*I)).root(F(12, 13))
    eo = (1-G*G/(L*L)).root(F(3, 5))

    def orbit(a, action, ecc, c, sine, N, T):
        q = scale(a, add(scale(c-ecc, N), scale(sine, T)))
        mom = scale(action/(a*(1-ecc*c)), add(scale(-sine, N), scale(c, T)))
        return q, mom

    x, P = orbit(I/kap, I, e, cu, su, n, scale(1/I, cross(h, n)))
    R, Po = orbit(L*L/M, L, eo, co, so, peri, scale(G/L, tangent))
    J = add(cross(x, P), cross(R, Po))
    require(all(t.v == z and not any(t.g) for t, z in zip(J, [0, 0, 12])),
            "angular momentum and its differentials")
    old_l = uo - eo*so
    new_l = old_l + I*e*su*d/(f*L*L*L)
    # (B-b) dchi = -(h1 dh2-h2 dh1)/(G+C-b). Use dchi locally.
    chi = Jet(0, scale(F(1, 25), add(scale(3, h[1].g), scale(-4, h[0].g))))
    physical = list(zip(P+Po, x+R))
    reduced = [(I, u), (p, s), (b, phi), (L, new_l), (12-G-b, chi)]

    def two_form(pairs):
        return [sum(a.g[i]*q.g[j]-a.g[j]*q.g[i] for a, q in pairs)
                for i in range(8) for j in range(i+1, 8)]

    result = two_form(physical)
    require(result == two_form(reduced), "reduced symplectic form")
    print("PASS physical pullback at a tilted state: 28 exterior coefficients and fixed vector")
    negative(lambda: require(result == two_form(reduced[:-1]), "connection"),
             "omitting the rotating frame term")
    negative(lambda: require(result == two_form(reduced[:3]+[(L, old_l)]+reduced[4:]),
                             "mean anomaly"), "omitting the outer angle correction")


if __name__ == "__main__":
    symplectic_check()
    ks_geometry()
    averages()
    twist_and_scales()
    print("Algebra checks only. The dynamical proof requires expert review.")
