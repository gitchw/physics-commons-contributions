"""Exact checks for PC-5899. Standard library only. Run with python -B verify.py."""
from fractions import Fraction as F
from math import comb


def require(test, name):
    if not test:
        raise ArithmeticError(name)
    print("PASS", name)


class Poly(dict):
    """Sparse integer Laurent polynomials in r,z. Pairs of integers index powers."""
    def __init__(self, values):
        super().__init__((k, v) for k, v in values.items() if v)

    def __add__(self, other):
        p = dict(self)
        for k, v in other.items():
            p[k] = p.get(k, 0) + v
        return Poly(p)

    def __neg__(self):
        return -1 * self

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly({k: other * v for k, v in self.items()})
        out = {}
        for (i, j), a in self.items():
            for (k, l), b in other.items():
                key = i + k, j + l
                out[key] = out.get(key, 0) + a*b
        return Poly(out)

    __rmul__ = __mul__

    def dr(self):
        return Poly({(i-1, j): i*v for (i, j), v in self.items()})

    def dz(self):
        return Poly({(i, j-1): j*v for (i, j), v in self.items()})

    def value(self, x, y):
        return sum(c * x**i * y**j for (i, j), c in self.items())

    def ball(self):
        # Integral against r dr dz over the meridian of the unit ball.
        value = F(0)
        for (i, j), v in self.items():
            if i < 0 or j < 0 or i % 2:
                raise ValueError("unsupported monomial")
            if j % 2 == 0:
                n = (i+2)//2
                for h in range(n+1):
                    value += F(2*v*(-1)**h*comb(n, h), (i+2)*(j+2*h+1))
        return value


one, r, z, ir = [Poly({k: 1}) for k in [(0, 0), (1, 0), (0, 1), (-1, 0)]]


def lap(f):
    return f.dr().dr() + ir*f.dr() + f.dz().dz()


def polynomial_tests():
    f = one - r*r - z*z
    psi = r*r*z*f*f
    a, q = -ir*psi.dz(), ir*psi.dr()
    swirl = r*f
    require(bool(swirl), "nonzero swirl")
    require(a == r*f*(-f + 4*z*z) and q == 2*z*f*(f - 2*r*r)
            and swirl == r*f, "zero trace by the common sphere factor")
    require(not (a.dr() + ir*a + q.dz()), "incompressibility")
    tangent = z*q.dr() - r*q.dz()
    require(tangent == 2*r*(3*r*r - 3*z*z - one)*f,
            "tangential derivative vanishes on the sphere")
    require(q.dr().value(F(3, 5), F(4, 5)) != 0,
            "negative control rejects zero trace of uncorrected axial shear")
    w = a.dz() - q.dr()
    require(w == 4*r*z*(7*one - 9*r*r - 9*z*z), "azimuthal vorticity")
    nr, nz = a*a.dr()+q*a.dz(), a*q.dr()+q*q.dz()
    cr, cz = -(a*q).dz(), (a*q).dr()+ir*a*q
    require(nr+cr == a*(a.dr()-q.dz()) and nz+cz == 2*a*q.dr(),
            "curl cancellation in (12)")
    require(nz+cz != a*q.dr(), "negative control rejects missing factor two")
    require(nr.dz()-nz.dr() == a*w.dr()+q*w.dz()-a*ir*w,
            "curl transport and stretching signs")
    pi = 8*z*z - 4*r*r
    pr, pz = pi.dr(), pi.dz()
    la, lq = lap(a)-ir*ir*a, lap(q)
    normal = r*(la-pr)+z*(lq-pz)
    require(not lap(pi) and normal == 36*(r*r-2*z*z)*f,
            "harmonic Stokes pressure and normal trace")
    require((cr*pr + cz*pz).ball() == 0, "curl is orthogonal to pressure")
    raw = (-nr*la - nz*lq).ball()
    pressure = (nr*pr + nz*pz).ball()
    require(raw == (-a*ir*w*w).ball() == F(-4096, 61425),
            "unprojected work / (2 pi) = " + str(raw))
    require(pressure == (8*a*a - 16*q*q).ball() == F(-4096, 27027),
            "pressure work / (2 pi) = " + str(pressure))
    require(raw != raw + pressure, "negative control rejects omitted pressure")
    require(raw != (a*ir*w*w).ball(), "negative control rejects reversed stretching")
    require(bool((swirl*swirl*ir).dz()),
            "nonzero axial variation of centrifugal term")


def scale_tests():
    # Discrete amplitude/area model of one group in section 8. Constant
    # factors are set to one. These are bookkeeping checks, not PDE data.
    for j in range(1, 17):
        R = F(1, 2**(4*j))
        widths = [R / (32*2**i) for i in range(1, j+1)]
        weak2 = max(sum((w/h)**2 for w in widths if w <= h) for h in widths)
        strong2 = sum((1/h)**2 * h*h for h in widths)
        require_group = (weak2 < F(4, 3) and strong2 == j
                         and sum(widths) < R/2 and 2**j * R * 4**j == F(1, 2**j))
        if not require_group:
            raise ArithmeticError("group " + str(j))
    require(strong2 == 16 and weak2 < 2, "16 group scales and dissipation exponents")
    require(strong2 > 10*weak2, "negative control rejects identifying strong and weak squares")
    # Huang comparison. Suppress fixed constants in the level-set bounds.
    # For h=R/2 the p-th power of h^(1-3/p) times the weak norm
    # to the p-th power equals N * 2^(3-p) in this model.
    for j in range(1, 17):
        R = F(1, 2**(4*j))
        h, N = R/2, 2**j
        for p in (3, 4, 7, 12):
            value = h**(p-3) * R**(-p) * N * R**3
            if value != N * F(1, 2**(p-3)):
                raise ArithmeticError("short window")
    print("PASS inward weak norm window exponents for 64 scale and exponent pairs")
    # One group with a fixed speed coefficient A and c=1.
    A = 10
    for n in range(1, 17):
        M = A * 2**(4*n) // 2
        lengths = [F(1, 2**(4*j)) for j in range(1, n+1)]
        lower = sum(R**2/2 * min(M**2, (A/(2*R))**2) for R in lengths)
        if lower != n * F(A*A, 8):
            raise ArithmeticError("reverse comparison")
    print("PASS one-group logarithmic lower sum at 16 cutoffs")
    # At a hitting level W=M, the excess in (16) is bounded via (17).
    for k in range(51):
        for M in range(1, 25):
            if (k*k - min(k*k, M*M))*M*M > k**4:
                raise ArithmeticError("cutoff")
    print("PASS truncated time inequality on 1224 integer pairs")


if __name__ == "__main__":
    polynomial_tests()
    scale_tests()
    print("Scope: exact examples and algebra only. Expert review required.")
