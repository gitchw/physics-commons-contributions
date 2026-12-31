"""Exact local checks for PC-8607. Standard library only. Run with python -B verify.py."""
from fractions import Fraction as F
from itertools import product


class Poly:
    """Sparse polynomials over Q. Monomials are sorted strings of variables."""
    def __init__(self, value=0):
        if isinstance(value, Poly):
            self.a = value.a
        elif isinstance(value, dict):
            self.a = {m: c for m, c in value.items() if c}
        elif isinstance(value, str):
            self.a = {value: F(1)}
        else:
            self.a = {"": F(value)} if value else {}

    def __add__(self, other):
        d = self.a.copy()
        for m, c in Poly(other).a.items():
            d[m] = d.get(m, 0) + c
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.a.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        d = {}
        other = Poly(other)
        for m, c in self.a.items():
            for n, e in other.a.items():
                key = "".join(sorted(m + n))
                d[key] = d.get(key, 0) + c * e
        return Poly(d)

    __rmul__ = __mul__

    def __truediv__(self, n):
        return self * F(1, n)

    def __pow__(self, n):
        result = Poly(1)
        for _ in range(n):
            result = result * self
        return result


def zero(value, label):
    terms = Poly(value).a
    if terms:
        raise ValueError(f"{label} failed, sample residual {next(iter(terms.items()))}")


def reject(value, label):
    if not Poly(value).a:
        raise ValueError(f"mutation went undetected: {label}")
    print("REJECTED:", label)


# At r=1 and A_0=1 the coordinate metric is the identity. All powers
# survive in its first two jets. k=t here, not fixed to one.
b, t, P, Pr, U, Ur, f, fr, frr = map(Poly, "btPpUuFgh")
c = (b*b-1)/4
lam = 1+2*c
alpha = [c, c, (1+b)/2, (1-b)/2]
I = range(4)
triples = list(product(I, repeat=3))
quads = list(product(I, repeat=4))


def dg(k, i, j):
    return 2*alpha[i] if k == 0 and i == j else Poly()


def ddg(l, k, i, j):
    return dg(k, i, j)*(2*alpha[i]-1) if l == 0 else Poly()


# G[i,j,k] is Gamma^i_jk, dG[l,i,j,k] its l derivative.
G, dG, R = {}, {}, {}
for i, j, k in triples:
    G[i,j,k] = (dg(j,i,k)+dg(k,i,j)-dg(i,j,k))/2
    for l in I:
        dG[l,i,j,k] = ((ddg(l,j,i,k)+ddg(l,k,i,j)-ddg(l,i,j,k))/2
                       - dg(l,i,i)*G[i,j,k])
for i, j, k, l in quads:
    R[i,j,k,l] = dG[i,k,j,l]-dG[j,k,i,l]+sum(
        G[k,i,m]*G[m,j,l]-G[k,j,m]*G[m,i,l] for m in I)
for j, l in product(I, repeat=2):
    zero(sum(R[i,j,i,l] for i in I), "Ricci")
zero(R[0,1,0,1]-c, "radial sectional sign")
print("PASS: coordinate curvature jets, all 16 Ricci entries, sectional sign")


def mode(q, y, shear=1, curvature=-2):
    # fr, Pr and Ur denote t derivatives. Form (3) and ordinary first
    # derivatives in the orthonormal frame, then convert to coordinates.
    def matrix(p, v, w, u):
        z = Poly()
        return [[p,w,z,z], [w,v,z,z], [z,z,u,z], [z,z,z,-u]]

    h = matrix(P*q, (P+2*f)*q, shear*fr*y, U*q)
    dr = matrix(t*Pr*q, t*(Pr+2*fr)*q, shear*t*frr*y, t*Ur*q)
    dz = matrix(-t*P*y, -t*(P+2*f)*y, shear*t*fr*q, -t*U*y)
    cov = {}
    for a, i, j in triples:
        ordinary = (dr[i][j]+(alpha[i]+alpha[j])*h[i][j]
                    if a == 0 else dz[i][j] if a == 1 else Poly())
        cov[a,i,j] = ordinary-sum(G[m,a,i]*h[m][j]+G[m,a,j]*h[i][m] for m in I)
    div = [sum(cov[i,i,j] for i in I) for j in I]
    trace_d = [sum(cov[j,i,i] for i in I) for j in I]
    J = [div[j]-trace_d[j] for j in I]
    form = sum(v*v for v in cov.values()) + curvature*sum(
        R[i,k,j,l]*h[i][j]*h[k][l] for i,j,k,l in quads)
    return form-sum(div[j]**2+J[j]**2 for j in I), J


def integral(**kwargs):
    # Sum phase 0 and pi/2 to implement the normalized quadratic average.
    return mode(1, 0, **kwargs)[0]+mode(0, 1, **kwargs)[0]


# Differentiate the boundary primitive in (5) at r=1.
# d_0=-2 f cos, w=f' sin, w_z=k f' cos.
boundary_d = (4*(1-lam)*f*t*fr - 4*lam*fr*t*frr
              + 4*t*f*fr + 4*t*t*(fr*fr+f*frr))
target = 2*t*t*(Ur*Ur+U*U)+boundary_d
zero(integral()-target, "averaged action")
print("PASS: averaged first-derivative action equals (5) identically in nine indeterminates")

flux = -t*fr-2*c*f+P-b*U-t*Pr
zflux = t*frr+lam*fr+t*P
for q, y in [(1,0),(0,1)]:
    for value, prediction in zip(mode(q,y)[1], [flux*q, zflux*y, 0, 0]):
        zero(value-prediction, "scalar flux")
# Substitute t P'' = t P - b U' only after differentiating F.
flux_d = -lam*fr-t*frr-b*Ur-(t*P-b*Ur)
zero(flux_d+zflux, "stream equation")
zero(-2*c-lam+b*b, "inner flux")
zero(-2*(1-lam)-(b*b-1), "boundary sign")
print("PASS: scalar current, stream equation, matching flux, boundary b^2-1")
for x, expected in [(0,-1), (F(3,5),F(-16,25)), (1,0), (-1,0)]:
    zero(x*x-1-expected, "sample boundary")
print("PASS: b=0 gives -1, b=3/5 gives -16/25, |b|=1 gives 0 before profile cost")
reject(integral(curvature=2)-target, "reversed Riemann term")
reject(integral(shear=0)-target, "removed radial-angular component")
reject(-lam*fr-t*frr-b*Ur-(t*P+b*Ur)+zflux, "reversed source sign in (4)")
reject(-2*c-lam, "missing vertical matching term for general b")

# Check the complete constant-mode potential in (9), using the same
# coordinate curvature but all ten independent tensor entries.
H = [[Poly() for _ in I] for _ in I]
symbols = iter("ABCDEFGHIJ")
for i in I:
    for j in range(i, 4):
        H[i][j] = H[j][i] = Poly(next(symbols))
kinetic = Poly()
for a, i, j in triples:
    coord = (alpha[i]+alpha[j])*H[i][j] if a == 0 else Poly()
    kinetic += (coord-sum(G[m,a,i]*H[m][j]+G[m,a,j]*H[i][m] for m in I))**2
potential = -2*sum(R[i,k,j,l]*H[i][j]*H[k][l] for i,j,k,l in quads)
# At r=1, radial arc length is 1/(1+c). The Kasner powers
# in arc distance are alpha[i]/(1+c) for tangential i.
tangential = (1, 2, 3)
diagonal = 2*((1+c)*H[0][0]-sum(alpha[i]*H[i][i] for i in tangential))**2
radial = 2*sum((1+c+alpha[i])**2*H[0][i]**2 for i in tangential)
angular = 2*sum((alpha[i]-alpha[j])**2*H[i][j]**2
                for i in tangential for j in tangential if i < j)
zero(kinetic+potential-diagonal-radial-angular, "constant Fourier mode")
print("PASS: constant-mode sum of squares for ten independent entries")
reject(kinetic+potential-diagonal-angular, "omitted radial off-diagonal potential")
print("PASS: exact local identities and five negative controls")
print("Scope: algebra only. No geometric, analytic or official checker verdict.")
