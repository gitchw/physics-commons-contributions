"""Independent floating-point diagnostic, using the physical symmetric gauge."""
# Limit the numerical libraries in this optional diagnostic.
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.special import hyp1f1
from scipy.optimize import brentq

b = 3.8476
def residual(lam):
    a = (1-lam/b)/2
    return (1-b/2)*hyp1f1(a, 2, b/2) + b*a/2*hyp1f1(a+1, 3, b/2)

lam = brentq(residual, 1.7, 1.8, xtol=2e-15)
a = (1-lam/b)/2
t, weights = np.polynomial.legendre.leggauss(64)
t = (1+t[:, None])/2
z = np.sqrt(t) * np.exp(2j*np.pi*np.arange(128)/128)
x, y = z.real, z.imag
ratio = np.exp(b*(1-t)/4)/hyp1f1(a, 2, b/2)
f = ratio*hyp1f1(a, 2, b*t/2)
df = -b*f/4 + ratio*(b*a/4)*hyp1f1(a+1, 3, b*t/2)
def sample(coeff):
    h2 = sum(n*abs(v)**2 for n, v in coeff.items())
    coeff = {1: np.sqrt(1-h2), **coeff}
    w = sum(v*z**n for n, v in coeff.items())
    dw = sum(n*v*z**(n-1) for n, v in coeff.items())
    # The symmetric pullback differs from the torsion potential by
    # grad(phase). Here phase is the imaginary part of an analytic
    # polynomial and dphase is the complex derivative of that polynomial.
    dphase = b/2 * sum((n-k)*v*u.conjugate()*z**(n-k-1)
                       for n, v in coeff.items() for k, u in coeff.items() if n>k)
    u, dx, dy = f*z, f+2*x*z*df, 1j*f+2*y*z*df
    terms = [(3, 2.05-2.42*t+.86*t*t, -2.42+1.72*t),
             (-1, .70*t-.47*t*t, .70-.94*t), (4, 1.1-.8*t, -.8), (-2,.27-.09*t,-.09)]
    for j, p, dp in terms:
        v = coeff.get(1+abs(j-1), 0)
        r = z if j>0 else z.conj()
        if j<0:
            v = v.conjugate()
        u = u + v*r**abs(j)*p
        dx = dx + v*(abs(j)*r**(abs(j)-1)*p + r**abs(j)*dp*2*x)
        dy = dy + v*(1j*j*r**(abs(j)-1)*p + r**abs(j)*dp*2*y)
    dx = dx + 1j*dphase.imag*u
    dy = dy + 1j*dphase.real*u
    # Convert derivatives of exp(i phase) u to physical Cartesian
    # coordinates, omitting the common factor of modulus one.
    ux = (dw.real*dx - dw.imag*dy)/abs(dw)**2
    uy = (dw.imag*dx + dw.real*dy)/abs(dw)**2
    delta = (abs(-1j*ux+b*w.imag*u/2)**2+abs(-1j*uy-b*w.real*u/2)**2-lam*abs(u)**2)
    return weights @ (delta*abs(dw)**2).mean(axis=1)/2
print("b, lambda, disk excess", b, lam, sample({}))
for n in (3,4,5,6,20):
    def test(h):
        return sample({n: h*np.exp(0.73j)/np.sqrt(n)})/h**2
    print(n, "extrapolated coefficient", (4*test(.001)-test(.002))/3)
rng = np.random.default_rng(91566)
results = []
for _ in range(48):
    v = (rng.normal(size=7)+1j*rng.normal(size=7))/np.arange(1,8)
    v *= .0095/np.sqrt(np.arange(3,10) @ abs(v)**2)
    results.append(sample(dict(enumerate(v, 3)))/.0095**2)
print("48 mixed cases, scaled excess range", min(results), max(results))
