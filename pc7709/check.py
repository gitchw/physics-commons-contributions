"""Local diagnostics for PC-7709. No network, input files or output files."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS",
            "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as Fr
from math import ceil, exp, gcd, log, pi, sqrt
import sys

import numpy as np
import scipy
from scipy.integrate import cumulative_simpson, quad
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import expit, roots_genlaguerre


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def reject(label, condition):
    require(not condition, "mutation survived " + label)
    print("rejected:", label)


def transverse():
    """Exact rational sums compared with direct enumeration and the pole expansion."""
    count = 0
    for a, b in ((1, 1), (1, 2), (2, 3), (3, 5)):
        require(gcd(a, b) == 1, "coprimality")
        s = Fr(a + b, 2)
        period = a*b
        mult = [sum((m-a*i) % b == 0 for i in range(m//a+1))
                for m in range(4*period+1)]
        gam = [d-(m+s)/period for m, d in enumerate(mult)]
        require(sum(gam[:period]) == 0 and gam[period:] == gam[:-period],
                "periodic part")
        for j in range(4*period):
            for part in (Fr(0), Fr(1, 7), Fr(6, 7)):
                x = j + part
                v = s + x
                B = ceil(x)-x-Fr(1, 2)
                mmax = ceil(x)-1
                c = sum(2*d for m, d in enumerate(mult) if m < x)
                e = sum(2*d*(m+s) for m, d in enumerate(mult) if m < x)
                # Second enumeration keeps both quantum numbers.
                pairs = [a*i+b*k for i in range(j//a+1)
                         for k in range(j//b+1) if a*i+b*k < x]
                require((c, e) == (2*len(pairs), 2*sum(m+s for m in pairs)),
                        "strict occupancy")
                c -= 2*sum(gam[:mmax+1])
                e -= 2*sum((m+s)*gam[m] for m in range(mmax+1))
                z, lo = v+B, s-Fr(1, 2)
                require(c*period == v*v+2*v*B+B*B-lo*lo, "linear sum")
                require(e*period == Fr(2, 3)*(z**3-lo**3)-(z-lo)/6, "quadratic sum")
                count += 1
    print("exact transverse cases:", count)
    def fill(accept, spin):
        return spin*sum(accept(i+k, 3) for i in range(4) for k in range(4))
    strict = lambda m, x: m < x
    expected = 2*sum(m+1 for m in range(3))
    require(fill(strict, 2) == expected, "cutoff at a=b=1, m<3")
    reject("include equality at a=b=1, m<3", fill(lambda m, x: m <= x, 2) == expected)
    reject("omit spin at a=b=1, m<3", fill(strict, 1) == expected)


def well():
    """p=1. Integrate dx/dr on the inner branch, r=sqrt(2u)."""
    t = np.linspace(0., sqrt(1.5), 16385)
    u = t*t/2
    chi = np.zeros_like(t)
    j = (u > .5) & (u < .75)
    w = 4*u[j]-2
    chi[j] = expit(-1/w+1/(1-w))
    chi[u >= .75] = 1
    base = np.exp(-1/np.maximum(1e-100, u))
    deriv = (1-chi)*(1+t*base) + chi*2*t/np.sqrt(1-u)
    dist = cumulative_simpson(deriv, x=t, initial=0)
    c = 2+dist[-1]
    spline = CubicSpline(dist, u)

    def V(x):
        x = np.abs(np.asarray(x))
        return np.where(x < 2, 1-x*x/16,
                        np.where(x > c, .5*(x-c)**2, spline(c-x)))
    return c, V


def solve(c, V, h, mu, size):
    """Galerkin in a box on the right half-line. Even and odd sectors."""
    R = c+4
    M = 4*size
    t = (np.arange(M)+.5)/M
    pot = V(R*t)
    energies, kin = [], []
    for even in (True, False):
        freq = pi*(np.arange(size)+(.5 if even else 1.))
        Phi = (np.cos if even else np.sin)(np.outer(t, freq))*sqrt(2/M)
        kval = .5*(h*freq/R)**2
        mat = Phi.T @ (pot[:, None]*Phi) + np.diag(kval)
        e, vec = eigh(mat, subset_by_value=(-1, mu), driver="evr")
        energies.extend(e)
        kin.extend(kval @ (vec**2))
    idx = np.argsort(energies)
    return np.array(energies)[idx], np.array(kin)[idx]


def totals(e, k, h, mu, a, b):
    s = (a+b)/2
    transverse_e = [h*(s+a*i+b*j) for i in range(ceil(mu/(a*h)))
                    for j in range(ceil(mu/(b*h))) if h*(s+a*i+b*j) < mu]
    ans = np.zeros(3)
    for t in transverse_e:
        sel = (e+t < mu)
        ans += 2*np.array([sum(sel), sum(e[sel]+t), sum(k[sel]+t/2)])
    return ans


def finite_difference(c, V, h, mu, a, b, steps):
    # Full interval, Dirichlet at both ends, no parity reduction.
    from scipy.linalg import eigh_tridiagonal
    dx = (c+4)/steps
    x = dx*np.arange(-steps+1, steps)
    pot = V(x)
    t = (h/dx)**2
    ev, vec = eigh_tridiagonal(pot+t, np.full(len(x)-1, -.5*t),
                               select="v", select_range=(-1., mu))
    # Use the potential expectation instead of a momentum-basis diagonal.
    kin = ev-pot @ (vec**2)
    # Count triangular lattice rows directly for the 1:2 example.
    require((a, b) == (1, 2), "second solver expects 1:2")
    ans = np.zeros(3)
    for m in range(ceil(mu/h)):
        en = h*(m+1.5)
        sel = ev < mu-en
        ans += 2*(m//2+1)*np.array([sel.sum(), (ev[sel]+en).sum(),
                                     (kin[sel]+en/2).sum()])
    return ans


def numerical():
    c, V = well()
    a, b, mu = 1, 2, 1.5

    def moment(power):
        return 2*quad(lambda x: max(0., mu-float(V(x)))**power,
                      0., c+sqrt(2*mu), points=[2., c], epsabs=1.e-11,
                      epsrel=1.e-11)[0]
    N0 = sqrt(2)/pi/(a*b)*8/15*moment(2.5)
    T0 = sqrt(2)/pi/(a*b)*8/35*moment(3.5)
    print(f"p=1 a=1 b=2 mu=1.5  center={c:.8f} N0={N0:.7f} T0={T0:.7f}")
    print("n phase  N      h^3*E    h^3*T    h^2*(T-TF)  shift/f")
    previous = {.25: float("inf"), .75: float("inf")}
    for n in (16, 40, 80, 120):
        for phase in (.25, .75):
            h = mu/(n+2+phase)
            coarse = solve(c, V, h, mu, 6*n)
            fine = solve(c, V, h, mu, 8*n)
            A, B = [totals(*pair, h, mu, a, b) for pair in (coarse, fine)]
            require(A[0] == B[0] and max(abs(A-B))*h*h < 2.e-6,
                    "basis convergence")
            if n == 16:
                fd = [finite_difference(c, V, h, mu, a, b, m)
                      for m in (1600, 3200, 6400)]
                require(all(d[0] == B[0] for d in fd), "second count")
                diffs = [max(abs((4*y-x)/3-B)) for x, y in zip(fd, fd[1:])]
                require(diffs[1] < diffs[0] and diffs[1] < 1.e-6,
                        "Richardson comparison")
                print("  full-grid count agrees, extrapolated max energy"
                      " difference < 1e-6")
            e, k = fine
            j = int(.22/h)
            x = e[2*j]
            # Direct integral at a low level, independent of the inverse grid.
            f = sqrt(2)/pi*quad(lambda u: sqrt(x-u)*exp(-1/u), 0, x,
                                epsabs=1.e-15)[0]
            ratio = (h*(j+.5)-x)/f
            require(0 < ratio and 0 < k[2*j] < x, "shift direction or kinetic")
            # Finite-sample regression only. Monotonicity is not a theorem.
            require(abs(ratio-1) < previous[phase], "sampled shift trend")
            previous[phase] = abs(ratio-1)
            require((.5-phase)*(h**3*B[2]-T0) > 0, "sampled shell sign")
            require(max(abs(h**3*B-[N0, mu*N0-2*T0/3, T0])) < .15,
                    "phase volume")
            print(f"{n:2d} {phase:.2f} {int(B[0]):7d} {h**3*B[1]:9.6f} "
                  f"{h**3*B[2]:9.6f} {h**2*B[2]-T0/h:+10.6f} {ratio:8.4f}")
    reject("reverse the sign of the low-energy displacement", -ratio > 0)


# For p=1, t=1/u-1/E separates out exp(-1/E) in the exact action integral.
nodes, weights = roots_genlaguerre(40, .5)


def logf(E):
    value = weights @ ((1+E*nodes)**(-2.5))
    return -1/E + 3*log(E) + log(sqrt(2)/pi*value)


def profile():
    for E in (.1, .2, .25):
        direct = sqrt(2)/pi*quad(lambda u: sqrt(E-u)*exp(-1/u),
                                0, E, epsabs=1.e-17)[0]
        require(abs(log(direct)-logf(E)) < 2.e-9, "log action")
    print("first jump energy divided by w for 1-theta=h (limit 1/2)")
    for L in (80., 320., 1280., 5120.):
        root = brentq(lambda E: logf(E)+2*L, .25/L, 1/L, xtol=1.e-16)
        print(f"L={L:4.0f} ratio={L*root:.6f}")
    require(abs(L*root-.5) < .003, "moving-phase jump")
    reject("ignore the crossing when 1-theta=h", abs(L*root-1.) < .003)


if __name__ == "__main__":
    print("Local diagnostics only. Python", sys.version.split()[0],
          "NumPy", np.__version__, "SciPy", scipy.__version__)
    transverse()
    numerical()
    profile()
    print("PASS")
