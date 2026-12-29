"""Independent floating-point diagnostics for PC-91319. No certification claim."""
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

from math import exp, log, log1p, sqrt
from functools import lru_cache

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import elliprf, elliprd, roots_legendre


def require(condition, message):
    if not condition:
        raise ValueError(message)


@lru_cache(None)
def nodes(n):
    t, weight = roots_legendre(n)
    return (1 + t) / 2, weight / 2


def forces(z, m, d, n):
    """Azimuth-integrated F_z, F_x + F_y, K_xy. No short-force subtraction."""
    # Trial RK stages can cross a face. The angular formula needs positive pair sums.
    require(z > 0 and m > 0 and abs(d) < 2*z + m, "invalid pair sums")
    t, weight = nodes(n)
    # s=1-|n_z|, s=(m/z)(exp(y)-1), 0<=y<=log(1+z/m).
    size = log1p(z / m)
    s = (m / z) * np.expm1(t * size)
    omega = s * (2 - s)
    a = m + (z - m / 2) * omega
    c = (d / 2) * omega
    denom = np.sqrt((a - c) * (a + c))
    measure = size * weight * (s + m / z) / denom**3
    return (4 * (measure @ (a * omega)),
            4 * (measure @ (a * (2 - omega))),
            2 * (measure @ (omega * omega)))


def check_force():
    worst = 0.0
    for z, x, y in [(1.0, .7, .2), (2., .002, .001), (.9, .4, 1.3)]:
        radii = [z, x, y]
        f = [(2/3) * radii[i] *
             elliprd(radii[(i+1) % 3]**2, radii[(i+2) % 3]**2, radii[i]**2)
             for i in range(3)]
        l, s, k = forces(z, x+y, x-y, 128)
        recon = [l, (s-k*(x-y))/2, (s+k*(x-y))/2]
        worst = max(worst, max(abs(a/b-1) for a, b in zip(recon, f)))
    require(worst < 1e-10, "force cross-check")
    print("Angular versus Carlson forces, max relative error < 1e-10")


def phi(q):
    return q*(1-q*q)/4


def impulse(q):
    v = sqrt((1-q*q)/2)
    return quad(lambda r: 4 / (q*(1-r*r) + v*(1+r*r)), 0, 1,
                epsabs=1e-12, epsrel=1e-12)[0]


def log_width(s, h, correction=1):
    return log(4*s) - phi(s)/h + correction*(1-3*s*s)*impulse(s)/(4*s)


def integrate(q, sigma, h, n=144, end=21):
    require(0 < q < 1 and abs(sigma) <= 1 and h > 0, "invalid parameters")
    eps = h/q

    def energy(log_rho):
        rho = exp(log_rho)
        x, y = rho*(1+sigma)/2, rho*(1-sigma)/2
        return q*q*(1+x*x+y*y) + 4*eps*elliprf(1., x*x, y*y) - 1

    centre = log(4) - phi(q)/h
    logr = brentq(energy, centre-1, centre+1, xtol=1e-13)
    rho = exp(logr)

    def rhs(tau, state):
        z, ratio, split, u, w, e = state
        scale = exp(tau+logr)  # rho + physical time in the normalized problem
        long, total, k = forces(z, ratio*scale, rho*split, n)
        return [scale*u, w-ratio, scale*e, scale*eps*long, scale*eps*total,
                -scale*eps*k*split]

    init = [1., 1., sigma, q, q*rho, q*sigma]
    out = solve_ivp(rhs, (0., end-logr), init, method="DOP853", rtol=2e-11,
                    atol=1e-13)
    require(out.success, "integrator")
    _, _, _, s, w, j = out.y[:, -1]
    err = abs(s*s+(w*w+(rho*j)**2)/2-1)
    require(err < 2e-8, "terminal energy")
    return logr, s, j


def check_width(log_observed, expected, tol):
    require(abs(log_observed-expected) < tol, "log width mismatch")


def reject(label, action):
    try:
        action()
    except ValueError:
        print("Rejected:", label)
        return
    raise RuntimeError("negative control passed: " + label)


def main():
    print("Floating-point diagnostics only. No global or finite-speed certificate.")
    check_force()
    print("   q       1/h    drift error     split error     log width error")
    for q in (.4, 1/sqrt(3), .78):
        previous = None
        for scale in (200, 600, 1200):
            h = 1/scale
            logr, s, j = integrate(q, 1., h)
            require(j > 0, "split reversal")
            obs = logr + log(j)
            errors = np.abs([(s-q)*q/h-impulse(q), j-q, obs-log_width(s, h)])
            print(f"{q:.6f}  {scale:4d}    " + "     ".join(f"{x:.5e}" for x in errors))
            if previous is not None:
                require(np.all(errors[:2] < previous[:2]), "refinement trend")
            previous = errors
        check_width(obs, log_width(s, h), .08)
        other = integrate(q, 1., h, n=208, end=25)
        require(max(abs(a-b) for a, b in zip((logr, s, j), other)) < 2e-8,
                "quadrature/tail refinement")
    print("Quadrature and later-stop comparison passed at 1/h=1200")
    reject("omitted exponent correction", lambda: check_width(obs, log_width(s, h, 0), .08))
    reject("reversed exponent correction", lambda: check_width(obs, log_width(s, h, -1), .08))
    reject("missing prefactor 4", lambda: check_width(obs, log_width(s, h)-log(4), .08))
    reject("negative short radius", lambda: integrate(.4, 1.1, 1/600))
    q, h = .55, 1/400
    tests = [integrate(q, p, h) for p in (-1., -.5, 0., .5, 1.)]
    gaps = [exp(r)*j for r, _, j in tests]
    require(all(a < b for a, b in zip(gaps, gaps[1:])), "split samples")
    require(max(abs(a+b) for a, b in zip(gaps, reversed(gaps))) < 1e-8*gaps[-1],
            "swap symmetry")
    print("Fixed-q split samples strictly ordered and odd")
    print("PASS")


if __name__ == "__main__":
    main()
