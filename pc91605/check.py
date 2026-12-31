"""Finite checks for PC-91605. Run with python -B check.py. Needs NumPy."""
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import math
import numpy as np


def require(ok, label):
    if not ok:
        raise RuntimeError(label)


def root(q):
    return (1 + math.sqrt(1 - 4 * q)) / 2


def back(s, f, h, eta, p, mutant=False):
    a0 = root(h*h)
    t = (1 if mutant else p) * a0 * s * f
    n = (1 - f) / (s * a0 * f)
    g = 1 - (h / eta + t) * n
    return (h / eta + t) / root(h*h*g), g


def fixed_point_test():
    # Forward scalar equations use a diagonal population and solve directly
    # for the additive-noise trace and the compression trace.
    h, eta, p = 0.16, 1.4, 0.2
    a0 = root(h*h)
    worst = 0.0
    mutant_errors = []
    for x in (np.zeros(9), np.ones(6), np.array([0., 0., 0.2, 0.8, 4.])):
        for s in (0.08, 0.4, 0.75):
            M, f = 1.0, 1.0
            for _ in range(100):
                r = 1 / (1 - h*h*M + (h/eta + p*a0*s*f)*x)
                M, f = r.mean(), 1 / (1 + s*a0*(x*r).mean())
            for bad in (False, True):
                z, guess = back(s, f, h, eta, p, bad)
                err = abs(guess - (1 / (1 + z*x)).mean())
                if bad:
                    mutant_errors.append(err)
                else:
                    worst = max(worst, err)
    require(worst < 1e-12, "scalar backward equations")
    require(max(mutant_errors) > 1e-3, "missing p not detected")
    print("PASS scalar forward/backward consistency < 1e-12")
    print("PASS negative control, dropping p produces error > 1e-3")


def pair_test():
    # Test the phases on a Hermitian matrix with non-real entries.
    X = np.array([[1, 0.3 + 0.4j], [0.3 - 0.4j, 1]])
    d = 2
    def outcome(phase):
        v = np.array([1, phase]) / math.sqrt(2)
        return (v.conj() @ X @ v).real / (2*d)
    u = d * (outcome(1) - outcome(-1))
    v = d * (outcome(-1j) - outcome(1j))
    require(abs(u + 1j*v - X[0, 1]) < 1e-14, "pair phases")
    require(abs(u - 1j*v - X[0, 1]) > 0.5, "phase mutant not detected")
    print("PASS pair probabilities and reversed-imaginary-phase negative control")


def sample_matrix(rng, X, d, S):
    # Use the law of the independently split counts, with a fixed basis
    # for these examples. No Gaussian surrogate is used for the counts.
    D = len(X)
    B = d**3 / S**2
    lam = B / D
    diag = X.diagonal().real
    est = (2*d/B) * rng.poisson(B * diag / (2*d))
    H = np.diag(est.astype(complex))
    i, k = np.triu_indices(D, 1)
    base = diag[i] + diag[k]
    padding = 16 - est[i] - est[k]
    require(padding.min() >= 0, "negative synthetic mean")
    for u, factor in ((X[i, k].real, 1.), (X[i, k].imag, 1j)):
        plus = rng.poisson((base + 2*u + padding) * lam/(4*d))
        minus = rng.poisson((base - 2*u + padding) * lam/(4*d))
        H[i, k] += factor * (d/lam)*(plus - minus)
    H[k, i] = H[i, k].conj()
    return H


def sample_test():
    # Small laboratory parameters for visible signal, not the asymptotic
    # constants of the theorem. p here is exactly r/d.
    rng = np.random.default_rng(91605)
    d, r, S, h = 640, 64, 1., 0.15
    p, eta = r / d, 4*S
    x = np.tile([0., 0., 0.25, 3.75], d//4)
    X = np.fft.ifft(np.fft.fft(np.diag(x), axis=0), axis=1)
    errs, negative = [], []
    max_lift = 0.
    for _ in range(12):
        H = sample_matrix(rng, X, d, S)
        vals, U = np.linalg.eigh(H)
        den = 1 + (h/eta) * vals
        require(den.min() > 0, "bad covariance")
        G = (rng.normal(size=(d, r)) + 1j*rng.normal(size=(d, r))) / math.sqrt(2*d)
        V = U @ (np.sqrt(root(h*h)/den)[:, None] * G)
        lift = np.linalg.eigvalsh(V.conj().T @ V)[-1]
        max_lift = max(max_lift, lift)
        require(lift <= 2, "lift guard")
        child = V.conj().T @ X @ V
        measured = np.linalg.eigvalsh(sample_matrix(rng, child, d, S))
        for u in (h, 1.25*h, 1.5*h):
            b = u / (p*eta)
            require((1 + b*measured).min() > 0, "terminal pole")
            M = (1 / (1 + b*measured)).mean()
            a = 1 - u*u*M
            for bad, out in ((False, errs), (True, negative)):
                z, f = back(b/a, a*M, h, eta, p, bad)
                out.append(abs(f - (1 / (1 + z*x)).mean()))
    e = np.mean(errs)
    neg = np.mean(negative)
    print(f"Two measured stages, d={d}, r={r}, trials=12, arguments=3")
    print(f"Mean absolute transform error {e:.6f}, missing-p control {neg:.6f}")
    print(f"Maximum squared lift norm {max_lift:.6f}")
    require(e < 0.01 and neg > 5*e, "finite experiment")
    print("PASS split Poisson counts and noncommuting adaptive compression")


def window_test():
    # Compare a cosine interpolation on resolvent nodes with exact moments.
    k, w = 4, 0.03
    n = 2*k
    v = np.cos(np.pi*(np.arange(n+1)+0.5)/(n+1))
    y = np.array([0., .01, .2, .4, .8])
    values = ((1-y)/(1+w*v[:, None]*y)).mean(axis=1)
    coeff = np.polynomial.chebyshev.chebfit(v, values, n)
    poly = np.polynomial.chebyshev.cheb2poly(coeff)
    recovered = [1.]
    for a in range(k):
        recovered.append(recovered[-1] - poly[a]/(-w)**a)
    exact = [(y**a).mean() for a in range(k+1)]
    require(max(abs(np.array(exact)-recovered)) < 1e-7, "window inversion")
    bad = 1 - poly[0] - poly[1]/w
    require(abs(bad - exact[2]) > 0.01, "window sign mutant")
    print("PASS window inversion and alternating-sign negative control")


if __name__ == "__main__":
    pair_test()
    fixed_point_test()
    sample_test()
    window_test()
    print("All local diagnostics passed. These are not a proof or an official checker.")
