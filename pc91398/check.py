"""Small finite identity checks for PC-91398. No asymptotic inference."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from functools import reduce
from math import comb
import numpy as np
from numpy.linalg import inv, norm, svd
from scipy.linalg import expm, expm_frechet


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def near(x, y, label, tol=1e-10):
    require(norm(x - y) <= tol, label)


def reject(x, y, label):
    require(norm(x - y) > 1e-7, "negative control undetected: " + label)


def rule(stages):
    nodes, weights = [], []
    for s in range(stages):
        q = 2**s
        radius = 2 - 2**(-s / 2)
        moments = [1 / (h + 1) - sum(w * z**h for z, w in zip(nodes, weights))
                   for h in range(q)]
        for ell in range(q):
            omega = np.exp(2j * np.pi * ell / q)
            nodes.append(radius * omega)
            weights.append(sum(moments[h] / (radius * omega)**h
                               for h in range(q)) / q)
    return np.array(nodes), np.array(weights)


def moments_and_bands():
    z, w = rule(5)
    vandermonde = z[None, :] ** np.arange(16)[:, None]
    target = 1 / np.arange(1, 17)
    near(vandermonde @ w, target, "moments", 1e-9)
    reject(vandermonde @ w.conj(), target, "conjugated weights")
    for rows, cols, r in [(1, 7, 4), (7, 5, 4), (8, 8, 4)]:
        i, j = np.indices((rows, cols))
        dist = i + j + 1
        mask = (r <= dist) & (dist < 2*r)
        for mat in [mask * np.cos(2*i + j*j) / dist**1.5,
                    np.ones_like(dist) / r**1.5, np.zeros_like(dist, float)]:
            u, d, v = svd(mat, full_matrices=False)
            parts = []
            k = 1
            while k <= len(d):
                sl = slice(k-1, 2*k-1)
                part = (u[:, sl] * d[sl]) @ v[sl]
                for axis in (0, 1):
                    require(np.all(norm(part, axis=axis) <=
                                   norm(mat, axis=axis) + 1e-12), "projection")
                    require(np.max(np.abs(part).sum(axis)) <=
                            2/r**0.5 + 1e-12, "local cost")
                require(norm(part, 2) <= 2/(r*k)**0.5 + 1e-12, "spectral band")
                parts.append(part)
                k *= 2
            near(sum(parts), mat, "band reconstruction")
    print("PASS 16 moments, rectangular and degenerate bands, bad weights rejected")


pauli = {"I": np.eye(2), "X": np.array([[0., 1.], [1., 0.]]),
         "Y": np.array([[0., -1j], [1j, 0.]]), "Z": np.diag([1., -1.])}


def word(s):
    return reduce(np.kron, (pauli[c] for c in s)).astype(complex)


eye = word("IIII")
h0 = (0.37*word("XIII") + 0.23*word("YYII") - 0.42*word("IIZI")
      + 0.25*word("IIYX") + 0.19*word("IZII"))
terms = [0.56*word("IXXI"), 0.23*word("IZZI"), 0.22*word("IXIZ"),
         0.16*word("YIZI"), 0.11*word("XIIX")]
v = sum(terms)


def ad(u, x):
    return u @ x @ inv(u)


def path_checks():
    # Moderate times expose signs and ordering. These test identities only.
    t, lam = 0.38, 0.47
    h = h0 + lam*v
    z, w = rule(3)
    factors = [-t*weight*ad(expm(-t*node*h0), term)
               for node, weight in zip(z, w) for term in terms]

    def product(l):
        p, gp = eye, 0*eye
        for a in factors:
            gp = gp + ad(p, a)
            p = p @ expm(l*a)
        return p, gp

    p, _ = product(1)
    pl, gp = product(lam)
    q = p @ inv(pl)
    exact, deriv = expm_frechet(-t*h, -t*v)
    g = deriv @ inv(exact)
    nodes, weights = np.polynomial.legendre.leggauss(12)
    grid = list(zip(t*(nodes+1)/2, t*weights/2))
    integral = sum(b*ad(expm(-s*h), v) for s, b in grid)
    near(g, -integral, "right logarithmic derivative")
    reject(g, integral, "wrong sign")
    x = ad(exact, v)
    dx = g @ x - x @ g
    rhs = 0*eye
    for s, b in grid:
        vs = ad(expm(-s*h), v)
        rhs -= b * ad(expm(-(t-s)*h), v @ vs - vs @ v)
    near(dx, rhs, "commutator integral")
    reject(dx, -rhs, "reversed bracket")

    def correction(l):
        f = expm(-t*(h0+l*v)) @ expm(t*h0)
        return p @ inv(product(l)[0]) @ f @ inv(p)

    y = correction(lam)
    eps = 1e-5
    dy = (correction(lam+eps) - correction(lam-eps)) / (2*eps)
    near(dy, ad(q, g-gp) @ y, "correction generator", 1e-8)
    reject(dy, (g-gp) @ y, "omitted transport")
    near(correction(0), eye, "initial condition")
    near(correction(1) @ p @ expm(-t*h0), expm(-t*(h0+v)), "final correction")

    pref, poly, rel, wrong = [eye]*4
    for a in factors:
        poly = poly @ (eye+a)
        ahat = ad(pref, a)
        rel = rel @ (eye+ahat) @ expm(-ahat)
        wrong = wrong @ (eye+a) @ expm(-a)
        pref = pref @ expm(a)
    near(poly @ inv(p), rel, "relative product")
    reject(poly @ inv(p), wrong, "omitted prefix")
    print("PASS derivatives, correction and prefix identity, four mutations rejected")


def paired(op):
    return op.reshape([2]*8).transpose(0, 4, 1, 5, 2, 6, 3, 7).reshape([4]*4)


def matrix(tensor):
    return tensor.reshape([2]*8).transpose(0, 2, 4, 6, 1, 3, 5, 7).reshape(16, 16)


def rank_and_sweep():
    # A single dressed Pauli channel of coefficient rank at most two.
    channel = (word("XIXI") + 0.4*word("IXIX") + 0.3*word("XIIX"))
    a = ad(expm((0.2+0.17j)*h0), channel)
    for d in (1, 2, 3):
        op = sum(np.linalg.matrix_power(a, k) for k in range(d+1))
        s = svd(paired(op).reshape(16, 16), compute_uv=False)
        require(np.count_nonzero(s > 1e-10) <= comb(2+d, 2), "multiset rank")

    h = (h0+v) / 60  # admissible and well-conditioned at beta=60
    rho = expm(-60*h)
    rho /= np.trace(rho)
    root = expm(-30*h)
    psi = paired(root/norm(root))
    near(matrix(psi) @ matrix(psi).conj().T, rho, "purification")
    reject(matrix(psi), rho, "missing partial trace")
    for rank in (1, 2, 4, 8, 16):
        cur = psi.copy()
        tail2 = 0.
        for i in (1, 2, 3):
            shape = (4**i, -1)
            s = svd(psi.reshape(shape), compute_uv=False)
            tail2 += norm(s[rank:])**2
            u, d, vt = svd(cur.reshape(shape), full_matrices=False)
            cur = ((u[:, :rank]*d[:rank]) @ vt[:rank]).reshape(psi.shape)
        require(norm(cur-psi)**2 <= tail2 + 1e-12, "nested error")
        amp = matrix(cur / norm(cur))
        out = amp @ amp.conj().T
        err = norm(out-rho, "nuc")
        require(err <= 4*tail2**0.5 + 1e-11, "unhalved trace norm")
        for i in (1, 2, 3):
            s = svd(paired(out).reshape(4**i, -1), compute_uv=False)
            require(np.count_nonzero(s > 1e-10) <= rank**2, "output bond")
        if rank == 1:
            require(err > 0.1, "reject inadequate rank")
        if rank == 16:
            require(err < 1e-11, "full rank")
    print("PASS multiset rank, simultaneous sweep, unhalved trace norm, two controls")


if __name__ == "__main__":
    moments_and_bands()
    path_checks()
    rank_and_sweep()
    print("PASS finite checks only. The uniform bound is proved analytically.")
