"""Generate integer candidates. No accuracy assumption on numerical collocation."""

import numpy as np
from math import comb
from scipy.special import roots_jacobi
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from numpy.polynomial.legendre import leggauss


def solve_band(band, A, y):
    """Convert a band matrix to sparse CSC and solve using natural ordering."""
    n = len(y)
    sp = diags(
        [
            row[max(0, i) : max(0, i) + n - abs(i)]
            for row, i in zip(A, range(band, -band - 1, -1))
        ],
        list(range(band, -band - 1, -1)),
        format="csc",
    )
    return spsolve(sp, y, permc_spec="NATURAL")


def basis(n, u):
    return np.array([comb(n, j) * u**j * (1 - u) ** (n - j) for j in range(n + 1)]).T


def nodes(n):
    return (1 - np.cos(np.pi * np.arange(n + 1) / n)) / 2


def make_space(n):
    u = (leggauss(n - 1)[0] + 1) * 0.5
    b = basis(n, u)
    db = basis(n - 1, u) @ np.diff(np.eye(n + 1), axis=0) * n
    ddb = basis(n - 2, u) @ np.diff(np.eye(n + 1), n=2, axis=0) * n * (n - 1)
    return u, b, db, ddb


def grid(p):
    e = min(2 * p - 1, -2)
    X = 2.0 ** np.arange(e, 0)
    return np.r_[0.0, X, 1.0 - X[-2::-1], 1.0]


def prepare(p, n, m):
    """Use Gauss points inside each spatial element and Radau points in scale."""
    a = 2.0**p
    X = grid(p)
    d = np.diff(X)
    q = len(d)
    v, b, db, ddb = make_space(n)
    x = X[:-1, None] + d[:, None] * v
    t = np.r_[0.0, (roots_jacobi(m - 1, 1, 0)[0] + 1) * 0.5, 1.0]
    it = np.linalg.inv(basis(m, t))
    dt = (basis(m - 1, t[1:]) @ np.diff(np.eye(m + 1), axis=0) * m) @ it
    tim = (1 + t[1:])[:, None] * dt
    # rows and columns are ordered by spatial control point, then by time
    size = (q * n + 1) * m
    band = (n + 1) * m
    r0 = (np.arange(q) * n)[:, None, None, None, None] + np.arange(1, n)[
        None, :, None, None, None
    ]
    c0 = (np.arange(q) * n)[:, None, None, None, None] + np.arange(n + 1)[
        None, None, :, None, None
    ]
    row = r0 * m + np.arange(m)[None, None, None, :, None]
    col = c0 * m + np.arange(m)[None, None, None, None, :]
    M = np.zeros((2 * band + 1, size))
    M[band + row - col, col] = (b[:, :, None, None] * tim[None, None, :, 1:]) * d[
        :, None, None, None, None
    ]
    r = np.arange(1, q)[:, None] * n * m + np.arange(m)[None, :]
    # Match the two spatial derivatives at interior interfaces.
    M[band + m, r - m] = -d[1:, None] / (d[:-1] + d[1:])[:, None]
    M[band, r] = 1.0
    M[band - m, r + m] = -d[:-1, None] / (d[:-1] + d[1:])[:, None]
    M[band, :m] = M[band, -m:] = 1.0
    M0 = M.copy()
    rr = row[..., 0]
    cc = col[:, :, :, 0, :]
    F = -ddb[None, :, :, None] * (a * a / d)[:, None, None, None] * (1 + t[1:]) ** 2
    F = F + x[:, :, None, None] * db[None, :, :, None]
    prevX = grid(p - 1)
    ind = np.clip(np.searchsorted(prevX, x) - 1, 0, len(prevX) - 2)
    evalx = basis(n, ((x - prevX[ind]) / np.diff(prevX)[ind]).reshape(-1)).reshape(
        q, n - 1, n + 1
    )
    indices = np.arange(q)[:, None] * n + np.arange(n + 1)

    def solve(h, prev):
        if prev is None:
            val = (1 - np.exp(-h * x / a**2)) * (1 - np.exp(-(1 - h) * (1 - x) / a**2))
        else:
            val = np.sum(prev[ind] * evalx, axis=-1)
        M[band + rr - cc, cc] = M0[band + rr - cc, cc] + F - h * db[None, :, :, None]
        rhs = np.zeros((q * n + 1, m))
        rhs[indices[:, 1:-1]] = -(d[:, None] * val)[:, :, None] * tim[:, 0]
        sol = solve_band(band, M, rhs.ravel()).reshape(-1, m)
        # project initial datum with C1 equations
        left = np.zeros((q * n + 1, 1))
        left[indices[:, 1:-1], 0] = val
        m_init = M0[::m, ::m].copy()
        m_init[(band + rr - cc)[..., 0] // m, cc[:, :, :, 0] // m] = b
        z = solve_band(band // m, m_init, left).reshape(-1)
        return np.column_stack((z, sol))[indices] @ it.T

    return solve


def block(p, j, n, m, k, prev):
    solve = prepare(p, n, m)
    h = 2.0**j * (1 + nodes(k))
    a = np.stack(
        [solve(hi, None if prev is None else prev[:, i, :]) for i, hi in enumerate(h)],
        axis=1,
    )
    nxt = a[:, :, :, -1].copy()
    # Interpolate over h within this one dyadic strip.
    co = np.einsum("ij,qjxt->qixt", np.linalg.inv(basis(k, nodes(k))), a)
    return co, nxt


def propose(p, j, n, m, k, D, prev):
    co, prev = block(p, j, n, m, k, prev)
    if not np.isfinite(co).all() or np.max(np.abs(co)) > 10:
        raise ArithmeticError("invalid numerical proposal")
    cc = np.rint(co * D).astype(np.int64)
    # Impose absorbing and matching values on the quantized coefficients.
    cc[0, :, 0] = 0
    cc[-1, :, -1] = 0
    cc[1:, :, 0] = cc[:-1, :, -1]
    return cc, prev
