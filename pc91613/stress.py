"""Supplementary numerical tests. Python 3 and NumPy. Run with one BLAS thread."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import product
import numpy as np


rng = np.random.default_rng(91613)
t = 1/19
tol = 2e-8


def require(ok):
    if not ok:
        raise ArithmeticError("stress test failed")


def close(a, b):
    require(np.allclose(a, b, atol=tol, rtol=tol))


def rand(m, n):
    return rng.normal(size=(m, n)) + 1j*rng.normal(size=(m, n))


def unitary(d):
    return np.linalg.qr(rand(d, d))[0]


def adj(x):
    return x.conj().T


def pt(x, m, n):
    return x.reshape(m, n, m, n).transpose(0, 3, 2, 1).reshape(m*n, m*n)


def norm(x, p):
    return np.linalg.norm(np.linalg.svd(x, compute_uv=False), ord=p)


def outer(x):
    return np.outer(x, x.conj())


def power(x, p):
    lam, u = np.linalg.eigh(x)
    return (u * np.maximum(lam, 0)**p) @ adj(u)


def make_w(m, n, case):
    # PSD and co-positive tests, including singular and genuinely indefinite W.
    # A pure partial transpose is dual here since the Schmidt rank <= 5 < 19.
    # For any L,M the squared amplitude is |Tr(L* Z M)|^2, bounded by
    # rank(Z) times the Frobenius norm squared of L* Z M.
    z = rand(m*n, 1).ravel()
    if case == 0:
        z[:] = 0
        z[0] = 1
    if case == 1:
        z = np.eye(m, n).ravel()
    w = outer(z)
    if case in (1, 2, 3):
        w = pt(w, m, n)
    if case == 3:
        w += 0.37 * outer(rand(m*n, 1).ravel())
    if case == 4:
        z = rand(m*n, m*n)
        w = z @ adj(z)
    return w/w.trace().real


def test_dual(m, n, case):
    w = make_w(m, n, case)
    da, db = np.eye(m), np.eye(n)
    ident = np.eye(m*n)
    wb = np.trace(w.reshape(m, n, m, n), axis1=0, axis2=2)
    h = np.kron(da, wb)
    x = pt(w, m, n)
    if case == 1:
        require(np.linalg.eigvalsh(w).min() < -0.1)
    require(np.linalg.eigvalsh(19*h - x.T).min() > -tol)
    # Evaluate the original swap and the identity through full product filters.
    # Using the active m+1 columns is equivalent to zero padding to s=20.
    s = m + 1
    f = np.eye(s*s).reshape(s, s, s, s).swapaxes(0, 1).reshape(s*s, s*s)
    l, b = rand(m, s), rand(n, s)
    if case == 0:
        l[0] = 0
    g = np.kron(l, b)
    flip = g @ f @ adj(g)
    close(pt(flip, m, n), outer((l @ adj(b)).ravel()))
    for a in (1, -t):
        val = np.trace(w @ (g @ (np.eye(s*s) + a*f) @ adj(g)))
        require(val.real >= -tol and abs(val.imag) < tol)

    # Check the exact index contraction against ordinary matrix multiplication.
    u = unitary(m*n)
    weights = np.arange(m, dtype=float)
    if case == 2:
        weights = weights[::-1]
    weighted = np.kron(np.diag(weights), db) @ w
    total = 0j
    def cost(a, b):
        return np.trace(w @ np.kron(a, b)).real

    for i in range(m):
        matrix_sum = np.zeros((n, n), complex)
        for j in range(n):
            p, q = outer(da[i]), outer(db[j])
            v = u[j::n, i*n:(i+1)*n]
            nn = adj(v) @ v
            matrix_sum += nn
            val = x[i*n+j] @ v.ravel()
            total += weights[i]*val
            cap = np.sqrt(max(0, 40*cost(p, q)*cost(da, nn)))
            cap += np.sqrt(max(0, cost(p, nn)*cost(da, q)))
            require(abs(val) <= cap + tol)
            # Direct negative cross term via the two column groups.
            a, y = 0.78, 1.61
            phase = np.exp(1j*(np.angle(val) + np.pi))
            ll = np.column_stack([da[i], np.sqrt(a)*da])
            mm = np.column_stack([db[j], np.sqrt(y)*phase*adj(v)])
            joint = np.kron(ll, mm)
            direct = np.trace(w @ joint @ f @ adj(joint))
            expected = cost(p, q) - 2*np.sqrt(a*y)*abs(val)
            expected += a*y*np.vdot(v, (x @ v.ravel()).reshape(m, n))
            close(direct, expected)
        close(matrix_sum, db)
    close(total, np.trace(weighted @ u))
    require(norm(weighted, 1) <= (1+np.sqrt(40))*np.linalg.norm(weights) + tol)
    require(norm(power(h, 0.5) @ w, 1) <= 1+np.sqrt(40)+tol)

    # Solve the full linear system in the original basis, without entrywise
    # division in an eigenbasis. Check both singular and regularized examples.
    for eps in (1e-3, 0.32):
        ss = 20*h + power(w @ w, 0.5) + eps*ident
        tt = power(ss, 0.5)
        op = np.kron(ss, ident) + np.kron(ident, ss.T)
        k = np.linalg.solve(op, w.ravel()).reshape(w.shape)
        close(k, adj(k))
        close(ss @ k + k @ ss, w)
        require(norm(tt @ k, 2) <= 0.5+tol)
        require(norm(tt @ k @ ss, 1) <= norm(w @ tt, 1)/2+tol)
        require(norm(ss @ k, 4/3)**2 <= norm(tt @ k, 2)*norm(tt @ ss @ k, 1)+tol)
        require(norm(w, 4/3)**2 <= 3*norm(tt @ w, 1)+tol)
        require(norm(w, 4/3) < 12)
    # Additional random Hermitian tests of the weighted quadratic inequality.
    for _ in range(6):
        r = rand(m*n, m*n)
        r = r + adj(r)
        require(np.trace(w @ r).real**2 <= np.trace((w + 20*h) @ r @ r).real+tol)


def test_states(m, n):
    # Dense arbitrary eigenbases. Build the same U rho U* twice, regroup,
    # then transpose the entire second party. Compare copywise transposition.
    d = m*n
    for r in (0, 1, 3, d//2, d-1):
        ev = np.ones(d)
        if r:
            ev[:r] += 1/(12*r**0.25)
        u = unitary(d)
        z = (u * ev) @ adj(u)
        require(norm(z - np.eye(d), 4) <= 1/12 + tol)
        x = np.kron(z, z).reshape(m, n, m, n, m, n, m, n)
        x = x.transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(d*d, d*d)
        y = pt(x, m*m, n*n)
        t1 = pt(z, m, n)
        for sr in (1, 2):
            a, b = rand(m*m, sr), rand(n*n, sr)
            v = (a @ b.T).ravel()
            v /= np.linalg.norm(v)
            val = np.vdot(v, y @ v)
            vv = v.reshape(m, m, n, n).transpose(0, 2, 1, 3).reshape(d, d)
            close(val, np.vdot(vv, t1 @ vv @ t1.T))
            require(val.real >= -tol and abs(val.imag) < tol)


if __name__ == "__main__":
    for params in product(((3, 4), (4, 3), (3, 3), (4, 5)), range(6)):
        test_dual(*params[0], params[1])
    print("Dual checks: 24 cases, 48 linear solves, 144 quadratic tests: PASS")
    for dims in ((3, 3), (4, 3), (3, 5)):
        test_states(*dims)
    print("Dense shared-unitary two-copy SR-1/SR-2 checks: 30 cases: PASS")
    print("Numerical regressions only. Absolute/relative comparison tolerance 2e-8.")
