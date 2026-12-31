"""Small Fock-space regressions for PC-91625. Run with python -B check.py."""
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import combinations
from math import comb, log, sqrt

import numpy as np

TOL = 2e-9


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def close(x, y, label):
    err = np.max(np.abs(np.asarray(x) - y))
    require(err < TOL, f"{label}, residual {err}")


def op(a):
    return np.linalg.norm(a, 2)


def star(a):
    return a.conj().T


def comm(a, b):
    return a @ b - b @ a


def mean(r, a):
    return np.einsum("ij,ji->", r, a)


def entropy(r):
    x = np.linalg.eigvalsh(r)
    require(x.min() > -TOL, "positive density")
    close(x.sum(), 1, "normalized density")
    x = x[x > 1e-14]
    return -x @ np.log(x)


def annihilator(m, i):
    a = np.zeros((2**m, 2**m), complex)
    for x in range(2**m):
        if (x >> i) & 1:
            a[x - (1 << i), x] = (-1)**((x % (1 << i)).bit_count())
    return a


def thermal(h, beta):
    e, u = np.linalg.eigh(h)
    w = np.exp(-beta * (e - e.min()))
    return (u * (w / w.sum())) @ star(u)


def gaussian(r, majoranas, eye):
    """Build a matching Wick density via real invariant planes of the covariance."""
    def cov(state):
        return np.array([[mean(state, a @ b).imag for b in majoranas]
                         for a in majoranas])

    c = cov(r)
    rest = np.eye(len(c))
    out = eye / len(eye)
    while rest.shape[1] >= 2:
        reduced = rest.T @ c @ rest
        _, vecs = np.linalg.eigh(-reduced @ reduced)
        x = vecs[:, -1]
        y = reduced @ x
        d = np.linalg.norm(y)
        if d < 1e-11:
            break
        y /= d
        a, b = [sum(t * z for t, z in zip(rest @ u, majoranas)) for u in (x, y)]
        # x^T reduced y = -d, so the mean of i*a*b is d.
        out = out @ (eye + 1j * d * a @ b)
        rest = rest @ np.linalg.qr(np.column_stack((x, y)), mode="complete")[0][:, 2:]
    close(star(out), out, "Hermitian Gaussian")
    close(cov(out), c, "two-point match")
    require(entropy(out) >= entropy(r) - TOL, "maximum entropy")
    return out


def example(m, n):
    rng = np.random.default_rng(910000 + 10*m + n)
    eye = np.eye(2**m)
    a = [annihilator(m, i) for i in range(m)]
    majoranas = [b for x in a for b in (x + star(x), 1j * (star(x) - x))]
    q = sum(star(x) @ x for x in a)
    sectors = [np.diag((np.diag(q) == k).astype(float)) for k in range(m + 1)]
    pairs = list(combinations(range(m), 2))
    basis = np.array([a[j] @ a[i] / sqrt(n) for i, j in pairs])

    def dg(t):
        return sum(t[i, j] * star(x) @ y for i, x in enumerate(a)
                   for j, y in enumerate(a))

    def field():
        z = rng.normal(size=len(pairs)) + 1j * rng.normal(size=len(pairs))
        z /= np.linalg.norm(z)
        g = np.zeros((m, m), complex)
        for u, (i, j) in zip(z, pairs):
            g[i, j], g[j, i] = u, -u
        return g, sum(t.conjugate() * b for t, b in zip(z, basis))

    g, b = field()
    f, c = field()
    close(n * comm(b, star(c)), np.vdot(g, f)*eye/2 - dg(f @ star(g)),
          "ordered pair commutator")
    require(op(comm(b, star(c))) > 1e-4, "noncommuting channels")
    h = rng.normal(size=(m, m)) + 1j*rng.normal(size=(m, m))
    h = (h + star(h)) / (2 * op(h))
    # Deliberately interleaved letters and a complex coefficient.
    w = (0.7+0.2j)*b @ star(c) @ star(b) @ c - 0.8*star(c) @ c
    ham = dg(h) + n*(w + star(w))
    close(comm(q, ham), 0, "number conservation")
    beta = 1.3
    ix = np.flatnonzero(np.diag(sectors[n]))
    root = np.zeros_like(ham)
    root[np.ix_(ix, ix)] = thermal(ham[np.ix_(ix, ix)], beta)
    scale = 0.5 / max(1, sqrt(m/(2*n)))
    quadratures = scale*np.array([(u + star(u))/2 for z in basis for u in (z, -1j*z)])
    dev = (q/n - eye) @ (q/n - eye)
    levels = [(1., root)]
    count = 0
    v2, losses, budget = 0., 0., 0.
    for _ in range(n):
        children = []
        for weight, r in levels:
            count += 1
            centered = np.array([u - mean(r, u)*eye for u in quadratures])
            cov = np.einsum("aij,bji->ab", r @ centered, centered).real
            vals, vecs = np.linalg.eigh(cov)
            v = vals[-1]
            x = sum(t*u for t, u in zip(vecs[:, -1], quadratures))
            mu = mean(r, x).real
            close(mean(r, x @ x), v + mu**2, "maximum quadrature variance")
            ev, unitary = np.linalg.eigh(x)
            require(max(abs(ev)) <= .5 + TOL, "effect domain")
            v2 += weight*v*v
            ks, gain, cost, dz2 = [], 0., entropy(r), 0.
            for sign in (-1, 1):
                k = (unitary * np.sqrt((1 + sign*ev)/2)) @ star(unitary)
                ks.append(k)
                p = (1 + sign*mu)/2
                child = k @ r @ k / p
                children.append((weight*p, child))
                diff = mean(child, x).real - mu
                close(diff, sign*v/(1 + sign*mu), "posterior shift")
                gain += p*diff**2
                cost -= p*entropy(child)
                dz2 += p*sum(abs(mean(child-r, u))**2 for u in basis)
            close(gain, v*v/(1-mu**2), "gain identity")
            require(scale**2*dz2 >= gain-TOL, "vector gain")
            require(-TOL <= cost <= v/(1-mu**2)+TOL, "entropy bound")
            losses += weight*cost
            budget += weight*v/(1-mu**2)
            for u in (b, c, ham/n, dev):
                delta = sum(k @ u @ k for k in ks) - u
                close(delta, -sum(comm(k, comm(k, u)) for k in ks)/2, "drift identity")
                require(op(delta) <= .25*op(comm(x, comm(x, u))) + TOL, "drift bound")
        levels = children
    close(sum(p for p, _ in levels), 1, "branch weights")
    close(entropy(root) - sum(p*entropy(r) for p, r in levels), losses, "entropy sum")

    # Repair each leaf independently, then rebuild a Gaussian by covariance.
    for _, r in levels:
        number = mean(r, q).real
        target = 0 if number > n else m
        lam = (n - number)/(target - number)
        eta = (1 - lam)*r + lam*sectors[target]
        om = gaussian(eta, majoranas, eye)
        close(mean(om, q), n, "restored mean number")
        require(mean(om, dev).real*n*n <= 2*m+TOL, "Gaussian number variance")
        for u in (b, star(b), c, star(c)):
            require(mean(om, star(u) @ u).real - abs(mean(om, u))**2 <= 1/n+TOL,
                    "Gaussian letter variance")


    p = n/m
    gap = (m*(-p*log(p)-(1-p)*log(1-p))-log(comb(m, n)))/beta
    require(gap > 0, "zero Hamiltonian gap")
    require(losses >= -TOL and losses <= budget+TOL, "summed entropy bound")
    # Round off tiny negative losses from floating-point cancellation.
    losses = max(losses, 0.)
    print(f"M={m} N={n} beta={beta} nodes={count} "
          f"sum_Ev2={v2:.8f} entropy_loss={losses:.8f} "
          f"entropy_bound={budget:.8f} zero_H_gap={gap:.8f}")


def strict_entropy_test():
    # Full-rank input at mean one. The quadrature has eigenvalues 0,0,+1/4,-1/4.
    a, b = (annihilator(2, i) for i in range(2))
    x = (b @ a + star(b @ a))/4
    r = np.eye(4)/4
    v = mean(r, x @ x).real
    close(v, 1/32, "quadrature variance")
    cost = entropy(r)
    for sign in (-1, 1):
        ev, u = np.linalg.eigh((np.eye(4)+sign*x)/2)
        k = (u * np.sqrt(ev)) @ star(u)
        child = 2*k @ r @ k
        cost -= entropy(child)/2
    exact = (1.25*log(1.25)+.75*log(.75))/4
    close(cost, exact, "strict entropy loss")
    require(v*v < cost <= v, "squared-variance entropy bound rejected")
    print(f"Strict entropy test: v^2={v*v:.8f} < loss={cost:.8f} <= v={v:.8f}")


def negative_tests():
    m = 2
    a, b = (annihilator(m, i) for i in range(m))
    pair = b @ a
    # Equal BCS amplitudes, target N=1.
    psi = np.array([1, 0, 0, 1], complex)/sqrt(2)
    r = np.outer(psi, psi.conj())
    q = star(a) @ a + star(b) @ b
    close(mean(r, q), 1, "wrong-parity example at the right mean")
    close(mean(r, np.diag([0, 1, 1, 0])), 0, "vanishing target probability")
    require(op(comm(pair, star(pair))) > .9, "ordering mistake detected")
    # One-particle number eigenstate and the maximally mixed state have the
    # same zero pair mean but distinct entropies, both at mean one.
    slater = np.diag([0., 1., 0., 0.])
    mixed = np.eye(4)/4
    close(mean(slater-mixed, pair), 0, "matched zero pair means")
    close(mean(slater-mixed, q), 0, "matched mean number")
    require(entropy(mixed)-entropy(slater) > 1, "entropy mismatch detected")
    print("Negative controls passed: empty target, order, entropy")


def pf(t):
    # Elementary recursion is sufficient for the small matrices below.
    if len(t) == 0:
        return 1.
    ans = 0j
    for j in range(1, len(t)):
        if t[0, j] != 0:
            keep = [i for i in range(1, len(t)) if i != j]
            ans += (-1)**(j+1)*t[0, j]*pf(t[np.ix_(keep, keep)])
    return ans


def projection(occ):
    m = 4
    eye = np.eye(16)
    a = [annihilator(m, i) for i in range(m)]
    c = [b for x in a for b in (x + star(x), 1j*(star(x)-x))]
    j0 = np.kron(np.eye(m), [[0., 1.], [-1., 0.]])
    # Rotate one Majorana per physical pair, then mix orbitals by a complex unitary.
    rot = (eye + c[0] @ c[2]) @ (eye + c[4] @ c[6])/2
    h = star(a[0]) @ a[3] + 1j*star(a[2]) @ a[1]
    w, u = np.linalg.eigh(h + star(h))
    rot = ((u * np.exp(.61j*w)) @ star(u)) @ rot
    weights = np.array([np.prod([p if (k >> i) & 1 else 1-p
                                 for i, p in enumerate(occ)]) for k in range(16)])
    logs = np.log(weights, out=np.zeros_like(weights), where=weights > 0)
    r = (rot * weights) @ star(rot)
    log_r = (rot * logs) @ star(rot)
    sqrt_r = (rot * np.sqrt(weights)) @ star(rot)
    dot_r = r @ (log_r + entropy(r)*eye)
    q = sum(star(x) @ x for x in a)
    close(mean(r, q), 2, "Gaussian at the target mean")
    require(op(comm(q, r)) > 1e-4, "pairing coherence")
    mat = np.array([[mean(r, x @ y) for y in c] for x in c]) - np.eye(8)
    dot = np.array([[mean(dot_r, x @ y) for y in c] for x in c])
    close(mat + mat.T, 0, "skew covariance")
    close(1 - np.linalg.norm(mat)**2/8, sum(p*(1-p) for p in occ), "deficit")
    fields = [a[0], star(a[0]), star(a[1]), a[1]]
    y = np.linalg.multi_dot(fields)
    left = np.triu([[mean(r, x @ z) for z in fields] for x in fields], 1)
    left -= left.T.copy()
    cross = np.array([[mean(r, x @ z) for z in c] for x in fields])
    test_sign = 0.
    coeffs = np.zeros(3, complex)
    for angle in [2*np.pi*k/9 for k in range(-4, 5)] + [np.pi]:
        d = np.cos(angle/2)*j0 - np.sin(angle/2)*mat
        dd = -np.sin(angle/2)*dot
        e = np.diag(np.exp(1j*angle*(np.diag(q)-2)))
        chi = pf(d)
        close(chi**2, np.linalg.det(d), "Pfaffian square")
        close(chi, mean(r, e), "counting Pfaffian")
        cross_t = np.sqrt(complex(-np.sin(angle/2)))*cross
        ins = pf(np.block([[left, cross_t], [-cross_t.T, d]]))
        close(ins, mean(r, y @ e), "ordered insertion Pfaffian")
        diff = 0j
        for i, j in combinations(range(8), 2):
            keep = [k for k in range(8) if k not in (i, j)]
            diff += (-1)**(i+j+1)*dd[i, j]*pf(d[np.ix_(keep, keep)])
        close(diff, mean(dot_r, e), "power derivative by minors")
        if abs(angle) < 1.5:
            term = cross_t @ np.linalg.solve(d, cross_t.T)
            close(ins, chi*pf(left + term), "Pfaffian block elimination")
            test_sign = max(test_sign, abs(ins-chi*pf(left - term)))
            close(diff, .5*chi*np.trace(np.linalg.solve(d, dd)), "log derivative")
        if angle != np.pi:
            coeffs += np.array([chi, ins, diff])/9
    require(test_sign > 1e-3, "reversed Schur sign rejected")
    p2 = np.diag(np.diag(q) == 2)
    p = mean(r, p2).real
    close(coeffs, np.array([p, mean(r, y @ p2), mean(dot_r, p2)]), "Fourier inversion")
    post = sqrt_r @ p2 @ sqrt_r / p
    sigma = p2 @ r @ p2 / p
    close(entropy(post), entropy(sigma), "posterior entropy")
    close(mean(post, log_r) + entropy(r), coeffs[2]/p, "conditional logarithm")
    require(entropy(sigma) >= -mean(post, log_r).real+log(p)-TOL, "projection entropy")
    drel = -entropy(post) - mean(post, log_r).real
    require(-TOL < drel <= -log(p)+TOL, "posterior relative entropy")
    print(f"Projection rank={sum(weights > 0)} p={p:.8f} D={drel:.8f} "
          f"-log(p)={-log(p):.8f} wrong_sign_rejected=True")


def paired_scaling():
    # K independent identical paired blocks, M=2K, N=K.
    # In each block rotate the vacuum and double occupancy by pi/4.
    p = .18
    b = (p*p + (1-p)**2)/2
    db = (2*p-1)*p*(1-p)*log(p/(1-p))
    alpha = (1-2*p)/2
    kernel = np.array([b, 1-2*b, b])
    prev = np.array([1.])
    for k in range(1, 1025):
        cur = np.convolve(prev, kernel)
        if k in (16, 64, 256, 1024):
            # P_l(j) = probability of a total deviation j in l blocks.
            pk = cur[k]
            conditional_energy = (b*prev[k] + (k-1)*alpha**2*older[k-2])/pk
            delta = conditional_energy - (b + (k-1)*alpha**2)
            log_shift = 2*k*db*(prev[k]-prev[k-1])/pk
            ratio = pk*sqrt(4*np.pi*k*b)
            require(abs(ratio-1) < 1/k, "paired central probability")
            require(abs(delta) < 1 and abs(log_shift) < 1, "paired insertions")
            print(f"Paired N={k} probability_ratio={ratio:.8f} "
                  f"energy_shift={delta:.8f} log_shift={log_shift:.8f}")
        older, prev = prev, cur


def sharpness():
    # beta=1, M=2N. Compute the exact gap without factorial overflow.
    for n in (16, 64, 256, 1024):
        gap = 2*n*log(2) - log(comb(2*n, n))
        remainder = gap - log(np.pi*n)/2
        require(0 < remainder < .13/n, "zero-H asymptote")
        print(f"Sharpness N={n} gap={gap:.8f} gap-0.5*log(pi*N)={remainder:.8f}")


if __name__ == "__main__":
    for case in ((4, 2), (5, 2), (5, 3), (5, 4)):
        example(*case)
    strict_entropy_test()
    negative_tests()
    projection((0.13, 0.29, 0.71, 0.44))
    projection((0., 0.23, 0.62, 1.))
    paired_scaling()
    sharpness()
    print("PASS: finite examples only, no official checker")
