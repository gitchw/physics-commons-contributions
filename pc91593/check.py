"""Finite diagnostics for the PC-91593 partial result. Run with python -B check.py."""
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import floor, log2, prod, sqrt

import numpy as np

rng = np.random.default_rng(91593)
tol = 2e-10


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def random_matrix(*shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def op(a):
    return np.linalg.norm(a, ord=2)


def cap_tests():
    # Construct a known optimum independently: maximize a positive linear
    # functional, then set u to give that gradient for the concave objective.
    for i in range(600):
        rows, cols = rng.integers(1, 9, size=2)
        w = rng.integers(1, 8, size=rows).astype(float)
        v = rng.uniform(0, 2, size=cols)
        if i % 3 == 0:
            v[0] = 0
        caps = 2.0 ** rng.uniform(-8, 5, size=(rows, cols))
        caps[rng.random(caps.shape) < 0.2] = 0
        t = np.zeros_like(caps)
        room = np.ones(cols)
        for z in np.argsort(-w):
            t[z] = np.minimum(room, caps[z])
            room -= t[z]
        s = t @ (v ** 2)
        u = w * np.sqrt(s)
        optimum = w @ s
        # Check the linear dual by enumerating every possible cutoff.
        upper = sum(v[b]**2 * min(l + caps[:, b] @ np.maximum(w-l, 0)
                                     for l in [0, *w]) for b in range(cols))
        require(abs(upper-optimum) < tol, "cutoff")
        L = random_matrix(rows, cols)
        L /= np.linalg.norm(L, axis=1)[:, None]
        L *= np.sqrt(caps)
        L /= max(1, op(L))
        require(abs(u @ L @ v) <= sqrt(2)*optimum + tol, "scalar bound")
    for n in (2, 3, 17, 1024, 2**20):
        # One-row counterexample to a lossless scalar estimate.
        row_sq = [F(1, n+1), F(n, n+1)]
        caps = [F(1, n), F(n)]
        require(sum(row_sq) == sum(x/c for x, c in zip(row_sq, caps)) == 1,
                "sharp witness norms")
        ratio = F(4*n, n+1) / (n*min(1, caps[0]) + min(1, caps[1]))
        require(1 < ratio == F(2*n, n+1) < 2, "sharp witness ratio")
    print("PASS scalar lemma: 600 complex trials, ties, zero caps and weights")
    print("PASS negative: 5 exact one-row witnesses refute factor 1")


def projectors():
    # Rotated rank-one maximally entangled vector and rank-three complement.
    unitary = np.linalg.qr(random_matrix(2, 2))[0]
    vec = unitary.reshape(-1) / sqrt(2)
    p = np.outer(vec, vec.conj())
    return (p, np.eye(4)-p)


def flat(p):
    k = np.trace(p).real
    r = p.reshape(2, 2, 2, 2) / k
    return (op(p @ p - p) < tol and
            op(np.trace(r, axis1=1, axis2=3)-np.eye(2)/2) < tol and
            op(np.trace(r, axis1=0, axis2=2)-np.eye(2)/2) < tol)


def choi_after_alice(K):
    # K axes: V, Y, input. Vectorization order is input then Y.
    a = K.transpose(0, 2, 1).reshape(K.shape[0], -1)
    return a.T @ a.conj()


def quantum_tests():
    require(not flat(np.diag([1, 0, 0, 0])), "nonflat negative")
    h = np.array([.25, .75])
    a = np.array([[.4, .1], [.2, .3]])
    p = a[:, :, None] * np.array([[[.7, .3], [.1, .9]],
                                  [[.2, .8], [.9, .1]]])
    q = np.array([[.8, .2], [.3, .7]])  # b, y
    M = 2
    # V is the direct sum over x,y,j of rank 1 or 3 spaces.
    W = np.zeros((2, 2, 2, 16, 4, 2), complex)
    for x, y in product(range(2), repeat=2):
        offset = 8*x + 4*y
        for j, P in enumerate(projectors()):
            require(flat(P), "partial traces")
            val, e = np.linalg.eigh(P)
            e = e[:, val > .5]
            k = e.shape[1]
            w = sqrt(2/k) * e.T.reshape(k, 2, 2).transpose(0, 2, 1)
            require(op(choi_after_alice(w) - 2*P/k) < tol, "vectorization")
            W[x, y, j, offset:offset+k, 2*y:2*y+2] = w
            offset += k
    # Check the NS row bounds on arbitrary Bob-first factors:
    # B -> Y E is isometric, U E -> V has norm sqrt(M). This tests
    # the causal condition separately, without imposing a global norm.
    for _ in range(80):
        V = np.linalg.qr(random_matrix(4*5, 2))[0].reshape(4, 5, 2)
        A = random_matrix(16, 8*5)
        A = (sqrt(M)/op(A)*A).reshape(16, 2, 2, 2, 5)
        T = np.einsum("vxbie,oeb->xbvoi", A, V)
        L = np.einsum("xyjvoi,xbvoi->xyjb", W.conj(), T) / 2
        mass = (abs(V)**2).reshape(2, 2, 5, 2).sum(axis=(1, 2))
        row = np.einsum("xyjb,yb->xyj", abs(L)**2, 1/mass)
        require(np.all(row <= M*h + tol), "causal row")
    # Independent construction of the controlled contractions and erasure.
    for _ in range(40):
        caps = M*q[None, :, :, None]*h
        t = rng.uniform(.05, 1, size=(2, 2, 2, 2))*caps
        t /= np.maximum(1, t.sum(axis=(2, 3), keepdims=True))
        S = np.einsum("xb,xbyj->xyj", a, t)
        G = np.sqrt(p*S).sum()
        K = np.einsum("xbyj,xyjvoi->bvoxi", np.sqrt(t), W)
        for b in range(2):
            mat = K[b].reshape(16, 4, 4)
            require(op(mat.reshape(64, 4)) <= 1+tol, "splitting norm")
            sigma = np.diag(np.repeat(q[b]/2, 2))
            gap = M*np.kron(np.eye(4), sigma) - choi_after_alice(mat)
            require(np.linalg.eigvalsh(gap).min() >= -tol, "Choi cap")
        coeff = np.sqrt(a[:, :, None, None]*t/S[:, None])
        erase = np.repeat(coeff.transpose(1, 0, 2, 3).reshape(2, 8),
                          [1, 3]*4, axis=1)
        require(np.max(abs((erase**2).sum(axis=0)-1)) < tol, "erasure norm")
        target = np.einsum("xyj,xyjvoi->xivo", np.sqrt(p/2), W)
        pieces = np.einsum("xb,bvoxi,bv->bxivo", np.sqrt(a/2), K, erase)
        amps = [np.vdot(target, piece) for piece in pieces]
        require(abs(sum(amps) - G) < tol, "coherent target overlap")
        require(sum(abs(z)**2 for z in amps) < G**2-tol, "lost coherence")
    # At M=1 a single qubit Bell map has Choi eigenvalue 2, not 1/2.
    bell = np.eye(2).reshape(1, 2, 2)
    gap = np.eye(4)/2 - choi_after_alice(bell)
    require(abs(np.linalg.eigvalsh(gap).min()+1.5) < tol, "omitted h")
    print("PASS quantum: 80 causal factors, 40 Choi and coherent overlap tests")
    print("PASS negatives: product projector, dephased b, missing rank factor")


def tensor_probs(q, count):
    v = np.ones(1)
    for _ in range(count):
        v = np.kron(v, q)
    return v


def port_block(M, pairs, q, t):
    # For one x,b build the entire stacked instrument and apply it to the
    # normalized pairs, projecting unused systems after their return.
    dim = 2*len(q)
    sigma = np.repeat(q/2, 2)
    rest = tensor_probs(sigma, M-1)
    size = 2*dim**M
    mu = q[:, None]*np.array([.25, .75])
    g = np.divide(t, M*mu, out=np.zeros_like(t), where=mu > 0)
    require(np.max(g) <= 1+tol and t.sum() <= 1+tol, "port inputs")
    D = np.zeros((size, size), complex)
    blocks = []
    for i in range(M):
        axes = [0, i+1] + [s+1 for s in range(M) if s != i]
        order = np.arange(size).reshape([2]+[dim]*M).transpose(axes).ravel()
        for y in range(len(q)):
            for j, P in enumerate(pairs[y]):
                val, basis = np.linalg.eigh(P)
                k = int(round(val.sum()))
                phi = np.zeros((2, k, dim), complex)
                phi[:, :, 2*y:2*y+2] = (
                    basis[:, -k:].reshape(2, 2, k).transpose(0, 2, 1)/sqrt(k))
                B = sqrt(k)*phi.transpose(1, 0, 2).reshape(k, -1)
                placed = np.empty((k*len(rest), size), complex)
                placed[:, order] = np.kron(B, np.eye(len(rest)))
                D += g[y, j]*(placed.conj().T @ placed)
                blocks.append((i, y, j, order, phi, placed))
    eig, vec = np.linalg.eigh(D)
    keep = eig > 1e-11
    V = vec[:, keep]
    inv = (V/np.sqrt(eig[keep])) @ V.conj().T
    completeness = np.zeros_like(D)
    amplitudes = np.zeros((M, len(q), 2), complex)
    for i, y, j, order, phi, placed in blocks:
        A = sqrt(g[y, j])*placed @ inv
        completeness += A.conj().T @ A
        n = len(rest)
        arr = A[:, order].reshape(phi.shape[1], n, 2, dim, n)
        # Contraction with unused pair bras identifies both 'u' indices.
        selected = np.einsum("aurlu,u,l->ral", arr, rest, np.sqrt(sigma))/sqrt(2)
        alpha = np.vdot(phi, selected)
        amplitudes[i, y, j] = alpha
        require(abs(alpha.imag) < tol and
                alpha.real+tol >= sqrt(t[y, j]/(2*M-1)), "port overlap")
    require(np.linalg.norm(completeness - V @ V.conj().T) < tol, "support")
    return amplitudes, (0 < keep.sum() < size)


def port_tests():
    count, singular = 0, False
    for M in (1, 2, 4):
        ny = 1 if M == 4 else 2
        for mode in range(4):
            pairs = [projectors() for _ in range(ny)]
            a = np.array([.35, .65])
            p = rng.uniform(.01, 1, size=(ny, 2))
            p /= p.sum()
            q = rng.uniform(.1, 1, size=(2, ny))
            if mode == 1 and ny > 1:
                q[0, 1] = 0
            q /= q.sum(axis=1, keepdims=True)
            t = M*q[:, :, None]*np.array([.25, .75])
            if mode == 2:
                t[:, :, 1] = 0
            elif mode == 3:
                t *= rng.random(t.shape)
                t[0] = 0
            t /= np.maximum(1, t.sum(axis=(1, 2), keepdims=True))
            S = np.einsum("b,byj->yj", a, t)
            weights = a[:, None, None]*t
            bra = np.sqrt(np.divide(weights, S, out=np.zeros_like(t), where=S > 0))
            overlap = np.zeros(M, complex)
            for b in range(2):
                amp, rank_defect = port_block(M, pairs, q[b], t[b])
                singular |= rank_defect
                overlap += sqrt(a[b])*np.einsum("iyj,yj,yj->i", amp, bra[b], np.sqrt(p))
                count += 1
            G = np.sqrt(p*S).sum()
            require(np.vdot(overlap, overlap).real+tol >= G**2/(2-1/M),
                    "squared sum over classical outcomes")
    require(singular and count == 24, "singular port coverage")
    # Conjugating the wrong coefficients in (13) can kill a Bell overlap.
    phase = np.array([1, 0, 0, 1j])/sqrt(2)
    require(abs(np.vdot(phase, phase.conj())) < tol, "conjugation negative")
    print("PASS ports: 24 instruments at M=1,2,4, kernels and zero weights")
    print("PASS averaged fidelity lower bound and wrong-conjugation negative")


def type_tests():
    # Exhaust all binary (x,b,y,j) triples of positions, grouping sequences
    # directly. p(x,y,j) is consistent with a when y is the final B label.
    n, M = 3, 2**floor(3*F(9, 10))
    a = ((F(4, 10), F(1, 10)), (F(2, 10), F(3, 10)))
    h = (F(1, 4), F(3, 4))

    def p(x, y, j):
        t = F(7, 10) if x == y else F(1, 5)
        return a[x][y] * (t if j == 0 else 1-t)

    by_type = defaultdict(list)
    for seq in product(list(product(range(2), repeat=4)), repeat=n):
        by_type[tuple(sorted(seq))].append(tuple(zip(*seq)))
    active = set()
    for group in by_type.values():
        allowed = defaultdict(set)
        outputs = Counter()
        for x, b, y, j in group:
            allowed[b].add(y)
            outputs[x, b] += 1
        require(len(set(map(len, allowed.values()))) == 1, "N1 uniform")
        require(len(set(outputs.values())) == 1, "N2 uniform")
        n1, n2 = len(allowed[b]), outputs[x, b]
        cap = M * prod(h[w] for w in j) / n1
        active.add(n2*cap < 1)
        t = min(F(1, n2), cap)
        S = defaultdict(F)
        for x, b, y, j in group:
            S[x, y, j] += prod(a[l][i] for l, i in zip(x, b)) * t
        pin = sum(prod(a[l][i] for l, i in zip(x, b)) for x, b in outputs)
        pout = {k: prod(p(*z) for z in zip(*k)) for k in S}
        require(len(set(S.values())) == len(set(pout.values())) == 1,
                "type output uniformity")
        actual_squared = len(S)**2 * S[x, y, j] * pout[x, y, j]
        predicted = pin * sum(pout.values()) * min(1, n2*cap)
        require(actual_squared == predicted, "single-type overlap")
    require(active == {True, False} and len(by_type) == 816, "cap regimes")
    print("PASS exact types: 4096 strings, 816 joint types, both cap regimes")


def prefix_tests():
    def entropy(dist):
        return -sum(p*log2(p) for p in dist.values() if p > 0)

    def relative(dist, ref):
        return sum(p*log2(p/ref[key]) for key, p in dist.items() if p > 0)

    # Evaluate divergence directly from a nonuniform law on all (x,i,k).
    for d in (2, 3):
        L = log2(d)
        atoms = list(product(product(range(d), repeat=2), range(2), range(2)))
        a = {(x, (i, x[:i])): (.2, .8)[i]/d**2
             for x, i, k in atoms}
        p = {(x, (k, x[:2*k])): (.2, .8)[k]/d**2
             for x, i, k in atoms}
        for r in range(100):
            t = rng.random(len(atoms))**3
            if r == 0:
                t = np.array([float(i == 1 and x[0] == 0) for x, i, k in atoms])
            elif r == 1:
                t = np.array([{(0, 0): .2, (1, 0): .5, (1, 1): .3}.get((i, k), 0.)
                              for x, i, k in atoms])
            t /= t.sum()
            I, B, XB, XY, BY, XBY, K = [Counter() for _ in range(7)]
            for (x, i, k), mass in zip(atoms, t):
                b, y = (i, x[:i]), (k, x[:2*k])
                for table, key in zip((I, B, XB, XY, BY, XBY, K),
                                      (i, b, (x, b), (x, y), (b, y), (x, b, y), k)):
                    table[key] += mass
            di, do = relative(XB, a), relative(XY, p)
            cmi = entropy(XB)+entropy(BY)-entropy(B)-entropy(XBY)
            missing = I[1]*L-entropy(B)+entropy(I)
            reduced = (relative(I, [.2, .8]) + (2-I[1])*L
                       - entropy(XB)+entropy(B))
            require(abs(di-reduced-missing) < tol and missing >= -tol, "chain")
            require(di+cmi >= K[1]*L-tol and do >= relative(K, [.2, .8])-tol,
                    "prefix lower bounds")
            if r == 0:
                require(abs(di-reduced-L) < tol, "missing prefix witness")
            if r == 1:
                require(abs(di)+abs(cmi-.3*L)+abs(do-relative(K, [.2, .8])) < tol,
                        "coupling attains equality")
    print("PASS 200 prefix laws including equality and biased-prefix negatives")


def sw_tests():
    # Construct the actual weighted one-way matrix by enumerating letters.
    for d in (2, 3):
        for s in (.1, .4, 2/3, .8, .98):
            power = min(s/2, 1-s)
            p = np.array([.2, .8])
            w = p * np.array([1, d**(-power)])
            t = p * np.array([1, d**(power-s)])
            bound = w.sum()*t.sum()
            w /= w.sum()
            t /= t.sum()
            rows = {}
            for idx, (x, i, k) in enumerate(product(product(range(d), repeat=2),
                                                    range(2), range(2))):
                key = (i, x[:i], k, x[:2*k])
                row = rows.setdefault(key, np.zeros(4*d*d))
                denom = ((w[i]/d**2)**(1-s) * (t[k]/d**2)**s *
                         (w[i]/d**i)**s * (t[k]/d**(2*k))**(1-s))
                row[idx] = sqrt(p[i]*p[k]/denom)/d**2
            require(abs(op(np.stack(list(rows.values())))**2-bound) < tol,
                    "weighted matrix")
    d, p = 125, .8
    L = log2(d)

    def Z(s):
        return 1-p+p*d**(-s)

    def binary(v):
        return sum(x*log2(x/y) for x, y in ((v, p), (1-v, 1-p)) if x)

    require(F(9, 25)**2 < F(1, 5)+F(4, 5*d) == F(129, 625), "endpoint")
    for i in range(1001):
        r = i*p*L/1000
        if r <= L*p/d/Z(1):
            s = 1.
        elif i == 1000:
            s = 0.
        else:
            s = log2(p*(L-r)/((1-p)*r))/L
        v = p*d**(-s)/Z(s)
        exponent = binary(v) + max(0., v*L-r)
        require(abs(exponent - (-log2(Z(s))-s*r)) < tol, "dual")
        if i < 1000:
            s0 = 2/3 if s == 1 else s
            a = min(s0/2, 1-s0)
            lower = -log2(Z(a)*Z(s0-a))-s0*r
            require(lower > exponent + 1e-12, "strict inequality")
        else:
            require(abs(exponent) < tol, "threshold")
    # Forcing i=k gives strictly worse zero-rate cost in the symmetric
    # family: two binary divergences instead of one.
    require(Z(.5)**2 < Z(1), "fixed-label negative")
    print("PASS example: 10 explicit matrices, 1000 subthreshold rates, threshold")
    print("PASS negative: fixing the two labels loses the symmetric zero-rate optimum")
    print("Zero-rate feedback base = 129/625, one-way upper base = 81/625")


def entangled_example_tests():
    # Build rows directly from the input Bell vector and rotated target
    # purification for each x,k. Test the norm independently of (17).
    p = np.array([.2, .8])
    c0 = log2(4/3)

    def z(t):
        return .2+.8*2**(-t)

    for d in (2, 3):
        L = log2(d)
        Lp = L+log2(3)
        targets = {}
        for x, k in product(product(range(d), repeat=2), range(2)):
            P = projectors()[1-k]
            vals, base = np.linalg.eigh(P)
            rank = 3-2*k
            targets[x, k] = base[:, vals > .5].reshape(2, 2, rank)/sqrt(rank)
        for s in (.1, .4, 2/3, .8, .98):
            a = min(s*Lp/2, (1-s)*L)
            c = s*Lp-a
            w = p*np.array([1, 2**(-a)])/z(a)
            t = p*np.array([1, 2**(-c)])/z(c)
            rows = {}
            pos = 0
            for x, i, k in product(product(range(d), repeat=2), range(2), range(2)):
                rank = 3-2*k
                H = np.einsum("ru,rla->lua", np.eye(2)/sqrt(2),
                              targets[x, k].conj()).reshape(2, -1)
                denom = ((w[i]/(2*d**2))**(1-s) * (t[k]/(rank*d**2))**s *
                         (w[i]/d**i)**s * (t[k]/(2*d**(2*k)))**(1-s))
                for l in range(2):
                    key = (i, x[:i], k, x[:2*k], l)
                    row = rows.setdefault(key, np.zeros(16*d*d, complex))
                    row[pos:pos+2*rank] = H[l]*sqrt(p[i]*p[k]/denom)/d**2
                pos += 2*rank
            require(pos == 16*d*d, "quantum column count")
            norm_sq = op(np.stack(list(rows.values())))**2
            require(abs(norm_sq - 2**(-s*c0)*z(a)*z(c)) < tol, "quantum matrix")
    L, Lp = log2(125), log2(375)
    require(F(4, 3)*F(9, 25)**2 < F(1, 5), "quantum endpoint")
    for i in range(1001):
        r = i*(c0+.8*Lp)/1000
        if r-c0 <= Lp*.8/375/z(Lp):
            s = 1.
        elif i == 1000:
            s = 0.
        else:
            v = (r-c0)/Lp
            s = log2(4*(1-v)/v)/Lp
        v = .8*2**(-s*Lp)/z(s*Lp)
        value = v*log2(v/.8)+(1-v)*log2((1-v)/.2)+max(c0+v*Lp-r, 0)
        require(abs(value - (s*(c0-r)-log2(z(s*Lp)))) < tol,
                "quantum tilt")
        if i < 1000:
            test = 2/3 if s == 1 else s
            a = min(test*Lp/2, (1-test)*L)
            gap = test*(c0-r)-log2(z(a)*z(test*Lp-a))-value
            require(gap > 1e-12, "quantum gap")
        else:
            require(abs(value) < tol, "quantum threshold")
    print("PASS entangled family: 10 complex matrices, 1000 subthreshold rates, threshold")


if __name__ == "__main__":
    cap_tests()
    quantum_tests()
    port_tests()
    type_tests()
    prefix_tests()
    sw_tests()
    entangled_example_tests()
    print("PASS finite diagnostics only. No official checker or proof certification.")
