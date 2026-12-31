"""Deterministic numerical cross-checks for PC-91637, not an official checker."""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import math
import numpy as np

T = math.pi / math.log(2)
I = np.eye(2)
K = np.kron
rng = np.random.default_rng(91637)


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def near(x, y, label):
    require(np.allclose(x, y, atol=2e-10, rtol=2e-10), label)


def dag(x):
    return x.conj().T


def projector(x):
    return np.outer(x, x.conj())


def psi(p):
    return projector(np.diag(np.sqrt(p)).ravel())


def moment(p, z=1j*T):
    return np.sum(p ** (1 + z))


def phases(p):
    return p ** (1j*T)


def random_matrix(n):
    return rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))


def unitary(n):
    return np.linalg.qr(random_matrix(n))[0]


def marginal(x, m, n, keep_first=True):
    tensor = x.reshape(m, n, m, n)
    return np.trace(tensor, axis1=1, axis2=3) if keep_first else np.trace(
        tensor, axis1=0, axis2=2)


def basis(d):
    vals, vecs = np.linalg.eigh(d)
    require(min(vals) > 1e-9, "faithful test density")
    return [np.outer(vecs[:, i], vecs[:, j].conj()) / (x*y)**0.25
            for i, x in enumerate(vals) for j, y in enumerate(vals)]


def inner(d, x, y):
    vals, vecs = np.linalg.eigh(d)
    root = (vecs * np.sqrt(vals)) @ dag(vecs)
    return np.trace(root @ dag(x) @ root @ y)


def pairing(delta, a, b):
    return np.array([[np.trace(delta @ K(dag(x), y)) for y in b] for x in a])


def test_phase_and_communication():
    q = np.array([2., 1.])/3
    for p in (np.array([.5, .5]), np.array([4., 1., 1., 1., 1.])/8):
        near(abs(moment(p)), 1, "source phase")
        require(-p @ np.log(p) > -q @ np.log(q), "entropy slack")
    near(abs(moment(q)), 1/3, "target phase")
    bound = (1 - abs(moment(q)))**2 / (4*(1+T*T))
    near(bound, 1/(9*(1+T*T)), "floor")
    # One bit of communication gives the forbidden target exactly.
    flip = I[::-1]
    source = psi(np.array([.5, .5]))
    filters = [np.diag(np.sqrt(q)), np.diag(np.sqrt(q[::-1]))]
    near(sum(dag(f) @ f for f in filters), I, "instrument")
    messages = [K(filters[0], I), K(flip @ filters[1], flip)]
    near(sum(m @ source @ dag(m) for m in messages), psi(q), "one bit")
    no_bit = [K(filters[0], I), K(flip @ filters[1], I)]
    wrong = sum(m @ source @ dag(m) for m in no_bit)
    require(1 - np.trace(wrong @ psi(q)).real > bound, "Bob needs the bit")
    print(f"PASS Bell and lattice witnesses, floor {bound:.12f}")
    print("PASS scope control, one communicated bit reaches the target")


def test_graph():
    # Both block moments vanish. The second block carries an extra uniform factor.
    r = np.array([.5, .25, .25])
    s = np.ones(3)/3
    v = np.array([.8, .2])
    p = K(s, v)
    d = [r, K(r, s)]
    edges = [v, K(s, p)]
    for a in range(2):
        near(np.sort(K(d[a], p)), np.sort(K(d[1-a], edges[a])), "block spectrum")
        near(moment(d[a]), 0, "zero moment")
    for z in [0, .2, .3 + .7j, 1j*T]:
        B = np.array([[0, moment(edges[0], z)], [moment(edges[1], z), 0]])
        near(np.linalg.det(B - moment(p, z) * I), 0, "continued determinant")
    y = [1, moment(s)]
    for a in range(2):
        near(phases(edges[a])*y[1-a], moment(p)*y[a], "edge alignment")
        near(phases(K(d[a], p)) / (moment(p)*y[a]),
             phases(K(d[a], p)) / (phases(p)[0]*y[a]), "source phase")
        # Compare the lifted phases after matching the actual eigenvalues.
        x, w = K(d[a], p), K(d[1-a], edges[a])
        left = K(phases(d[a])/y[a], np.ones(len(p)))
        right = K(phases(d[1-a])/y[1-a], np.ones(len(edges[a])))
        near(left[np.argsort(x)], right[np.argsort(w)], "conserved phase")
    broken = np.array([.7, .3])
    require(abs(moment(broken)*moment(edges[1]) - moment(p)**2) > .01,
            "row normalization alone cannot enforce the determinant")
    print("PASS two-block phase lift with zero moments and a broken-edge control")


def test_transpose():
    p = np.array([.8, .2])
    P = np.diag(p)
    fresh = basis(P)
    theta = pairing(psi(p), fresh, fresh)
    expected = np.eye(4)[[0, 2, 1, 3]]
    near(theta, expected, "matrix-unit transpose")
    near(theta, dag(theta), "adjoint")
    near(theta @ dag(theta), np.eye(4), "unitarity")
    u = np.array([[0., 1.], [0., 0.]])
    near(np.trace(psi(p) @ K(dag(u), u)), 0, "off-diagonal counterexample")
    near(inner(P, u, u), .4, "wrong identity prediction")
    for _ in range(32):
        x, y = random_matrix(2), random_matrix(2)
        near(np.trace(psi(p) @ K(dag(x), y)), inner(P, x, y.T), "fresh pairing")
        require(abs(inner(P, x, y.T) - inner(P, x, dag(y))) > 1e-7,
                "conjugate transpose must fail")
    D = np.diag([3., 3., .2]) @ unitary(3)
    op = K(dag(D), dag(theta))
    near(dag(op) @ op, K(D @ dag(D), np.eye(4)), "singular spaces")
    near(np.linalg.svd(op, compute_uv=False), [3.]*8 + [.2]*4, "multiplicities")
    print("PASS transpose, self-adjoint unitarity and top singular space")
    print("PASS negative controls, E12 paired with E12 gives 0 versus 0.4")
    print("PASS 32 complex pairs, conjugate transpose rejected")


def test_update():
    # Independent reference evolution in the original tensor bases.
    p = np.array([.7, .3])
    P = np.diag(p)
    weights = [.35, .65]
    fresh = basis(P)
    theta = pairing(psi(p), fresh, fresh)

    def local_data(branches):
        def step(x):
            return sum(w*marginal(u @ K(x, P) @ dag(u), 2, 2)
                       for w, u in zip(weights, branches))
        d = I/2
        for _ in range(200):
            d = step(d)
        near(d, step(d), "average stationarity")
        u = branches[0]
        require(np.linalg.norm(marginal(u @ K(d, P) @ dag(u), 2, 2) - d) > 1e-4,
                "need individually nonstationary branches")
        b = basis(d)
        mats = []
        for u in branches:
            columns = [dag(u) @ K(x, I) @ u for x in b]
            mats.append(np.array([[inner(K(d, P), K(x, y), c) for c in columns]
                                  for x in b for y in fresh]))
        gram = sum(w*dag(m) @ m for w, m in zip(weights, mats))
        eig = np.linalg.eigvalsh(gram)
        near(eig[-1], 1, "preserves identity")
        require(eig[-2] < .99999, "other directions strictly contract")
        return b, mats

    for _ in range(8):
        ua = [unitary(4), unitary(4)]
        ub = [unitary(4), unitary(4)]
        a, A = local_data(ua)
        b, B = local_data(ub)
        delta = random_matrix(4)
        delta += dag(delta)
        delta -= np.trace(delta)*np.eye(4)/4

        def direct(x):
            # A,B,fresh A,fresh B -> A,fresh A,B,fresh B, then discard fresh.
            inp = K(x, psi(p)).reshape((2,)*8).transpose(0, 2, 1, 3, 4, 6, 5, 7)
            out = sum(w*K(u, v) @ inp.reshape(16, 16) @ dag(K(u, v))
                      for w, u, v in zip(weights, ua, ub))
            return np.einsum("aibjcidj->abcd", out.reshape((2,)*8)).reshape(4, 4)

        def predicted(C, t):
            return sum(w*dag(x) @ K(C, t) @ y for w, x, y in zip(weights, A, B))

        C = pairing(delta, a, b)
        true = pairing(direct(delta), a, b)
        near(true, predicted(C, theta), "direct update versus (5)")
        require(np.linalg.norm(true - predicted(C, np.eye(4))) > 1e-4,
                "identity on the fresh space must fail")
        independent = dag(sum(w*x for w, x in zip(weights, A))) @ K(C, theta) @ sum(
            w*y for w, y in zip(weights, B))
        require(np.linalg.norm(true - independent) > 1e-4, "independent coins must fail")
        for _ in range(60):
            old = np.linalg.norm(C, 2)
            C = predicted(C, theta)
            require(np.linalg.norm(C, 2) <= old + 1e-10, "correlation contraction")
        require(np.linalg.norm(C) < 1e-6, "loss of traceless difference")
    print("PASS 8 complex two-branch channels, direct evolution versus (5)")
    print("PASS identity and independent-coin errors rejected, 60-step decay checked")


def test_equality_algebra():
    # A preserved two-level factor and a replaced two-level factor.
    # The branches prepare different states on R. The weighted mean is k.
    def power(x, z):
        values, vectors = np.linalg.eigh(x)
        return (vectors * values**z) @ dag(vectors)

    P = np.diag([.8, .2])
    u, v = unitary(2), unitary(2)
    d = u @ np.diag([2/3, 1/3]) @ dag(u)
    resets = [np.diag([.9, .1]), v @ np.diag([.3, .7]) @ dag(v)]
    weights = [.4, .6]
    k = sum(w*r for w, r in zip(weights, resets))
    alpha = K(d, k)
    mu = K(alpha, P)
    basis_a = basis(alpha)

    def F(x, r):
        # Trace the R factor against the branch state. Ignore the fresh input.
        return K(np.einsum('aibj,ji->ab', x.reshape(2, 2, 2, 2), r), np.eye(4))

    gram = np.zeros((16, 16), complex)
    for w, r in zip(weights, resets):
        vectors = [F(x, r) for x in basis_a]
        gram += w*np.array([[inner(mu, x, y) for y in vectors] for x in vectors])
    eig = np.linalg.eigvalsh(gram)
    near(eig[-4:], np.ones(4), "four equality directions")
    require(eig[-5] < .999, "no extra equality direction")
    x, y = K(random_matrix(2), I), random_matrix(4)
    for r in resets:
        near(F(x @ y, r), F(x, r) @ F(y, r), "left product")
        near(F(y @ x, r), F(y, r) @ F(x, r), "right product")
        for z in [-.25, .25, 1j*T, .2+.7j]:
            near(F(power(alpha, z) @ x @ power(alpha, -z), r),
                 power(mu, z) @ F(x, r) @ power(mu, -z), "modular orbit")
    print("PASS four-dimensional equality space, both product rules and (3)")


def test_correlated_return():
    # A static entangled L pair and a refreshing R pair. Pair order is L,R,target.
    # With probability 1/3 keep R and emit the source. Otherwise swap R and
    # source, applying the same random local sign to both of Alice's qubits.
    p = np.array([.8, .2])
    q = np.array([2., 1.])/3
    source = psi(p)
    signs = [np.eye(4), K(np.diag([1., -1.]), I)]
    weights = [.75, .25]
    stored = sum(w*u @ source @ dag(u) for w, u in zip(weights, signs))

    def emit(x):
        return (K(x, source) + 2*sum(
            w*K(u @ source @ dag(u), u @ x @ dag(u))
            for w, u in zip(weights, signs))) / 3

    joint = emit(stored)
    target = marginal(joint, 4, 4, False)
    near(marginal(joint, 4, 4), stored, "exact R return")
    near(K(psi(q), marginal(joint, 4, 4)), K(psi(q), stored), "full memory return")
    require(np.linalg.norm(joint - K(stored, target)) > .01, "correlations retained")
    dephased_L = np.diag([q[0], 0., 0., q[1]])
    near(marginal(K(psi(q), joint), 4, 16, False),
         marginal(K(dephased_L, joint), 4, 16, False), "invisible L dephasing")
    reset = K(np.diag(p), np.diag(p))
    require(np.linalg.norm(marginal(emit(reset), 4, 4, False) - target) > .01,
            "replacement must change the first target in this model")
    x = reset
    for n in range(1, 26):
        x = marginal(emit(x), 4, 4)
        near(x - stored, (reset - stored)/3**n, "geometric memory convergence")
    near(marginal(emit(x), 4, 4, False), target, "limiting target")
    print("PASS mixed entangled memory, correlated return and invisible dephasing")
    print("PASS initialization changes first output and recovers limiting target")


if __name__ == "__main__":
    test_phase_and_communication()
    test_graph()
    test_transpose()
    test_update()
    test_equality_algebra()
    test_correlated_return()
    print("All local checks passed. The theorem requires the written proof.")
