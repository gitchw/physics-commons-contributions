"""Small deterministic cross-checks for PC-91639. Run with python -B check.py."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction
from itertools import permutations
from math import comb, cos, pi, sin, sqrt
from functools import lru_cache
import numpy as np

TOL = 2e-10
I = np.eye(2, dtype=complex)
P = np.array([I, I[::-1], [[0, -1j], [1j, 0]], np.diag([1, -1])])
H = np.full((4, 4), 0.5) - np.eye(4)
F = np.array([[np.trace(p @ q @ p @ q).real / 4 for q in P] for p in P])
rng = np.random.default_rng(91639)


def require(ok, name):
    if not ok:
        raise AssertionError(name)


def close(x, y, name):
    require(np.max(np.abs(x - y)) < TOL, name)


def su():
    q = rng.normal(size=4)
    return np.einsum("a,aij->ij", q * [1, 1j, 1j, 1j] / np.linalg.norm(q), P)


def left(m, v):
    return np.einsum("ab,bjk->ajk", m, v)


def inverse(u, mutate=False):
    # Each D is one unconditional forward call surrounded by controlled Paulis.
    d = P @ u @ P
    e = np.zeros(8)
    e[0] = 1
    e[5:8] = -1 / sqrt(3)
    encode = np.eye(8) - np.outer(e, e)  # swap index 0 with flag-1 uniform
    swap = np.kron(P[1], np.eye(4))
    step = np.tile(d, (2, 1, 1))

    def shift(v):
        data = np.vstack([v, np.zeros_like(v)])
        data = left(swap @ encode, data)
        data = step @ data
        data = left(encode, data)
        close(data[4:], 0, "uncleared flag")
        return data[:4]

    def decode(v):
        return P @ left(F, v)

    v = left(H, d / 2)
    c = decode(v)[:, 0, 0]
    close(decode(v), c[:, None, None] * I, "catalyst load")
    v = left(F, P @ (c[:, None, None] * I))
    v = d @ left(H, shift(v))
    if not mutate:
        v[0] *= -1
    v = decode(left(H, shift(left(H, v))))
    return c, v


def test_inverse():
    us = [I, -I, *(1j * P[1:]), *(su() for _ in range(30))]
    for u in us:
        c, v = inverse(u)
        close(v, c[:, None, None] * u.conj().T, "catalytic inverse")
    print("PASS forward inverse and catalyst return, 35 gates, both basis columns")
    u = us[-1]
    try:
        inverse(u, True)
    except AssertionError as err:
        require(str(err) == "uncleared flag", "unexpected failure")
    else:
        raise AssertionError("missing phase flip went undetected")
    print("REJECT omitted phase flip in the inverse circuit")


def dicke(u, r):
    # Literal tensor powers projected on normalized Hamming-weight classes.
    t = np.ones((1, 1))
    for _ in range(r):
        t = np.kron(t, u)
    b = np.zeros((2**r, r+1))
    for j in range(2**r):
        a = j.bit_count()
        b[j, a] = 1 / sqrt(comb(r, a))
    return b.T @ t @ b


def degrees(m):
    return range(m % 2, m + 1, 2)


def program(u, m, k):
    parts = []
    for r in degrees(m):
        c = 2 * sin((r+1)*pi/(k+2)) / sqrt(k+2)
        parts.append(c * dicke(u, r).ravel() / sqrt(r+1))
    return np.concatenate(parts)


def design(g, m):
    # Independent polynomial formula for Sym^r at all quadrature nodes.
    cols = []
    for r in degrees(m):
        for a in range(r+1):
            for b in range(r+1):
                z = 0
                for j in range(max(0, a+b-r), min(a, b)+1):
                    z += (comb(b, j)*comb(r-b, a-j) * g[:, 1, 1]**j
                          * g[:, 0, 1]**(b-j) * g[:, 1, 0]**(a-j)
                          * g[:, 0, 0]**(r-a-b+j))
                cols.append(z.conj() * sqrt((r+1)*comb(r, b)/comb(r, a)))
    return np.stack(cols, axis=1)


@lru_cache(None)
def transfer(k):
    # Haar integration on S^3. Two phase grids and a uniform squared radius.
    l = 2*k + 1
    roots = np.exp(2j*pi*np.arange(l)/l)
    x, w = np.polynomial.legendre.leggauss(k + 1)
    t, a, b = np.meshgrid((x+1)/2, roots, roots, indexing="ij")
    z = np.sqrt(t.ravel().real)*a.ravel()
    y = np.sqrt(1-t.ravel().real)*b.ravel()
    g = np.array([[z, y], [-y.conj(), z.conj()]]).transpose(2, 0, 1)
    weights = np.repeat(w / (2*l*l), l*l)
    src, dst = design(g, k-1), design(g, k)
    for f in [src, dst]:
        close(f.conj().T @ (weights[:, None]*f), np.eye(f.shape[1]), "Gram")
    m = np.einsum("gi,gab,gj,g->iajb", dst.conj(), g, src, weights,
                  optimize=True).reshape(2*dst.shape[1], 2*src.shape[1])
    close(m.conj().T @ m, np.eye(m.shape[1]), "isometry")
    return m


def check_transfer():
    singlet = np.array([0, 1, -1, 0]) / sqrt(2)
    for k in range(1, 8):
        m = transfer(k)
        for u in (I, -I, 1j*P[2], su(), su(), su()):
            close(np.kron(u, u) @ singlet, singlet, "singlet")
            s, t = program(u, k-1, k), program(u, k, k)
            for v in [s, t]:
                close(np.vdot(v, v), 1, "program norm")
            block = np.kron(t.conj(), I) @ m @ np.kron(s[:, None], I)
            close(block, cos(pi/(k+2))*u, "one-gate block")
    print("PASS Haar quadrature vs tensor powers, K=1..7, 42 one-gate blocks")
    require(np.linalg.norm(block - cos(pi/(k+2))*u.conj().T) > 0.1, "adjoint")
    print("REJECT adjoint in place of the forward gate")

def route(x, mat, i):
    # Layout is (flag, programs..., target output, target input).
    z = np.moveaxis(x, [i+1, -2], [0, 1])
    y = mat @ z.reshape(mat.shape[1], -1)
    return np.moveaxis(y.reshape(z.shape), [0, 1], [i+1, -2])


def product(items):
    v = np.ones(1)
    for z in items:
        v = np.kron(v, z)
    return v


def reflect(x, w):
    y = x.reshape(w.size, 4)
    return (2*w[:, None]*(w.conj() @ y) - y).reshape(x.shape)


def all_orders(us, k, omit_attenuation=False):
    n = len(us)
    m = transfer(k)
    a, b = m.shape
    # Explicit self-adjoint unitary completion of the local isometry.
    t = np.block([[np.zeros((b, b)), m.conj().T],
                  [m, np.eye(a)-m @ m.conj().T]])
    close(t.conj().T @ t, np.eye(a+b), "completed transfer")
    dim = (a+b)//2
    zero = np.array([1, 0])
    start = product([zero] + [np.pad(program(u, k-1, k), (0, a//2)) for u in us])
    goal = product([zero] + [np.pad(program(u, k, k), (b//2, 0)) for u in us])
    amp = cos(pi/(k+2)) ** n
    require(amp >= 0.5 - 1e-14, "threshold")
    h = 1 if omit_attenuation or n in (1, 2) else 0.5/amp
    require(not (n in (1, 2)) or abs(amp-0.5) < 1e-14, "small n equality")
    r = np.array([[h, -sqrt(1-h*h)], [sqrt(1-h*h), h]])

    def processor(x, order, adj=False):
        y = np.tensordot(r.T if adj else r, x, axes=1)
        for i in reversed(order) if adj else order:
            y = route(y, t, i)
        return y

    env = []
    ideal = []
    for order in permutations(range(n)):
        w = I
        for i in order:
            w = us[i] @ w
        x = (start[:, None, None]*I).reshape((2,) + (dim,)*n + (2, 2))
        y = processor(x, order)
        z = processor(-reflect(y, goal), order, True)
        final = processor(reflect(z, start), order).reshape(-1, 2, 2)
        if omit_attenuation:
            require(np.linalg.norm(final - goal[:, None, None]*w) > 0.01, "scale")
            return
        close(final, goal[:, None, None]*w, "final isometry")
        env.extend(final.transpose(2, 0, 1))
        ideal.extend(w.T)
    # Trace out the same environment for each pair of branch/input columns.
    actual = np.einsum("pea,qeb->pqab", np.array(env), np.conj(env), optimize=True)
    wanted = np.einsum("pa,qb->pqab", ideal, np.conj(ideal))
    close(actual, wanted, "full channel")
    print(f"PASS n={n}, K={k}, orders={len(ideal)//2}, matrix units={len(ideal)**2}")
    return actual


def channels():
    us = [su() for _ in range(3)]
    all_orders(us[:1], 1)
    all_orders(us[:2], 2)
    actual = all_orders(us, 3)
    all_orders(us, 3, True)
    print("REJECT omitted amplitude scaling at n=3")
    damaged = actual.copy()
    damaged[:2, 2:] = damaged[2:, :2] = 0
    for j in range(0, 12, 2):
        sl = slice(j, j+2)
        close(actual[sl, sl], damaged[sl, sl], "diagonal control")
    require(np.max(np.abs(damaged - actual)) > 0.1, "order record")
    print("REJECT leaked order bit despite unchanged diagonal control blocks")
    phases = np.exp(1j*np.array([0.29, -0.73, 1.11]))
    branches = []
    for order in permutations(range(3)):
        w = I
        for i in order:
            w = (phases[i]*us[i]) @ w
        branches.extend(w.T)
    close(actual, np.einsum("pa,qb->pqab", branches, np.conj(branches)), "U(2)")
    print("PASS comparison to phased U(2) target on every n=3 matrix unit")


def compiled_pair():
    # n=K=2. Complete each preparation to a physical 16-dimensional unitary.
    # Use the catalyst circuit's effective output on BOTH basis columns.
    # A label has one forward load, one program query, two reversals
    # costing 3*(2+1), and two restorations costing 2+1.
    gates = [np.exp(0.39j)*su(), np.exp(-1.13j)*su()]
    inverse_gates = []
    for u in gates:
        c, v = inverse(u)
        close(np.vdot(c, c), 1, "unit catalyst")
        eff = np.tensordot(c.conj(), v, axes=1)
        close(v, c[:, None, None]*eff, "separable catalyst")
        inverse_gates.append(eff)

    def prep(m, op, reverse=False):
        # Columns for the program code inside m qubits plus a multiplicity space.
        if m == 1:
            vectors = np.kron(I, np.eye(8)[:, :2])
            offset = 0
        else:
            triplet = np.array([[1, 0, 0], [0, 1/sqrt(2), 0],
                                [0, 1/sqrt(2), 0], [0, 0, 1]])
            singlet = np.array([0, 1, -1, 0])/sqrt(2)
            vectors = np.column_stack([np.kron(singlet, np.eye(4)[3]),
                                       np.kron(triplet, np.eye(4)[:, :3])])
            offset = 4
        size = vectors.shape[1]
        basis = np.linalg.qr(vectors, mode="complete")[0]
        basis[:, :size] = vectors
        basis = np.roll(basis, offset, axis=1)
        close(basis.conj().T @ basis, np.eye(16), "known basis")
        start = np.pad(program(I, m, 2), (offset, 16-size-offset))
        diff = np.eye(16)[0]-start
        rotate = np.eye(16)-2*np.outer(diff, diff.conj())/np.vdot(diff, diff)
        layer = np.kron(op, np.eye(8)) if m == 1 else np.kron(np.kron(op, op), np.eye(4))
        block = basis.conj().T @ layer @ basis
        return rotate @ block if reverse else block @ rotate

    def joint(a, b):
        return np.kron(a, b)

    fw = {m: joint(*(prep(m, u) for u in gates)) for m in [1, 2]}
    rv = {m: joint(*(prep(m, v, True) for v in inverse_gates)) for m in [1, 2]}
    phase = 2*np.diag(np.arange(256) == 0) - np.eye(256)
    m = transfer(2)
    t = np.eye(32, dtype=complex)
    t[:28, :28] = np.block([[np.zeros((8, 8)), m.conj().T],
                            [m, np.eye(20)-m @ m.conj().T]])

    def run(x, order):
        y = x.reshape(1, 16, 16, 2, 2)
        for i in order:
            y = route(y, t, i)
        return y.reshape(256, 4)

    actual, wanted = [], []
    for i, j in [(0, 1), (1, 0)]:
        x = fw[1][:, :1] * I.reshape(1, 4)
        y = run(x, (i, j))
        z = run(-fw[2] @ phase @ rv[2] @ y, (j, i))
        out = run(fw[1] @ phase @ rv[1] @ z, (i, j))
        actual.extend(out.reshape(256, 2, 2).transpose(2, 0, 1))
        wanted.extend((gates[j] @ gates[i]).T)
    close(np.einsum("pea,qeb->pqab", actual, np.conj(actual)),
          np.einsum("pa,qb->pqab", wanted, np.conj(wanted)), "compiled pair")
    print("PASS n=2 explicit preparations, forward-only inverse updates and U(2) channel")


def budget():
    n, k = 4096, 169
    z = Fraction(22, 7)/(k+2)
    require(2*(1-z*z/2)**n > 1, "K too small")
    z = Fraction(314, 100)/(k+1)
    require(2*(1-z*z/2+z**4/24)**n < 1, "K-1 check")
    total = n*(k-1 + 1 + (3*k+k) + (3*(k-1)+k-1))
    require(total == n*(9*k-4) < n*(n+1)//2, "budget")
    print(f"PASS rational cutoff n={n}, K={k}, calls={total}, word bound={n*(n+1)//2}")
    print("REJECT K=168 at n=4096 by rational cosine upper bound")


def audit_overlap():
    # Optimize the averaged overlap over EVERY contraction by trace norm.
    # The formula uses samples of normalized programs, not CG intertwiners.
    l = 15
    angles = np.exp(2j*pi*np.arange(l)/l)
    nodes, weights = np.polynomial.legendre.leggauss(7)
    t, x, y = np.meshgrid((nodes+1)/2, angles, angles, indexing="ij")
    z = np.sqrt(t.ravel().real)*x.ravel()
    a = np.sqrt(1-t.ravel().real)*y.ravel()
    g = np.array([[z, a], [-a.conj(), z.conj()]]).transpose(2, 0, 1)
    w = np.repeat(weights/(2*l*l), l*l)
    data = {}
    for d in range(7):
        r = design(g, d)
        data[d] = r[:, -(d+1)**2:].conj()/sqrt(d+1)

    def norm_opt(p, q):
        for f in p, q:
            close((abs(f)**2).sum(axis=1), 1, "normalized lifts")
        v = np.einsum("ga,gb,gji,g->aibj", p, q.conj(), g.conj(), w/2,
                      optimize=True).reshape(2*p.shape[1], -1)
        return np.linalg.svd(v, compute_uv=False).sum()

    def mixed(d):
        vals = []
        for j in range(d+1):
            v = rng.standard_normal(j+1)+1j*rng.standard_normal(j+1)
            vals.append(data[j].reshape(len(g), j+1, j+1) @ (v/np.linalg.norm(v)))
        return np.concatenate(vals, axis=1)/sqrt(d+1)

    for d in range(7):
        for e in range(7):
            k = min(max(d, e), min(d, e)+1)
            b = norm_opt(mixed(d), mixed(e))
            require(b < cos(pi/(k+2))+TOL, "unequal cutoffs")

    for k in range(1, 7):
        def optimal(m):
            return np.concatenate([data[r]*2*sin((r+1)*pi/(k+2))/sqrt((k+2)*(r+1))
                                   for r in degrees(m)], axis=1)
        opt = norm_opt(optimal(k-1), optimal(k))
        close(opt, cos(pi/(k+2)), "trace norm optimum")
        require(opt > cos(pi/(k+1))+0.001, "spurious smaller ceiling")
    print("PASS optimized Haar overlaps, 49 mixed pairs and 6 saturating sine pairs")
    print("REJECT replacing k+2 by k+1 in the single-label ceiling")


def phase_rounds():
    for r in range(1, 8):
        theta = pi/(4*r+2)
        for angle in (theta, 0.96*theta):
            s = np.array([sin(angle), cos(angle)])
            v = s.copy()
            for _ in range(r):
                v[0] *= -1
                v -= 2*s*(s @ v)
            close(abs(v[0]), sin((2*r+1)*angle), "rotation")
            if angle < theta:
                require(abs(v[1]) > 0.05, "insufficient angle")
            else:
                close(v[1], 0, "sharp angle")
        for _ in range(24):
            v = s.astype(complex)
            for a, b in rng.uniform(0, 2*pi, size=(r, 2)):
                v[0] *= np.exp(1j*a)
                v += (np.exp(1j*b)-1)*s*(s @ v)
            require(abs(v[0]) <= sin((2*r+1)*angle)+TOL, "phase upper bound")
    print("PASS sharp rotation thresholds r=1..7 and 168 phased sequences below threshold")
    print("REJECT exact success at 96 percent of each threshold angle")


def degree_test():
    # Common input g(t) = diag(exp(it), exp(-it)) at every label.
    # Measuring a rotated GHZ coordinate gives cos(d*t)^2.
    def mul(p, q):
        ans = {}
        for a, x in p.items():
            for b, y in q.items():
                ans[a+b] = ans.get(a+b, 0) + x*y
        return {k: v for k, v in ans.items() if v}

    def prob(degs):
        t = {0: 1}
        for d in degs:
            if d:
                t = mul(t, {-2*d: Fraction(1, 4), 0: Fraction(1, 2),
                            2*d: Fraction(1, 4)})
        return t

    def echo(p, h):
        # h = |omega-1|^2
        q = mul(p, p)
        return {k: int(k == 0) + h*(q.get(k, 0)-p.get(k, 0))
                for k in set(p) | set(q) | {0}}

    for u, v in [([1, 2], [2, 3]), ([0, 0], [1, 1]), ([2, 1, 3], [1, 2, 2])]:
        p, q = prob(u), prob(v)
        joint = p
        for r in range(1, 4):
            joint = mul(mul(joint, echo(q, 2)), echo(p, 4))
            top = 2*sum(u)+4*r*(sum(u)+sum(v))
            require(max(joint) == top == -min(joint), "joint degree")
    require(mul({0: 1}, echo(p, 0)) == {0: 1}, "identity phase")
    print("PASS exact Laurent degrees of 9 joint tests, including a constant input ray")
    print("REJECT charging a zero-angle phase as a nontrivial phase")


def allocation():
    # Machin's formula with alternating-series brackets, then Taylor bounds.
    def atan_bounds(x):
        q = sum(Fraction((-1)**j, (2*j+1)*x**(2*j+1)) for j in range(10))
        return q, q+Fraction(1, 21*x**21)
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    scale = 10**13

    def bracket(k):
        x, y = lo/(k+2), hi/(k+2)
        lower = 1-y**2/2+y**4/24-y**6/720
        upper = 1-x**2/2+x**4/24
        return int(scale*lower), int(scale*upper)+1

    n, j = 4096, 931
    a, b = bracket(168)
    c, d = bracket(169)
    require(2*a**j*c**(n-j) > scale**n, "balanced feasible")
    require(2*b**(j+1)*d**(n-j-1) < scale**n, "balanced failure")
    h = 169*n-j
    require(h == 691293 and 9*h-4*n == 6205253, "balanced cost")
    require(202**2 < 10*n <= 203**2 and n*(15*203-9) == 12435456, "prior")
    require(2**81 > 5**25, "round coefficient")
    print("PASS n=4096 lengths 168 x 931 and 169 x 3165, H=691293")
    print("PASS exact forward totals, balanced 6205253 vs prior formula 12435456")
    print("REJECT H=691292 via rational upper bound on best balanced product")


if __name__ == "__main__":
    print("PC-91639 | local numerical tests (max entry < 2e-10) and exact budget")
    test_inverse()
    check_transfer()
    channels()
    compiled_pair()
    budget()
    audit_overlap()
    phase_rounds()
    degree_test()
    allocation()
    print("PASS | supplemental checks only")
