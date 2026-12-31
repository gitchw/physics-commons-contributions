"""Exact local verifier for PC-91526. Python 3.10+ with NumPy."""
import itertools as it
from math import comb
from fractions import Fraction as F
import numpy as np

X = range(16)
bits = (1, 2, 4, 8)


def need(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def subspaces():
    # extend one ordered basis for each binary subspace
    spaces = {(0,): [0]}
    for k in range(5):
        yield k, spaces
        nxt = {}
        for s, order in spaces.items():
            for b in X:
                if b not in s:
                    a = order + [i ^ b for i in order]
                    nxt[tuple(sorted(a))] = a
        spaces = nxt


def stabilizers():
    rows = []
    for k, spaces in subspaces():
        t = np.array(list(it.product(range(2), repeat=k)), dtype=np.int64)
        q = [2*t[:, i]*t[:, j] for i, j in it.combinations(range(k), 2)]
        coeff = np.array(list(it.product(*([range(4)]*k + [range(2)]*len(q)))),
                         dtype=np.int64)
        table = (coeff @ np.column_stack([t]+q).T) % 4
        for s, order in spaces.items():
            for b in X:
                if b == min(b ^ v for v in s):
                    a = np.full((len(table), 16), 4, dtype=np.int8)
                    a[:, [b ^ v for v in order]] = table
                    rows.append(a)
    rays = np.vstack(rows)
    need(rays.shape == (36720, 16), 'ray count')
    return rays


def key(rays):
    # base five, stripping the global phase at the first supported index
    ok = rays != 4
    first = rays[np.arange(len(rays)), ok.argmax(axis=1)]
    return np.where(ok, (rays - first[:, None]) % 4, 4) @ (5**np.arange(16, dtype=np.int64))


def gates(k, off):
    # Each gate fixes A and B as rays. A subgroup suffices.
    for i, j in it.permutations(bits, 2):
        if i >= (1 << (k+off)) or j < (1 << k):
            yield [x ^ (j if x & i else 0) for x in X], 0
    for i in bits:
        if i >= (1 << k):
            yield list(X), [int(bool(x & i)) for x in X]
    for i, j in it.combinations(bits, 2):
        if j >= (1 << k):
            yield list(X), [2*int(bool(x & i) and
                                    (bool(x & j) != (off and j == 1 << k)))
                            for x in X]


def vectors(rays):
    # Gaussian integers of squared norm 16
    d = (rays != 4).sum(axis=1)
    scale = {1 << k: (1+1j)**(4-k) for k in range(5)}
    return np.array([scale[u] for u in d])[:, None]*np.array([1, 1j, -1, -1j, 0])[rays]


def representatives():
    rays = stabilizers()
    h = key(rays)
    need(len(set(h)) == len(rays), 'duplicate ray')
    vec = vectors(rays)
    a = 4*np.eye(16, dtype=complex)[0]
    for off, ks in [(False, range(4, 0, -1)), (True, range(4))]:
        for k in ks:
            b = np.zeros(16, dtype=complex)
            b[int(off) << k:(1+int(off)) << k] = (1+1j)**(4-k)
            def sq(z):
                return (z.conj()*z).real
            x, y = sq(vec @ a.conj()), sq(vec @ b.conj())
            if off:
                filt = (x == 0) & (y == 0)
            else:
                m = 256 >> k
                filt = ((x == 0) | (x >= m)) & ((y == 0) | (y >= m))
            indices = np.flatnonzero(filt)
            indices = indices[h[indices].argsort()]
            keys = h[indices]
            sub = rays[indices]
            conj = key(np.where(sub == 4, 4, (-sub) % 4))
            trans = [np.searchsorted(keys, conj)]
            need(np.array_equal(keys[trans[-1]], conj), 'conjugation')
            if not off:
                # H on the k free bits swaps the two fixed rays
                walsh = np.array([[0 if i >> k != j >> k else
                                   (-1)**(i & j).bit_count() for i in X] for j in X])
                t = vec[indices] @ walsh
                u = t * t[np.arange(len(t)), (t != 0).argmax(axis=1), None].conj()
                q = np.full(u.shape, 4, dtype=np.int8)
                for j in range(4):
                    q[(u*(-1j)**j).real > 0] = j
                need(np.all((u.real == 0) | (u.imag == 0)), 'nonaxial phase')
                swap = key(q)
                trans.append(np.searchsorted(keys, swap))
                need(np.array_equal(keys[trans[-1]], swap), 'swap')
            for perm, diag in gates(k, off):
                for fixed in (a, b):
                    img = fixed[perm]*np.array([1, 1j, -1, -1j])[diag]
                    need(abs(np.vdot(fixed, img)) == 16, 'wrong pair stabilizer')
                p = sub[:, perm]
                dst = key(np.where(p == 4, 4, (p + diag) % 4))
                move = np.searchsorted(keys, dst)
                need(np.array_equal(keys[move], dst), 'gate action')
                trans.append(move)
            # Connected components via repeated min propagation on permutations
            lab = np.arange(len(indices))
            while True:
                prev = lab.copy()
                for move in trans:
                    lab = np.minimum(lab, lab[move])
                if np.array_equal(lab, prev):
                    break
            need(np.array_equal(lab[lab], lab), 'representative assignment')
            reps = indices[lab == np.arange(len(lab))]
            out = []
            for i in reps:
                v = np.stack([a, b, vec[i]])
                g = v.conj() @ v.T
                det = (4096-16*(sq(g[0,1])+sq(g[1,2])+sq(g[2,0]))
                       + 2*(g[0,1]*g[1,2]*g[2,0]).real)
                if det > 0:
                    out.append(v)
            yield ('O' if off else 'N')+str(k), len(indices), len(reps), out



def multi(n, d):
    if n == 1:
        return [(d,)]
    return [(i,)+v for i in range(d+1) for v in multi(n-1, d-i)]


def sums(n, d):
    src = np.array(multi(n, d))
    dst = {v: i for i, v in enumerate(multi(n, 2*d))}
    return np.array([dst[tuple(v)] for v in (src[:, None]+src).reshape(-1, n)])


mon8 = np.array(multi(5, 8))
i1, i2, i4 = [sums(5, d) for d in (1, 2, 4)]
perms = np.array([[i ^ a for i in X] for a in X for b in X])
phases = np.array([[(1j**((a & b).bit_count() % 2)) *
                    (-1)**(((i ^ a) & b).bit_count()) for i in X] for a in X for b in X])
scale, target = 1000, 2152


def polynomial(w):
    # w has 5 rows: 1 fixed coefficient and 4 real coordinates
    w = w[::-1]  # multi(5, 1) enumerates the unit vectors in reverse
    z = w[:, perms]*phases
    p = (z.transpose(1, 0, 2) @ w.conj().T).real.astype(np.int64)
    q = np.zeros((256, 15), dtype=np.int64)
    np.add.at(q.T, i1, p.reshape(256, -1).T)
    s = np.zeros((256, 70), dtype=np.int64)
    np.add.at(s.T, i2, (q[:, :, None]*q[:, None]).reshape(256, -1).T)
    acc = scale*(s.T @ s) - target*np.outer(s[0], s[0])
    out = np.zeros(len(mon8), dtype=np.int64)
    np.add.at(out, i4, acc.ravel())
    return out


def bern(j, k):
    # coefficient j of x^k on [-1,1]
    return (280//comb(8, k))*sum((-1)**(k-i)*comb(j, i)*comb(8-j, k-i)
                                 for i in range(k+1))


T = np.array([[bern(j, k) for j in range(9)] for k in range(9)], dtype=np.int64)
L = np.array([[comb(j, i) << (8-j) for j in range(9)] for i in range(9)], dtype=np.int64)
LR = np.concatenate([L, L[::-1, ::-1]], axis=1).astype(np.float64)


def initial(poly):
    need(sum(abs(int(i)) for i in poly) < 2**63//280-10000, 'transform range')
    a = np.zeros((9,)*4, dtype=np.int64)
    a[tuple(mon8[:, 1:].T)] = poly
    for j in range(4):
        a = (np.moveaxis(a, 0, -1) @ T)//280
    need(int(abs(a).max())+900 < 2**45, 'split range')
    return (a - 820).astype(np.float64)


def chart(v, i):
    a, b, c = np.roll(v, -i, axis=0)
    return np.stack([a, b, 1j*b, c, 1j*c])



def in_span(v, all_v):
    # Projection via the adjugate of the Gram matrix
    g = v.conj() @ v.T
    a, b, c = g[0, 1], g[0, 2], g[1, 2]
    m = np.array([[256-c*c.conj(), b*c.conj()-16*a, a*c-16*b],
                  [0, 256-b*b.conj(), a.conj()*b-16*c],
                  [0, 0, 256-a*a.conj()]])
    m += np.triu(m, 1).T.conj()
    det = (m @ g)[0, 0].real
    need(np.array_equal(m @ g, det*np.eye(3)) and det > 0, 'adjugate')
    z = all_v.conj() @ v.T
    return all_v[((z @ m)*z.conj()).real.sum(axis=1) == 16*det]


def spikes(sub):
    out = []
    for b, a in it.combinations(sub, 2):
        z = np.vdot(b, a)
        if (z*z.conj()).real == 16:
            for t in (-787+616j, -787-616j):
                out.append(1000*b + t*(z.conjugate()/4)*a)
    return np.array(out).reshape(-1, 16)


def caps(w, sp):
    # at any vertex h, h^T M h < 0 implies a squared sine below 16/10000
    if not len(sp):
        return None
    norm = (sp.conj()*sp).real.sum(axis=1).astype(np.int64)
    g = (w.conj() @ w.T).real.astype(np.int64)
    z = sp.conj() @ w.T
    m = (9984*norm[:, None, None]*g -
         10000*(z[:, :, None].conj()*z[:, None, :]).real.astype(np.int64))
    need(int(abs(m).max())*25*256**2 < 2**63, 'cap range')
    return m[(m.diagonal(axis1=1, axis2=2)[:, 1:] >= 0).all(axis=1)]


corners = np.array(list(it.product((0, 2), repeat=4)), dtype=np.int64)


def in_cap(m, lo, den):
    u = np.empty((16, 5), dtype=np.int64)
    u[:, 0] = den
    u[:, 1:] = corners+lo
    return (((u @ m)*u).sum(axis=2).max(axis=1) < 0).any()


def certify(a, m, stats, lo=(-1,)*4, depth=0):
    if a.min() > 0:
        stats[0] += 1
        return
    if depth % 4 == 0:
        d = 1 << (depth//4)
        r, s, x, y = (max(i, -i-2, 0) for i in lo)
        if max(r*r+s*s, x*x+y*y) > d*d:
            stats[1] += 1
            return
        if depth >= 20 and m is not None and in_cap(m, lo, d):
            stats[2] += 1
            return
    need(depth < 32, ('unresolved', lo, depth, a.min()))
    nxt = np.floor(np.moveaxis(a, 0, -1).reshape(-1, 9) @ LR * (1/256)).reshape(9,9,9,18)
    j = depth % 4
    for i in (0, 1):
        child = lo[:j]+(2*lo[j]+2*i,)+lo[j+1:]
        certify(nxt[..., i*9:(i+1)*9], m, stats, child, depth+1)



def pauli(a, b, w):
    p = 1j**((a & b).bit_count() % 2)
    return [p*(-1)**((b & (i ^ a)).bit_count())*w[i ^ a] for i in X]


def positive(M):
    # Sylvester criterion by fraction-free elimination over Python ints
    d = 1
    for i in range(len(M)):
        pivot = M[i][i]
        need(pivot > 0, 'nonpositive pivot')
        for j in range(i+1, len(M)):
            for k in range(i+1, j+1):
                z = M[j][k]*pivot - M[i][k]*M[j][i]
                t, r = divmod(z, d)
                need(r == 0, 'nonintegral elimination')
                M[j][k] = M[k][j] = t
        d = pivot


def realvec(v):
    return [int(z.real) for z in v] + [int(z.imag) for z in v]


def curvature():
    # Approximate the ray by R/sqrt(N), retaining integer matrix entries
    a, b, scale0 = -787371537, 616478761, 10**9
    c, d, eps = F(a, scale0), F(b, scale0), F(1, scale0)

    eps_c = eps/4

    def cubic(x):
        return 8*x**3+4*x*x+2*x+3
    need(cubic(c-eps_c) < 0 < cubic(c+eps_c), 'cubic')
    need((d-eps)**2 < 1-(c-eps_c)**2 and (d+eps)**2 > 1-(c+eps_c)**2, 'sine')
    s0, s1 = 2/(4+c+eps_c), 2/(4+c-eps_c)
    low = [1-s1, 2*s0-1]
    high = [1-s0, 2*s1-1]
    yl, yh = s0*d/2 - s0*eps/2, s1*(d+eps)/2
    low.append(yl)
    high.append(yh)

    def moment(t, k):
        return sum(n*x**k for n, x in zip([30, 105, 120], t))
    need(F(19, 100) < min(low) and max(high) < F(38, 100), 'spectrum')
    need(F(1150520, 10**6) < moment(low, 4) < moment(high, 4) < F(1150521, 10**6),
         'fourth moment')
    need(moment(high, 6) < F(116, 1000), 'sixth moment')
    need((c-eps_c+F(787,1000))**2+(d+eps-F(616,1000))**2 < F(1,1000)**2
         and c+eps_c < -F(787, 1000) and d-eps > F(616, 1000), 'phase signs')

    R = [scale0//4 + a + b*1j] + [scale0//4+0j]*15
    rr, ri = realvec(R), realvec([1j*z for z in R])
    N = sum(x*x for x in rr)
    K = [[1600*N**3*(rr[i]*rr[j]+ri[i]*ri[j]) for j in range(32)]
         for i in range(32)]
    f = 0
    for u, v in it.product(X, repeat=2):
        p = realvec(pauli(u, v, R))
        g = sum(x*y for x, y in zip(rr, p))
        f += g**4
        for i in range(32):
            e = [0j]*16
            e[i % 16] = 1 if i < 16 else 1j
            col = realvec(pauli(u, v, e))
            for j in range(32):
                K[j][i] += 100*N*(24*g**2*p[i]*p[j] + 4*g**3*col[j])
    for i in range(32):
        K[i][i] -= 400*f + 291*N**4
    need(all(K[i][j] == K[j][i] for i in range(32) for j in range(i)), 'symmetry')
    positive(K)

    t = F(1, 22)
    need(F(29,10)-52*t-129*t**2-100*t**3-28*t**4-2*t**6 > F(1,4), 'tail')
    need((F(1,25)+F(1,1000)+F(1,240))**2 < F(1,485), 'distance budget')
    for den in (9999, 239):
        t = F(1, den)
        a, b, d = F(1036,1000), F(312,100), F(197,100)
        growth = (a+b*t+d*t*t)**4-a**4
        if den == 239:
            growth -= 4*a**3*b*t
        need(growth < F(14,10000), 'tube')
    print("spike: 2.150520 < F4 < 2.150521 | 32 positive pivots | local and tube budgets OK")



def independent_paulis():
    single = [np.eye(2), np.array([[0, 1], [1, 0]]),
              np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    p = np.ones((1, 1, 1), complex)
    for _ in range(4):
        p = np.array([np.kron(a, b) for a in p for b in single])
    return p


def probe(poly, w, paulis, u):
    # Independent tensor-product sign convention, direct homogeneous evaluation
    v = np.array(u) @ w
    e = v.conj() @ paulis @ v
    need(not e.imag.any(), 'nonreal Pauli expectation')
    rhs = scale*sum(int(x)**4 for x in e.real)-target*int(e[0].real)**4
    powers = (np.array(u, dtype=np.int64)**mon8).prod(axis=1)
    return sum(int(x)*int(y) for x, y in zip(poly, powers)) == rhs


def controls(paulis):
    # This plane contains the spike, so it cannot clear 2.152 without caps.
    v = np.stack([np.ones(16, complex), 4*np.eye(16)[0], 4*np.eye(16)[1]])
    w = chart(v, 0)
    poly = polynomial(w)
    need(probe(poly, w, paulis, [3, 1, 2, -1, -2]), 'probe setup')
    bad = poly.copy()
    bad[-1] += 1
    need(not probe(bad, w, paulis, [3, 1, 2, -1, -2]), 'mutation accepted')
    a = initial(poly)
    try:
        certify(a, None, [0]*3)
    except ArithmeticError as e:
        need(e.args[0][0] == 'unresolved', 'unexpected failure')
    else:
        raise ArithmeticError('false global threshold accepted')
    m = caps(w, spikes(v[:2]))
    need(not in_cap(m, (-1,)*4, 1), 'oversized cap')
    try:
        positive([[1, 1], [1, 1]])
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError('singular matrix accepted')
    print('negative controls: changed coefficient, missing caps, oversized box, singular matrix rejected')


def run(groups):
    curvature()
    paulis = independent_paulis()
    controls(paulis)
    all_v = vectors(stabilizers())
    print("36720 rays | case: eligible components independent charts using-spike-search-hits | positive outside cap")
    total = 0
    for name, n, r, vs in representatives():
        if name not in groups:
            continue
        stats = [0, 0, 0]
        hits = 0
        for idx, v in enumerate(vs):
            sp = spikes(in_span(v, all_v)) if name in ('N4', 'N3') else []
            hits += bool(len(sp))
            for i in range(3):
                w = chart(v, i)
                p = polynomial(w)
                u = [3, 1, 2, -2, (idx+i) % 5-2]
                need(probe(p, w, paulis, u), 'direct Pauli mismatch')
                certify(initial(p), caps(w, sp), stats)
                total += 1
        print(name, n, r, len(vs), len(vs)*3, hits, '|', *stats, flush=True)
    print('PASS for', total, 'charts, each also tested by direct tensor products')


if __name__ == '__main__':
    import sys
    groups = ['N4', 'N3', 'N2', 'N1', 'O0', 'O1', 'O2', 'O3']
    if len(sys.argv) > 1:
        need(set(sys.argv[1:]) <= set(groups), 'unknown group')
        groups = sys.argv[1:]
    run(groups)
