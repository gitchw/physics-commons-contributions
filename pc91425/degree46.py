"""Exact total-degree certificate for PC-91425."""
from math import factorial, comb, isqrt, gcd
from itertools import combinations_with_replacement
import numpy as np

P = 10007
I = np.int64


def check(ok, why):
    if not ok:
        raise ValueError(why)


def symbols(n, ell, s):
    """Coefficient rows after clearing the ZC differential test."""
    M = n + 8
    C = np.array([2*ell, -s], dtype=I)
    B = np.array([1, 0, 1], dtype=I)
    BC = np.convolve(B, C)
    R = np.array([0, -s, 2*ell, -2*s], dtype=I)
    powers = [np.ones(1, dtype=I)]
    for _ in range(M):
        powers.append(np.convolve(powers[-1], np.convolve(BC, C)) % P)
    r = np.arange(2*M+1, dtype=I)[:, None]
    poly = np.ones_like(r)
    for k in range(M-5):
        m = M-k
        for j in range(2, m-3):
            b = m-4-j
            rr = j+2*b+2
            yield j, b, np.convolve(poly[rr], powers[m]) % P
        delta = np.arange(poly.shape[1], dtype=I)[None, :] - (r+k)
        nxt = np.zeros((len(r), poly.shape[1]+3), dtype=I)
        for l in range(4):
            nxt[:, l:l+poly.shape[1]] += 2*(BC[l]*delta - (2*k+1)*R[l])*poly
        poly = nxt % P


def jet(a, order, side):
    """Derivative of a sparse polynomial at zero or one."""
    return sum(v*comb(i, order) for i, v in a.items() if i == order or side) * factorial(order)


def xrow(d, ell, limit):
    a = {d:2*(d+1), 2:-3*d, 0:d-2}
    def value(j):
        return sum(-2*jet(a, j-l, 1) *
                   (1 if ell == 2 else (-1)**(j-l+1)+(-1)**(l+1))
                   for l in (1, 2) if j >= l)
    return [value(j) % P for j in range(limit)]


def yrow(b, s, limit):
    a = {b:b+1, 2:3*(b-3), 3:-4*(b-2)}
    def value(j):
        q = {0: 1, 2: -1}
        return (-1)**s * 16 * (-4)**j * sum(
            jet(q, k, s-side) * jet(a, j-k, side)
            for side in (0, 1) if s-side in (0, 1)
            for k in range(min(2, j)+1))
    return [value(j) % P for j in range(limit)]


def phase(n, pairs, ell, s):
    limit = n + 5
    xx = {d:xrow(d, ell, limit) for d in sorted({d for d, b in pairs})}
    yy = {b:yrow(b, s, limit) for b in sorted({b for d, b in pairs})}
    keys, vectors = [], []
    for j, b, poly in symbols(n, ell, s):
        keys.append((j, b))
        row = np.zeros(5*(n+8)+3, dtype=I)
        shift = n+10-b
        row[shift:shift+len(poly)] = poly
        vectors.append(row)
    j, k = np.array(keys).T
    x = np.array([xx[d] for d, b in pairs], dtype=I)[:, j]
    y = np.array([yy[b] for d, b in pairs], dtype=I)[:, k]
    jets = np.ascontiguousarray(x*y % P)
    left = np.ascontiguousarray(np.array(vectors).T)
    left = left[np.any(left, axis=1)]
    out = (left @ jets.T) % P
    return out[np.any(out, axis=1)]


def basis(n):
    return [(d, t-d) for t in range(8, n+1) for d in range(4, t-3, 2)]


def matrix(n):
    pairs = basis(n)
    return np.vstack([phase(n, pairs, ell, s)
                      for ell, s in ((2,0),(2,2),(2,1),(0,1),(0,2))])


def pivots(a):
    """Return pivot columns with the echelon matrix over F_P."""
    a = a.copy()
    p = []
    for j in range(a.shape[1]):
        i = len(p)
        nz = np.flatnonzero(a[i:, j])
        if not nz.size:
            continue
        l = i+nz[0]
        a[[i,l]] = a[[l,i]]
        a[i,j:] = a[i,j:] * pow(int(a[i,j]), -1, P) % P
        tail = a[i+1:,j:]
        tail -= tail[:,0:1]*a[i,j:]
        tail %= P
        p.append(j)
    return p, a


def coords(h, pairs):
    # h is in the ordinary monomial basis. The large-index block suffices.
    return [(h[d//2][b]*pow(2*(d+1)*(b+1), -1, P)) % P
            if d//2 < len(h) and b < len(h[0]) else 0 for d, b in pairs]


def quartics(hs):
    # Products z^a F_b for each cubic monomial and each b=4,...,34.
    # Matrix rows correspond to v_i z^a with |a|=4.
    def monos(k):
        return list(combinations_with_replacement(range(5), k))
    cubic, quartic = monos(3), monos(4)
    out = np.zeros((len(quartic), 14, len(cubic), 31), dtype=I)
    for t, h in enumerate(hs):
        block = [[x % P for x in row[4:35]] for row in h[2:16]]
        for j, mon in enumerate(cubic):
            i = quartic.index(tuple(sorted(mon + (t,))))
            out[i, :, j, :] = block
    return out.reshape(980, 1085)


def short_member(hs):
    # Cancel the coefficients of x^32 y^4 and x^32 y^5 by a cross product.
    def minor(i, j):
        return hs[i][16][4]*hs[j][16][5] - hs[j][16][4]*hs[i][16][5]
    weights = [minor(1, 2), minor(2, 0), minor(0, 1)]
    check(any(weights), "zero combination")
    check(all(len(h) == 17 for h in hs[:3]), "expected x degree 32")
    v = [[sum(t*h[i][b] for t, h in zip(weights, hs[:3]))
          for b in range(35)] for i in range(17)]
    check(not any(v[16]) and any(v[15]), "cancellation at degree 32")
    g = gcd(*(x for row in v for x in row))
    return [[x//g for x in row] for row in v[:-1]]


def certify(hs):
    check(all(P % a for a in range(2, isqrt(P)+1)), "prime")
    pairs = basis(46)
    a = matrix(46)
    p, _ = pivots(a)
    check(a.shape == (813, 400) and len(p) == 395, "phase ranks")
    check(len(basis(45)) == 380 and p[:380] == list(range(380)), "degree 45")
    print(f"Modulo {P}: phase matrix {a.shape}, ranks 380 through N=45, 395 through N=46")
    v = np.array([coords(h, pairs) for h in hs], dtype=I)
    check(len(pivots(v[:, 380:])[0]) == 5, "independent top lines")
    check(not np.any((a @ v.T) % P), "phase control on witnesses")
    print("Five independent top lines, all phase residuals zero mod 10007")
    u = quartics(hs)
    check(len(pivots(u.T)[0]) == 980, "quartic span")
    print(f"Quartic coefficient matrix {u.shape}, rank 980 mod 10007")
    check(len(pivots(v[[0, 1, 2, 3, 3]])[0]) == 4,
          "duplicated witness control")
    print("Control: repeating a basis member reduces the parameter rank to four")
