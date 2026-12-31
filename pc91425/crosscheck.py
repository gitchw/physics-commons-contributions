"""Optional cross-check of the two modular rank calculations, using ZC (11)."""
from itertools import product
import json
from math import isqrt
from pathlib import Path
import numpy as np
from verify_moments import blocks, add_product, require

P = 65537
M = 54


def direct(pairs):
    jets = []
    for d, b in pairs:
        a = [[0]*(b+1) for _ in range(1+d//2)]
        add_product(a, d, b)
        jets.append(blocks(a))
    return jets


def rows(jets, ell, s):
    # Clear denominators after each derivative, with initial index zero.
    c = np.array([2*ell, -s], dtype=np.int64)
    b = np.array([1, 0, 1], dtype=np.int64)
    bc = np.convolve(b, c)
    z = np.convolve(bc, c)
    h = np.array([0, -s, 2*ell, -2*s], dtype=np.int64)
    val = np.zeros((1, len(jets)), dtype=np.int64)
    mult = np.ones(1, dtype=np.int64)
    for m in range(1, M+1):
        mult = np.convolve(mult, z) % P
        new = np.zeros((6*m+1, len(jets)), dtype=np.int64)
        for t in range(4):
            coeff = 2*(bc[t]*(np.arange(len(val))-2*(m-1)) - (2*m-1)*h[t])
            new[1+t:1+t+len(val)] += (coeff % P)[:, None]*val
        terms = np.zeros((2*m+1, len(jets)), dtype=np.int64)
        for i, data in enumerate(jets):
            for j, v in data[ell, s].get(m, {}).items():
                terms[2*m-j, i] = v % P
        for j, row in enumerate(terms):
            if np.any(row):
                new[j:j+len(mult)] += mult[:, None]*row
        val = new % P
    return val[np.any(val, axis=1)]


def rank(a):
    # Eliminate without normalizing the pivot.
    a = a.copy()
    i = 0
    for j in range(a.shape[1]):
        k = i + int(a[i:, j].argmax())
        if a[k, j] == 0:
            continue
        a[[i, k]] = a[[k, i]]
        u = a[i+1:, j:]
        u[:] = (u*a[i, j] - u[:, 0:1]*a[i, j:]) % P
        i += 1
        if i == a.shape[0]:
            break
    return i


def deg(t):
    return [e for e in product(range(t+1), repeat=5) if sum(e) == t]


def main():
    require(all(P % i for i in range(2, isqrt(P)+1)), "prime")
    pairs = [(d, t-d) for t in range(8, 47) for d in range(4, t-3, 2)]
    jets = direct(pairs)
    a = np.vstack([rows(jets, ell, s)
                   for ell, s in ((0, 1), (0, 2), (2, 0), (2, 1), (2, 2))])
    require(rank(a[:, :380]) == 380 and rank(a) == 395, "phase ranks")
    print(f"Direct ZC recurrence modulo {P}: ranks 380 and 395")
    base = Path(__file__).resolve().parent / "basis"
    hs = [json.loads((base / f"{n}.json").read_bytes()) for n in range(1, 6)]
    idx, idx2 = deg(3), deg(4)
    u = np.zeros((1085, 980), dtype=np.int64)
    for i, e in enumerate(idx):
        for j, h in enumerate(hs):
            d = list(e)
            d[j] += 1
            v = idx2.index(tuple(d))
            for b in range(4, 35):
                u[31*i+b-4, 14*v:14*v+14] = [r[b] % P for r in h[2:16]]
    require(rank(u) == 980, "quartic rank")
    print(f"Quartic products via exponent tuples modulo {P}: rank 980")


if __name__ == "__main__":
    main()
