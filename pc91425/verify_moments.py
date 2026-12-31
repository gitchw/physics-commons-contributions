"""Exact checks for PC-91425, Use Python 3.10+ and NumPy."""
from collections import defaultdict
from fractions import Fraction as F
import json
from math import comb, factorial as fac, gcd
from pathlib import Path
from degree46 import certify, short_member


def require(ok, label):
    if not ok:
        raise ValueError(label)


def rank(rows):
    # Reduce by primitive integer rows. Pivots have increasing column index.
    pivots = {}
    for row in rows:
        a = list(row)
        for j in sorted(pivots):
            if a[j]:
                r = pivots[j]
                a = [r[j]*x - a[j]*y for x, y in zip(a, r)]
                g = gcd(*a)
                if g:
                    a = [x//g for x in a]
        if any(a):
            pivots[next(j for j, v in enumerate(a) if v)] = a
    return len(pivots)


def integral(a, stride, k=0):
    # Horizontal integral on [0,1], enough for even moments.
    return sum(F(v, stride*i + k + 1) for i, v in enumerate(a))


def geometry(h):
    require(h and h[0] and all(len(a) == len(h[0]) for a in h), "dimensions")
    require(all(type(x) is int for a in h for x in a), "integer array")
    require(any(any(r) for r in h), "zero")
    for a in h:
        require(not any(a[:2]) and sum(a) == 0 and integral(a, 1) == 0, "depth")
    for a in zip(*h):
        require(sum(a) == 0 and integral(a, 2) == 0, "length")


def moment(n):
    # M(1) = pi/2, M(2) = 1. Strip pi/2 from every odd argument.
    require(n > 0, "nonpositive moment")
    v = F(1)
    while n > 2:
        v *= F(n-2, n-1)
        n -= 2
    return v


def moment_rows(n, ds):
    return [[moment(2*n - d + 8 - j) for d in ds] for j in (0, 3, 6, 9)]


def four(h):
    support = [(2*i, j) for i, a in enumerate(h) for j, x in enumerate(a) if x]
    n = max(d+b for d, b in support)
    ds = [d for d, b in support if d+b == n]
    weights = [(-1)**(d//2)*fac(d)*fac(n-d)*4**(n-d+1)*h[d//2][n-d] for d in ds]
    mat = moment_rows(n, ds)
    require(all(sum(x*y for x, y in zip(row, weights)) == 0 for row in mat),
            "top moment")
    require(sum(x*y < 0 for x, y in zip(weights, weights[1:])) >= 4, "sign changes")
    require(all(8 <= d <= n-8 for d in ds), "top exponents")
    D = max(d for d, b in support)
    E = max(b for d, b in support)
    edges(h, D, E)
    return D, E, n, ds


def edges(h, D, E):
    # Test both bands of moment vanishing from the unrestricted theorem.
    for b in range(E-3, E+1):
        for k in range(2, b-E+6, 2):
            require(integral([r[b] for r in h], 2, k) == 0, "horizontal moments")
    for d in (D-2, D):
        for k in range(1, d-D+5):
            require(integral(h[d//2], 1, k) == 0, "depth moments")


def add_product(h, d, b):
    # Add integer multiples of the two monic factors in Section 2.
    for i, a in [(0, d-2), (1, -3*d), (d//2, 2*(d+1))]:
        for j, c in [(2, 3*(b-3)), (3, -4*(b-2)), (b, b+1)]:
            h[i][j] += a*c


def rejects(f, h, reason):
    try:
        f(h)
    except ValueError as e:
        require(str(e) == reason, f"unexpected rejection {e}")
        return
    raise RuntimeError("unexpected acceptance: " + reason)


def controls(h):
    # All four edits preserve the traces and both marginals.
    for d, b, test, reason in (
        (4, 34, lambda a: edges(a, 32, 34), "horizontal moments"),
        (32, 4, lambda a: edges(a, 32, 34), "depth moments"),
        (12, 34, four, "top moment"),
        (4, 4, all_speeds, "constant phase"),
    ):
        broken = [r[:] for r in h]
        add_product(broken, d, b)
        geometry(broken)
        if d == b == 4:
            four(broken)
        rejects(test, broken, reason)
        print(f"Control ({d},{b}): rejected by {reason}")


def terms(h, side):
    # Taylor coefficients at (1,side), converted to endpoint terms at x=+1.
    for j in range(2*len(h)-1):
        a = [sum(r[k]*comb(2*i, j) for i, r in enumerate(h))*fac(j)
             for k in range(len(h[0]))]
        for b in range(len(a)):
            v = sum(a[k]*comb(k, b) for k in range(b, len(a))) if side else a[b]
            if v:
                yield j, b, (-1)**side * 4*(-4)**b * fac(b) * v


def blocks(h):
    # (ell,s) = (2,s) and (0,s). Negative ell follows by conjugation.
    groups = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    baseline = [[1, 0, -1], [-1, 0, 1]]
    ref = [(side, *p) for side in (0, 1) for p in terms(baseline, side)]
    for side in (0, 1):
        for j, b, c in terms(h, side):
            for other, l, k, z in ref:
                m = j+b+l+k+4
                r = j+l+2*(b+k)+2
                groups[2, side+other][m][r] += c*z
                groups[0, side+other][m][r] += c*z*((-1)**(j+1) + (-1)**(l+1))
    return groups


def telescope(block, ell, s):
    # In U=1/X use primitive sqrt(1+X^2) U q_m(U).
    # The scale is multiplied by the leading divisor coefficient each step.
    div = [-s, 2*ell, -s, 2*ell] if ell else [-s, 0, -s]
    lead = div[-1]
    q, scale = {}, 1
    for m in range(min(block), max(block)+1):
        a = defaultdict(int)
        for k, v in block.get(m, {}).items():
            a[k+2] -= 2*v*scale*lead
        for k, v in q.items():
            a[k+2] -= 2*k*v*lead
            a[k+4] -= 2*(k+1)*v*lead
        scale *= lead
        q = {}
        for k in range(max(a, default=-1), len(div)-2, -1):
            if a[k]:
                v, rem = divmod(a[k], lead)
                require(rem == 0, "scaling")
                j = k+1-len(div)
                q[j] = v
                for p, c in enumerate(div):
                    a[j+p] -= c*v
        require(not any(a.values()) and not q.get(0), "primitive")
    require(not q, "unfinished primitive")


def all_speeds(h):
    groups = blocks(h)
    for row in groups.pop((0, 0)).values():
        require(all(r % 2 == 0 for r, v in row.items() if v), "parity")
        require(sum(v*(-1)**(r//2)*moment(r) for r, v in row.items() if v) == 0,
                "constant phase")
    for (ell, s), block in groups.items():
        telescope(block, ell, s)


def main():
    base = Path(__file__).resolve().parent / "basis"
    hs = []
    for i in range(1, 6):
        h = json.loads((base / f"{i}.json").read_bytes())
        geometry(h)
        D, E, n, ds = four(h)
        require((D, E, n) == (32 if i < 5 else 34, 34, 46), "basis degrees")
        require(len(h) == D//2+1 and len(h[0]) == 35, "shape")
        all_speeds(h)
        print(f"Basis {i}: D={D} E={E} N={n}, geometry, moments and nine phases pass")
        hs.append(h)
    certify(hs)
    v = short_member(hs)
    geometry(v)
    D, E, n, ds = four(v)
    require((D, E, n) == (30, 34, 46), "short degrees")
    # Invisibility follows by linearity. Check actual separation rank again.
    require(rank(v) == 14, "rank 14")
    print("Exact combination: D=30 E=34 N=46, separation rank 14")
    controls(hs[0])
    print("All certificates and controls passed.")


if __name__ == "__main__":
    main()
