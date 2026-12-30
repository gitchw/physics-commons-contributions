"""Exact supplemental checks for PC-91395. Python 3.10+, standard library."""
from fractions import Fraction as F
from functools import cache
from math import factorial, prod

ZERO = F(0)
ONE = F(1)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def q(n):
    return F((-2) ** n, factorial(n)) if n >= 0 else ZERO


def coeffs(v, N):
    """Entire normalized series in the order g, S, tau, h, J."""
    a, b = v + 1, v + 2
    S = ZERO
    data = []
    for n in range(N + 1):
        c = -q(n + 1)
        if n:
            g = (-q(n) - 2*q(n-1)) / n
            S = (-S - q(n)/2) / n
        else:
            g = ZERO
        tau = q(n)/(n+2) + (ZERO if n else (a+v)/2)
        h = (v*g - 2*S + 2*(1-v)*q(n-1) + c
             + (ZERO if n else a) - (b+1)*q(n))/(n+1)
        J = a*q(n) + 2*g + h - (ZERO if n else 2) + (b*c-v*abs(c))/2 - tau
        data.append((g, S, tau, h, J))
    return list(zip(*data))


def enclosure(N):
    # For exp(2), the ratios after the first omitted term are at most 2/(N+2).
    require(N >= 3, "tail bound needs N >= 3")
    ex = sum(abs(q(i)) for i in range(N+1))
    tail = abs(q(N+1)) / (1 - F(2, N+2))
    lo, hi = 2/(ex + tail - 1), 2/(ex - 1)
    require(0 < lo < hi < 1, "range of v")
    def trunc(v):
        return sum(t/(n+1) for n, t in enumerate(coeffs(v, N)[-1]))
    # Every J coefficient is affine in v, so extrema are at the endpoints.
    ends = [trunc(lo), trunc(hi)]
    il, iu = min(ends) - 24*tail, max(ends) + 24*tail
    require(il < iu < 0, "sign of integral")
    return (lo**2 + lo + F(4, 3) - lo*(lo+2)*iu,
            hi**2 + hi + F(4, 3) - hi*(hi+2)*il)


def mul(A, B, N):
    return [sum((A[k]*B[n-k] for k in range(n+1)), ZERO) for n in range(N+1)]


def graph_check(v, N):
    """Direct component subtraction on labelled finite trees, without a hole ansatz."""
    @cache
    def adj(E, x):
        return frozenset(b if a == x else a for a, b in E if x in (a, b))

    @cache
    def parts(E, A):
        left = set(A)
        out = []
        while left:
            start = left.pop()
            reached = {start}
            todo = [start]
            while todo:
                new = left.intersection(adj(E, todo.pop()))
                left.difference_update(new)
                reached.update(new)
                todo.extend(new)
            out.append(frozenset(reached))
        return tuple(out)

    @cache
    def W(E, A):
        if not A:
            return ONE
        pcs = parts(E, A)
        if len(pcs) > 1:
            return prod(W(E, C) for C in pcs)
        return sum((len(adj(E, x) & A)+v)*W(E, A-{x}) for x in A)/len(A)

    @cache
    def H(E, A):
        pcs = parts(E, A)
        if len(pcs) <= 1:
            return ZERO
        total = ZERO
        for C in pcs:
            other = A-C
            outside = W(E, other)
            def diff(E1, B):
                return H(E1, other | B) - H(E1, B)*outside
            for x in C:
                B = C-{x}
                c = len(adj(E, x) & C)
                if c:
                    new = 1+max(max(e) for e in E)
                    total += c*diff(E, B)
                    total += diff(E | {(x, new)}, B | {new})
                else:
                    total += v*H(E, other)
                for y in adj(E, x)-A:
                    total += W(E, other | B | {y}) - W(E, B | {y})*outside
        return total/len(A)

    def star(lengths, center):
        E = set()
        j = 0
        for length in lengths:
            parent = 0
            for _ in range(length):
                j += 1
                E.add((parent, j))
                parent = j
        return frozenset(E), frozenset(range(0 if center else 1, j+1))

    U = [W(*star([n], False)) for n in range(N+2)]
    V = [(i+1)*U[i+1] for i in range(N+1)]
    g, _, tau, h, J = coeffs(v, N)
    gs, ts, hs, js = (mul(V, x, N) for x in (g, tau, h, J))
    # B = v U (exp(2z) S/z - 1).
    S1 = coeffs(v, N+1)[1]
    bs = mul(U, mul([abs(q(i)) for i in range(N+1)], S1[1:], N), N)
    bs = [v*(bs[i]-U[i]) for i in range(N+1)]
    raw = []
    for n in range(N+1):
        G = T = H3 = R = ZERO
        for l in range(n+1):
            r = n-l
            G += H(*star([l, r], False))
            T += W(*star([l, r, 1], True))
            H3 += H(*star([l, r, 1], False))
            R += U[l]*U[r]
        B = H(*star([n, 1], False))
        E = v*(1+v)*R + 2*G + H3 - 2*n*U[n+1] - T
        require((G, B, T, H3, E) == (gs[n], bs[n], ts[n], hs[n], js[n]),
                f"graph vs series at v={v}, n={n}")
        raw.append(E)
    require(U[2] == v*(v+1) and U[3] == v*((v+1)**2-F(1,3)), "path base cases")
    require(H(*star([1, 1], False)) == v, "distance two")
    require(H(frozenset({(0, 1), (1, 2), (2, 3)}), frozenset({0, 3})) == 0,
            "distance three")
    # Three separated seeds along a five-vertex path, two distinct missing vertices.
    path = frozenset((k, k+1) for k in range(4))
    require(H(path, frozenset({0, 2, 4})) == 2*v**2, "two different gaps")
    # Negative controls: omit the external-neighbour defect, and reverse a loss sign.
    def accept(test):
        return test == js
    require(accept(raw), "full expression")
    for j, delta in [(1, -hs[1]), (2, 8*U[3])]:
        bad = raw.copy()
        bad[j] += delta
        require(not accept(bad), "mutated expression survived")
    for f in (adj, parts, W, H):
        f.cache_clear()


def main():
    for v in (F(1, 3), F(2, 7)):
        graph_check(v, 4)
        print(f"PASS exact forest vs generating series, v={v}, powers 0..4")
    print("PASS separate gaps, distance controls and rejected mutations")
    a, b = enclosure(32)
    a1, b1 = enclosure(40)
    require(a <= a1 < b1 <= b, "nested certificates")
    lo, hi = "2.19604567072616901742", "2.19604567072616901743"
    require(F(lo) < a < b < F(hi), "certified interval")
    require(not (F(lo)+1 < a < b < F(hi)+1), "shifted interval survived")
    print(f"PASS rational Taylor bounds (N=32,40), {lo} < C3 < {hi}")
    print("These are supplementary calculations, not a check of the probability proof.")


if __name__ == "__main__":
    main()
