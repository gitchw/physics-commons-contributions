"""Exact illustrative chord-map checks for two primitive orbits. Python 3.9+."""
from fractions import Fraction as F
from math import isqrt

Z, U = F(0), F(1)


def dot(x, y):
    return x[0]*y[0] + x[1]*y[1]


def sub(x, y):
    return x[0]-y[0], x[1]-y[1]


def scale(a, x):
    return a*x[0], a*x[1]


def solve(rows, n):
    """Solve possibly overdetermined linear equations, taking free variables zero."""
    a = [list(row) for row in rows]
    pivots = []
    for i in range(n):
        j = len(pivots)
        k = next((k for k in range(j, len(a)) if a[k][i]), None)
        if k is None:
            continue
        a[k], a[j] = a[j], a[k]
        a[j] = [v/a[j][i] for v in a[j]]
        for k in range(len(a)):
            if k != j and a[k][i]:
                a[k] = [p-a[k][i]*q for p, q in zip(a[k], a[j])]
        pivots.append(i)
    assert all(not row[-1] for row in a[len(pivots):])
    result = [Z]*n
    for j, i in enumerate(pivots):
        result[i] = a[j][-1]
    return result, len(pivots)


def geometry(n, symmetric=False):
    if n == 5:
        p = [(0, 0), (F(3, 5), F(4, 5)), (F(6, 5), 0),
             (F(19, 20), -F(3, 5)), (F(1, 4), -F(3, 5))]
        powers = [1, 0, 1, 0, 0]
    else:
        assert n == 6
        p = [(0, 0), (F(5, 13), F(12, 13)), (F(10, 13), 0)]
        d = Z if symmetric else F(1, 100)
        a, b, e = F(5, 21), F(11, 42), F(52, 25)*d
        for length, x, y in [(a+d, F(-3, 5), F(-4, 5)),
                             (b-e, F(-12, 13), F(-5, 13)),
                             (b+e, F(-12, 13), F(5, 13))]:
            p.append(sub(p[-1], scale(-length, (x, y))))
        powers = [3, 3, 3, 0, 0, 0]
    p = [tuple(map(F, pt)) for pt in p]
    edge = [sub(p[(i+1) % n], p[i]) for i in range(n)]
    lengths = [F(isqrt(dot(v, v).numerator), isqrt(dot(v, v).denominator)) for v in edge]
    assert all(l > 0 and l*l == dot(v, v) for l, v in zip(lengths, edge))
    assert len(set(p)) == n
    unit = [scale(1/l, v) for l, v in zip(lengths, edge)]
    assert all(dot(v, v) == 1 for v in unit)
    # Local coordinates P_i + V_i t + W_i sum b_ij t^j, W_i points inward.
    V = [sub(unit[i], scale(-1, unit[i-1])) for i in range(n)]
    W = [sub(unit[i], unit[i-1]) for i in range(n)]
    for i in range(n):
        assert dot(V[i], W[i]) == 0 and dot(V[i], V[i]) > 0
        assert all(dot(sub(q, p[i]), W[i]) > 0 for q in p if q != p[i])
    b = [[Z, Z, powers[i]*dot(V[i], V[i])/8] + [Z]*(n-2) for i in range(n)]
    budget = sum(lengths)*sum(8*row[2]/dot(v, v) for row, v in zip(b, V))
    assert budget == (8 if n == 5 else 27)
    # Mixed derivative of each distance, without any alternating sign change.
    mixed = []
    for i, (l, u) in enumerate(zip(lengths, unit)):
        v, w = V[i], V[(i+1) % n]
        mixed.append((dot(u, v)*dot(u, w)-dot(v, w))/l)
    assert min(mixed) > 0
    return p, V, W, lengths, mixed, b


def multiply(a, b):
    return [sum((a[i]*b[k-i] for i in range(k+1)), Z) for k in range(len(a))]


def curve(g, i, t):
    p, V, W, _, _, b = g
    x = [p[i]] + [scale(u, V[i]) for u in t[1:]]
    tangent = [V[i]] + [(Z, Z)]*(len(t)-1)
    power = t
    for j in range(2, len(t)+1):
        if b[i][j]:
            for k in range(j-1, len(t)):
                tangent[k] = sub(tangent[k], scale(-j*b[i][j]*power[k], W[i]))
        power = multiply(power, t)
        if b[i][j]:
            for k in range(j, len(t)):
                x[k] = sub(x[k], scale(-b[i][j]*power[k], W[i]))
    return x, tangent


def direction(x, y, length):
    delta = [sub(v, u) for u, v in zip(x, y)]
    a, out = [length], [scale(1/length, delta[0])]
    for k in range(1, len(delta)):
        num = sum(dot(delta[j], delta[k-j]) for j in range(k+1))
        a.append((num-sum(a[j]*a[k-j] for j in range(1, k)))/(2*length))
        value = delta[k]
        for j in range(1, k+1):
            value = sub(value, scale(a[j], out[k-j]))
        out.append(scale(1/length, value))
    return out


def bounce(g, slope, order):
    """Iterate the reflection law by solving for one unknown coefficient at a time."""
    p, _, _, lengths, mixed, _ = g
    n = len(p)
    tracks = [[Z, U]+[Z]*(order-1), [Z, slope]+[Z]*(order-1)]
    x = curve(g, 0, tracks[0])[0]
    y, tangent = curve(g, 1, tracks[1])
    before = direction(x, y, lengths[0])
    for step in range(1, n+1):
        i, j = step % n, (step+1) % n
        t = [Z]*(order+1)
        for k in range(1, order+1):
            z = curve(g, j, t[:k+1])[0]
            after = direction(y[:k+1], z, lengths[i])
            err = sum(dot(sub(before[l], after[l]), tangent[k-l]) for l in range(k+1))
            t[k] = -err/mixed[i]
        tracks.append(t)
        z, new_tangent = curve(g, j, t)
        after = direction(y, z, lengths[i])
        for k in range(order+1):
            assert sum(dot(sub(before[l], after[l]), tangent[k-l]) for l in range(k+1)) == 0
        y, tangent, before = z, new_tangent, after
    return tracks


def linear(g):
    tr0, tr1 = (bounce(g, s, 1) for s in (Z, U))
    forms = [(x[1], y[1]-x[1]) for x, y in zip(tr0, tr1)]
    assert forms[-2:] == forms[:2]
    return forms[:-2]


def interpolate(g, forms, m):
    """Compute the next perturbation using only linear reflection response."""
    p, V, W, lengths, mixed, b = g
    n = len(p)
    diag = [(dot(v, v)-dot(v, v)**2/4)*(1/lengths[i-1]+1/lengths[i])
            - 2*b[i][2]*dot(W[i], W[i]) for i, v in enumerate(V)]
    rows = []
    for slope in map(F, range(m)):
        tr = bounce(g, slope, m-1)
        prev, cur = [Z]*n, [Z]*n
        for step in range(1, n+1):
            i = step % n
            nxt = [-(mixed[i-1]*x+diag[i]*y)/mixed[i] for x, y in zip(prev, cur)]
            u = forms[i][0]+slope*forms[i][1]
            nxt[i] += m*dot(W[i], W[i])*u**(m-1)/mixed[i]
            prev, cur = cur, nxt
        rows.extend([prev+[-tr[-2][-1]], cur+[-tr[-1][-1]]])
    coeffs, rank = solve(rows, n)
    assert rank == m+1
    for row, a in zip(b, coeffs):
        row[m] = a
    return rank


def remainder(a, b):
    a = a[:]
    while a and a[-1] == 0:
        a.pop()
    while len(a) >= len(b):
        q, shift = a[-1]/b[-1], len(a)-len(b)
        for j, v in enumerate(b):
            a[j+shift] -= q*v
        while a and a[-1] == 0:
            a.pop()
    return a


def verify(n):
    g = geometry(n)
    forms = linear(g)
    assert all(x*w != y*z for i, (x, y) in enumerate(forms) for z, w in forms[:i])
    ranks = [interpolate(g, forms, m) for m in range(3, n)]
    # Check n distinct slopes through degree n-1 after a final choice of the n-jet.
    g[-1][0][n] = g[-1][1][n] = U
    rows = [[], []]
    for s in map(F, range(n)):
        tr = bounce(g, s, n-1)
        for i in range(2):
            assert tr[i][:-1] == tr[-2+i][:-1]
            rows[i].append([s**j for j in range(n)]+[tr[-2+i][-1]])
    a, b = (solve(row, n)[0] for row in rows)
    assert a[-1] or b[-1]  # projective point at infinity
    while b and not b[-1]:
        b.pop()
    while b:
        a, b = b, remainder(a, b)
    assert len(a) == 1  # no common projective root, even over C
    print(f"n={n}  F={8 if n == 5 else 27}  ranks={ranks}  first degree={n-1}  gcd=unit")
    g[-1][0][3] += U
    assert any(tr[-1] for tr in bounce(g, Z, 2)[-2:])
    g[-1][0][2] *= -1
    tr = bounce(g, Z, 1)
    assert tr[-2:] != tr[:2]
    print("  negative controls: changed cubic breaks order 2, wrong curvature breaks order 1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all assertions execute")
    verify(5)
    verify(6)
    v = linear(geometry(6, symmetric=True))
    assert v[1][0]*v[4][1] == v[1][1]*v[4][0]
    print("negative control: symmetric split duplicates a projective direction")
    print("PASS (exact arithmetic, illustrative instances only)")
