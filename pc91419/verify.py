"""Exact finite checks for PC-91419 using only the Python standard library."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def construct(n, k):
    """Use stretched coordinates and forward currents divided by r."""
    require(type(n) is int and n >= 2 and type(k) is Q and k > 1, "parameters")
    m = 2 * n
    r, d = k**m, k**(-n)
    b, f = k - 1, 1 - 1 / k
    beta = (1 + r) / r**2
    h = 1 - (1 - 1 / r) / (1 + r)
    y = [d + (j - 1) * m * b * f * d**3 for j in range(1, n + 1)]
    z = [m * f * k**j / r**2 for j in range(1, n + 1)]
    S = (d + beta) / (z[0] + beta)
    e = (1 - y[-1]) / (1 - z[-1])
    c = 1 - S / r
    require(0 < c < 1 and 0 < z[-1] < d <= y[-1] < 1, "geometry")

    def physical(t):
        return (r**2 * min(t, 1) + min(max(t - 1, 0), 1)
                + r * max(t - 2, 0)) / (r**2 + 1 + r)

    temp = [(Q(1), Q(0)), (Q(0), Q(1))]

    def node(u, v):
        temp.append((physical(u), physical(v)))
        return len(temp) - 1

    rods = []

    def rod(mat, i, j, reverse):
        # The reverse primitive here is computed by a separate physical formula.
        lo, hi = temp[i][1], temp[j][1]
        t1 = r**2 / (r**2 + 1 + r)
        t2 = (r**2 + 1) / (r**2 + 1 + r)
        extra = {"A": Q(0), "B": max(0, min(hi, t2) - max(lo, t1)),
                 "C": max(0, hi - max(lo, t1))}[mat]
        require(hi > lo and reverse > 0, "orientation")
        rods.append((mat, i, j, reverse / (hi - lo + (r**3 - 1) * extra)))

    H, D = 0, 1
    J = node(2 + c, Q(1))
    merges = [node(1 - u, 2 + v) for u, v in zip(y, z)]
    rod("C", H, J, Q(1))
    rod("A", J, merges[0], Q(1))
    T, incoming = Q(1), S
    for j, end in enumerate(merges, 1):
        a = k**(-j)
        Y, Z = y[j - 1], z[j - 1]
        path = [node(1 + k**(-i) - 1 / r, 2 + Z * i / m) for i in range(m)]
        p, V = h, Q(1)
        pieces = []
        for i, u in enumerate(path):
            L = k**(-i)
            drain = r * L / (1 - Z * i / m)
            q = a * L * (1 + Y / b if i == m - 1 else 1)
            require(0 < q < p < drain, "branch split")
            nxt = V * (drain - p) / (drain - q)
            pieces.append(("B", u, D, V - nxt))
            pieces.append(("C", u, end, nxt) if i == m - 1 else
                          ("A", u, path[i + 1], nxt))
            p, V = q, nxt
        outgoing = a / d if j < n else e
        require(0 < p < outgoing < incoming, "merge order")
        E = T * (incoming - outgoing) / (outgoing - p)
        rod("C", H, path[0], E / V)
        for mat, u, v, amount in pieces:
            rod(mat, u, v, amount * E / V)
        T, incoming = T + E, outgoing
        rod("A", end, merges[j] if j < n else D, T)
    return r, temp, rods


def audit(r, temp, rods):
    """Recompute both signed balances from physical pairs and a single g per rod."""
    require(type(r) is Q and r > 1, "contrast")
    require(temp[:2] == [(1, 0), (0, 1)], "terminals")
    require(all(len(t) == 2 and all(type(x) is Q and 0 <= x <= 1 for x in t)
                for t in temp), "temperatures")
    cuts = (Q(0), r**2 / (r**2 + 1 + r), (r**2 + 1) / (r**2 + 1 + r), Q(1))
    slopes = {"A": (1, 1, 1), "B": (1, r**3, 1), "C": (1, r**3, r**3)}

    def primitive(mat, t):
        return sum(s * (min(t, y) - min(t, x))
                   for s, x, y in zip(slopes[mat], cuts, cuts[1:]))

    flow = [[Q(0), Q(0)] for _ in temp]
    adj = [set() for _ in temp]
    for mat, i, j, g in rods:
        require(mat in slopes and type(g) is Q and g > 0, "material or factor")
        require(0 <= i < len(temp) and 0 <= j < len(temp) and i != j, "ends")
        adj[i].add(j)
        adj[j].add(i)
        for expt in (0, 1):
            I = g * (primitive(mat, temp[i][expt]) - primitive(mat, temp[j][expt]))
            require(I > 0 if expt == 0 else I < 0, "sign")
            flow[i][expt] += I
            flow[j][expt] -= I
    reached = {0}
    stack = [0]
    while stack:
        for w in adj[stack.pop()] - reached:
            reached.add(w)
            stack.append(w)
    require(len(reached) == len(temp), "connectivity")
    require(all(x == y == 0 for x, y in flow[2:]), "Kirchhoff balance")
    P, M = flow[0][0], flow[1][1]
    require(P > 0 and M > 0 and flow[1][0] == -P and flow[0][1] == -M,
            "terminal flux")
    return P / M


def controls():
    r, t, g = construct(2, Q(4))
    mat, i, j, w = g[0]
    cases = [
        (t, [("B", i, j, w)] + g[1:], "Kirchhoff balance"),
        (t, [(mat, i, j, 2 * w)] + g[1:], "Kirchhoff balance"),
        (t, [(mat, i, j, -w)] + g[1:], "material or factor"),
        (t, g[1:], "Kirchhoff balance"),
        (t + [t[-1]], g, "connectivity"),
        (t[:2] + [(t[2][0], t[2][1] / 2)] + t[3:], g, "Kirchhoff balance"),
        (t[:2] + [((t[2][0] + 1) / 2, t[2][1])] + t[3:], g, "Kirchhoff balance"),
        (t[::-1], g, "terminals"),
    ]
    for bad_t, bad_g, reason in cases:
        try:
            audit(r, bad_t, bad_g)
        except ValueError as exc:
            require(str(exc) == reason, "unexpected rejection reason")
        else:
            raise RuntimeError("accepted corrupted input")
    print("Rejected all", len(cases), "negative controls with the expected reasons.")
    try:
        construct(2, Q(101, 100))
    except ValueError as exc:
        require(str(exc) == "geometry", "unexpected small-contrast rejection")
    else:
        raise RuntimeError("missed invalid geometry at small contrast")
    print("Small-contrast guard passed for N=2, k=101/100.")


def display(x):
    with localcontext() as ctx:
        ctx.prec = 10
        return format(Decimal(x.numerator) / Decimal(x.denominator), ".8g")


def main():
    print("Exact rational checks. Decimal displays rounded to 8 significant digits.")
    print("N k rods r B-R (B-R)/(2P)")
    for n, k in [(2, Q(2)), (2, Q(5, 2)), (2, Q(4)), (2, Q(10)),
                 (2, Q(100)),
                 (2, Q(10000)), (2, Q(10**8)), (4, Q(2)), (8, Q(2)),
                 (10, Q(3, 2)), (12, Q(4, 3))]:
        r, temp, rods = construct(n, k)
        require(len(rods) == 2 + n * (4 * n + 2), "edge count")
        require(len(temp) == 3 + n * (2 * n + 1), "node count")
        R = audit(r, temp, rods)
        loss = 2 * r - 2 * k**n - R
        d = k**(-n)
        P = 2 * n**2 * d * (k - 1)**2 / k
        A = r + 1 + 1 / r
        den = 1 + d + 2 * d**2 + d**3 + d**4
        require(A * (1 + d + 2 * d**2)**2 > r * den**2, "path condition")
        require(R <= 2 * A / den, "path bound")
        require(0 < loss < 4 * P, "sample loss bracket")
        if n == 2 and k >= 10000:
            require(abs(loss / (2 * P) - 1) < Q(1, 100), "large k sample")
        print(n, k, len(rods), display(r), display(loss), display(loss / (2 * P)))
    controls()
    print("PASS. These finite checks do not prove the asymptotics.")


if __name__ == "__main__":
    main()
