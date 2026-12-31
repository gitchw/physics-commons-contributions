"""Exact local checks for the argument. Python 3.9+, standard library."""
from fractions import Fraction as F
from math import isqrt

P = 1_000_003
X = list(range(1, 13))
Y = [242, 1711, 3287, 8960, 11981, 13150, 17898, 20377,
     21652, 32118, 33617, 33867]
CELLS = [(i, j) for i in range(12) for j in range(12)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rref(rows):
    """Row reduce over F_P. Last column is the right side."""
    rows = [[x % P for x in row] for row in rows]
    pivots = []
    for j in range(len(rows[0]) - 1):
        k = len(pivots)
        i = next((i for i in range(k, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[k], rows[i] = rows[i], rows[k]
        inv = pow(rows[k][j], -1, P)
        v = rows[k] = [x * inv % P for x in rows[k]]
        for t, row in enumerate(rows):
            if t != k and row[j]:
                a = row[j]
                rows[t] = [(x - a * y) % P for x, y in zip(row, v)]
        pivots.append(j)
    require(all(row[-1] == 0 for row in rows[len(pivots):]), "inconsistent")
    sol = [0] * (len(rows[0]) - 1)
    for i, j in enumerate(pivots):
        sol[j] = rows[i][-1]
    return len(pivots), sol


def tests(k):
    for h in range(12):
        for d in range(k):
            yield [Y[j]**d if i == h else 0 for i, j in CELLS]
            yield [X[i]**d if j == h else 0 for i, j in CELLS]


def block_rank(k, pattern):
    keep = [t for t, (i, j) in enumerate(CELLS)
            if (j // 3 - i // 3) % 4 in pattern]
    rows = [[v[t] for t in keep] + [0] for v in tests(k)]
    rank, _ = rref(rows)
    require(rank == 24*k - k*k, "deficient block rank")
    return rank


def node_weights(nodes):
    # Evaluate affine interpolation and its derivative at zero.
    a, b = nodes[:2]
    inv = pow(b-a, -1, P)
    return [(b*inv, -inv), (-a*inv, inv)] + [(0, 0)] * 10


def mixed(flat=False):
    # A single modular specialization, independent of the block proof.
    # The third coordinate below is expressed in units of sqrt(2).
    roots, normal, target = [], [], []
    xp, yp = node_weights(X), node_weights(Y)
    for i, j in CELLS:
        x, y = X[i], Y[j]
        v = (1-x*y, x+y, -1-x*y)
        d = (1+x*x)*(1+y*y) + 2*(1+x*y)**2
        require(d == v[0]**2 + v[1]**2 + 2*v[2]**2, "normal")
        root = pow(d, (P+1)//4, P)
        require(root and (root*root-d) % P == 0, "square root")
        roots.append(1 if flat else root)
        normal.append(v)
        a, l = xp[i]
        b, m = yp[j]
        target.append((a*b-l*m)*pow(2, -1, P) % P)
    rows = [row+[0] for row in tests(3)]
    for row in tests(2):
        rhs = sum(t*z for t, z in zip(row, target))
        rows.append([t*z for t, z in zip(row, roots)] + [rhs])
    rank, w = rref(rows)
    require(rank == 107, "mixed rank")
    for side, nodes, pairs in [(0, X, xp), (1, Y, yp)]:
        total = [0]*3
        for h, (x, (a, l)) in enumerate(zip(nodes, pairs)):
            ids = [t for t, ij in enumerate(CELLS) if ij[side] == h]
            expected = (a+x*l, x*a-l, -a+x*l)
            for i in range(3):
                linear = sum(w[t]*roots[t]*normal[t][i] for t in ids)
                require((2*linear-expected[i]) % P == 0, "linear transport")
                total[i] += linear
                for j in range(3):
                    quad = sum(w[t]*normal[t][i]*normal[t][j] for t in ids)
                    require(quad % P == 0, "quadratic transport")
        require([x % P for x in total] == [1, 0, 0], "dipole direction")
    return rank


def winding(reverse_sign=True):
    # Units of a turn. The second step is backward, the last crosses zero.
    nodes = [F(1, 10), F(7, 10), F(4, 10), F(11, 10)]
    for i in range(100):
        t = F(2*i+1, 200)
        count = 0
        for x, y in zip(nodes, nodes[1:]):
            sign = -1 if x > y and reverse_sign else 1
            if any(min(x, y) < t+k < max(x, y) for k in (0, 1)):
                count += sign
        require(count == 1, "signed arc count")


def constants(first=F(5, 4)):
    a = [F(1), first]
    for n in range(1, 12):
        a.append(((F(5, 2)-n)*a[n] + n*a[n-1]) / (2*(n+1)))
    require(all(v > 0 for v in a[:12]) and a[12] < 0, "sign induction")
    require([v.numerator for v in a] == [
        1, 5, 23, 61, 491, 1267, 4435, 12941, 131891, 574999,
        404233, 7812395, -32412737], "coefficient list")
    mean = (1+F(1, 18)+F(1, 96))/6 + (1+F(1, 12)+F(1, 48))/9
    var = F(5, 24) - (4*mean / F(22, 7))**2
    require(mean == F(173, 576) and var < F(1, 16), "variance")
    return a[12], var


def main():
    require(P % 4 == 3 and all(P % i for i in range(2, isqrt(P)+1)), "prime")
    print("Block ranks:", block_rank(3, {0, 1}), block_rank(2, {2, 3}))
    print("Mixed rank modulo", P, "=", mixed())
    print("Linear marginals transported and quadratic marginals zero (mod prime).")
    winding()
    print("Forward, backward and wrapping arc test passed.")
    a12, var = constants()
    print("a_12 =", a12, "  variance upper bound =", var)
    for name, f in [
        ("disconnected blocks", lambda: block_rank(3, {0})),
        ("constant multiplier", lambda: mixed(flat=True)),
        ("unsigned backward step", lambda: winding(False)),
        ("altered Taylor coefficient", lambda: constants(F(-5, 4))),
    ]:
        try:
            f()
        except ValueError as exc:
            print("Rejected", name, "-", exc)
        else:
            raise RuntimeError("missed negative control: " + name)
    print("Local checks passed. The continuum claim requires the proof.")


if __name__ == "__main__":
    main()
