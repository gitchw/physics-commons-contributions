"""Exact independent checks for the radius-five certificate. Python 3.9+."""
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path

D = 10**12
R = 5
ALPHABET = "012"
PERMS = list(permutations(ALPHABET))
B = ["".join(p) for n in range(R + 1) for p in product(ALPHABET, repeat=n)
     if all(i != j for i, j in zip(p, p[1:]))]
BALL = set(B)


def require(test, message):
    if not test:
        raise ValueError(message)


def read():
    f, T = {}, {}
    for line in Path(__file__).with_name("certificate.txt").read_text("ascii").splitlines():
        kind, *args, number = line.split()
        if kind == "f" and len(args) == 1:
            key, table = args[0], f
        elif kind == "T" and len(args) == 2:
            key, table = tuple("" if a == "-" else a for a in args), T
        else:
            raise ValueError("bad line")
        require(key not in table, "duplicate key")
        table[key] = int(number)
    return f, T


def reduced(w):
    ans = ""
    for c in w:
        ans = ans[:-1] if ans.endswith(c) else ans + c
    return ans


def relabel(w, p):
    return "".join(p[int(c)] for c in w)


@lru_cache(None)
def orbit(w):
    return min(relabel(u, p) for p in PERMS for u in (w, w[::-1]))


def parity(w):
    return sum(w.count(c) % 2 for c in ALPHABET)


def edge_key(i, x, y):
    return min(tuple(sorted((relabel(x, p), relabel(y, p))))
               for p in PERMS if p[int(i)] == "0")


def validate(f, T):
    # Every word of length at most 10 is the difference of two ball vertices.
    words = {reduced(x[::-1] + y) for x in B for y in B}
    require(len(B) == 94 and len(words) == 3070, "wrong ball")
    allowed = {orbit(w) for w in words if len(w) == 1 or parity(w) >= 2}
    require(set(f) == allowed, "wrong Fourier support")
    overlap = [x for x in B if reduced("0" + x) in BALL]
    keys = {edge_key("0", x, y) for x in overlap for y in overlap}
    require(set(T) == keys, "wrong overlap keys")


def local(f, T, up):
    # Matrix at the centre with parent edge 'up', scaled by |B| * D.
    n = len(B)
    Q = [[0] * n for _ in B]
    for a, x in enumerate(B):
        for b, y in enumerate(B):
            v = D if x == y else 0
            if (not x or not y or x[0] != y[0]) and abs(len(x) - len(y)) <= 1:
                w = x[::-1] + y
                v += (n // (1 + len(w) % 2)) * f.get(orbit(w), 0)
            for i in ALPHABET:
                u, z = reduced(i + x), reduced(i + y)
                if u in BALL and z in BALL:
                    if i == up:
                        v += n * T[edge_key(i, x, y)]
                    else:
                        v -= n * T[edge_key(i, u, z)]
            Q[a][b] = v
    require(Q == list(map(list, zip(*Q))), "asymmetry")
    return Q


def gluing(f, tables):
    """For (empty,w) test every possible exit from the common centres."""
    index = {w: i for i, w in enumerate(B)}
    count = 0
    words = {reduced(x[::-1] + y) for x in B for y in B}
    for w in words:
        target = len(B) * (f.get(orbit(w), 0) if w else D)
        common = {}
        for z in B:
            y = reduced(z[::-1] + w)
            if y in BALL:
                common[z] = (index[z[::-1]], index[y])
        for exit_vertex in common:
            for edge in ALPHABET:
                if reduced(exit_vertex + edge) in common:
                    continue
                total = 0
                for z, (a, b) in common.items():
                    up = (reduced(z[::-1] + exit_vertex) or edge)[0]
                    total += tables[up][a][b]
                require(total == target, "gluing mismatch")
                count += 1
    print("Gluing checks", count, "| reduced words", len(words))


def positive(Q):
    # Symmetric Bareiss elimination. Diagonal pivots are leading minors.
    M = [row[:] for row in Q]
    prev = 1
    for k, row in enumerate(M):
        pivot = row[k]
        require(pivot > 0, "nonpositive leading minor")
        for i in range(k + 1, len(M)):
            for j in range(i, len(M)):
                a, r = divmod(M[i][j] * pivot - row[i] * row[j], prev)
                require(r == 0, "inexact division")
                M[i][j] = a
        prev = pivot
    return len(str(prev))


def reject(action, message):
    try:
        action()
    except ValueError as e:
        if str(e) == message:
            return
        raise
    raise ValueError("unexpected acceptance")


def main():
    f, T = read()
    validate(f, T)
    print("Ball size", len(B), "| Fourier orbits", len(f), "| overlap orbits", len(T))
    Q = local(f, T, "0")
    tables = {"0": Q}
    for i in "12":
        other = local(f, T, i)
        tables[i] = other
        p = next(p for p in PERMS if p[0] == i)
        order = [B.index(relabel(x, p)) for x in B]
        require(all(Q[a][b] == other[u][v] for a, u in enumerate(order)
                    for b, v in enumerate(order)), "colour covariance")
    gluing(f, tables)
    digits = positive(Q)
    print("All three parent directions agree up to permutation")
    print("Positive leading minors", len(B), "| determinant digits", digits)
    t = f["0"]
    require(t == 612151094934 and 8 * t**2 < 3 * D**2, "wrong endpoint")
    require(8 * 612372436000**2 > 3 * D**2, "bad upper rounding")
    print("Certified coefficient", t, "/", D)
    reject(lambda: validate({**f, "010": 1}, T), "wrong Fourier support")
    reject(lambda: positive(local({**f, "0": D}, T, "0")), "nonpositive leading minor")
    reject(lambda: positive(local(f, {**T, ("", ""): -2*D}, "0")),
           "nonpositive leading minor")
    print("Rejected singleton leakage, unit visibility and a corrupted overlap")
    print("PASS (local certificate only)")


if __name__ == "__main__":
    main()
