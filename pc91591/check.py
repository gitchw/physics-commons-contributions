"""Supplement to proof.md. Finite checks only. Run with python -B check.py."""

from itertools import product
from math import comb, factorial, fsum, prod


def require(ok, label):
    if not ok:
        raise ValueError(label)


def geometry():
    for n in range(1, 33):
        inside = set(product(range(-n, n + 1), repeat=2))
        pairs = {((x, y), (x + i, y + j)) for x, y in inside
                 for i, j in [(1, 0), (0, 1), (-1, 0), (0, -1)]
                 if (x + i, y + j) not in inside}
        inner = {u for u, v in pairs}
        outer = {v for u, v in pairs}
        require(len(inner) == 8*n and len(outer) == len(pairs) == 8*n+4,
                "geometric boundaries")
        require(all(max(abs(i), abs(j)) == n+1 for i, j in outer), "step length")
        for i, j in inner:
            a, b = sorted((abs(i), abs(j)), reverse=True)
            require((a, -b) in inner and 2*a == 2*n, "reflected displacements")
            # Ordered running-coordinate distances dominate 0,1,1,2,2,... .
            distances = sorted(abs(i-t) for t in range(-n, n+1))
            require(all(d >= (k+1)//2 for k, d in enumerate(distances)), "side bound")
    for m in range(-65, 66):
        n, odd = divmod(abs(m), 2)
        denom = 1 if not n else (8*n*(8*n+4))**2
        require(odd in (0, 1) and denom <= 96**2*(1+abs(m))**4, "axis estimate")
    print("PASS square geometry, side weights and reflection for n = 1..32")


# Two rows of four vertices, numbered 0..3 and 4..7, left to right.
# Edges by bit index: top row (0..2), bottom (3..5), vertical (6..9).
M = 21
D = (2**M)*factorial(M)
P = [sum(comb(k, (k-j)//2)*(D//(2**k*factorial(k)))
         for k in range(j, M+1, 2)) for j in range(M+1)]
MASKS = range(1 << 10)


def integrals(s, t):
    """Integer Fourier sums for all masks, with a common factor per open edge removed."""
    d = [int(i == s) - int(i == t) for i in range(8)]
    total = [sum(d[:i+1])+sum(d[4:i+5]) for i in range(3)]
    a = [0]*len(MASKS)
    for top in product(range(-M, M+1), repeat=3):
        bottom = tuple(total[i]-top[i] for i in range(3))
        down = tuple(d[i]+left-right for i, (left, right) in
                     enumerate(zip((0,)+top, top+(0,))))
        f = top+bottom+down
        if any(abs(j) > M for j in f):
            continue
        support = sum(1 << i for i, j in enumerate(f) if j)
        a[support] += prod(P[abs(j)] for j in f)
    # Sum supports contained in each retained mask.
    for i in range(10):
        for m in MASKS:
            if m & (1 << i):
                a[m] += a[m ^ (1 << i)]
    return a


def ladder():
    left, right = 0b0011001001, 0b1100100100
    require(left & right == 0 and (left | right).bit_count() == 8, "edge split")
    u, v = (1, 5), (2, 6)
    x, y = 0, 7
    z = integrals(x, x)
    cache = {}

    def c(i, j):
        key = tuple(sorted((i, j)))
        if key not in cache:
            values = integrals(*key)
            cache[key] = [a/b for a, b in zip(values, z)]
        return cache[key]

    p = 2/3
    weights = [p**m.bit_count()*(1-p)**(10-m.bit_count()) for m in MASKS]

    def mean(values):
        return fsum(w*a for w, a in zip(weights, values))

    require(2*10*3**10/factorial(M+1) < 2e-15, "Taylor error budget")
    xy = c(x, y)
    require(xy[0] == 0 and xy[left | right] == 0, "disconnected masks")
    path = 0b1000000111  # 0-1-2-3-7
    require(abs(xy[path]-(P[1]/P[0])**4) < 1e-13, "single path")
    inner = [sum(c(x, i)[m & left] for i in u) for m in MASKS]
    outer = [sum(c(j, y)[m & right] for j in v) for m in MASKS]
    tol = 1e-11
    require(abs(mean([1]*len(MASKS))-1) < tol, "normalization")
    for m in MASKS:
        one = sum(c(x, i)[m & left]*c(i, y)[m] for i in u)
        two = sum(c(x, i)[m & left]*c(i, j)[m]*c(j, y)[m & right]
                  for i in u for j in v)
        require(xy[m] <= one+tol and one <= two+tol and
                two <= inner[m]*outer[m]+tol, "two cuts")
        for i in u:
            require(c(x, i)[m]*c(i, y)[m] <= xy[m]+tol, "concatenation")
    ab = mean([a*b for a, b in zip(inner, outer)])
    require(abs(ab-mean(inner)*mean(outer)) < tol, "independent restrictions")
    require(ab <= mean(inner)*sum(mean(c(j, y)) for j in v)+tol, "enlargement")
    print("PASS two cuts, concatenation and factorization on all 1024 ladder masks")
    print(f"beta = 1, p = 2/3, E[C] = {mean(xy):.9f}, E[inner] E[outer] = {ab:.9f}")

    # Negative controls: the two incorrect replacements must be detected.
    i = u[1]
    a = [c(x, i)[m & left] for m in MASKS]
    b = c(i, y)
    gap = mean([r*s for r, s in zip(a, b)])-mean(a)*mean(b)
    require(gap > 1e-6, "missed overlap in a single cut")
    print(f"REJECT single-cut independence: covariance = {gap:.9f}")
    partition = [z[m]/P[0]**10*(P[0]/D)**m.bit_count() for m in MASKS]
    tilted = mean([a*b for a, b in zip(partition, xy)])/mean(partition)
    require(tilted-mean(xy) > 1e-6, "missed change of disorder law")
    print(f"REJECT averaging before normalization: E[Z C]/E[Z] = {tilted:.9f}")


if __name__ == "__main__":
    geometry()
    ladder()
    print("PASS supplementary checks only")
