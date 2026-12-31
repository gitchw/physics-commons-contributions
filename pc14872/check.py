"""Finite algebra checks for PC-14872. Run with python -B check.py."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import ceil


def require(ok, why):
    if not ok:
        raise ValueError(why)


def reject(label, test):
    try:
        test()
    except ValueError as err:
        require(str(err) == label, "unexpected rejection")
        print("PASS negative:", label)
    else:
        raise RuntimeError("mutation undetected: " + label)


def mv(matrix, vector):
    return [sum(x * y for x, y in zip(row, vector)) for row in matrix]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def solve(matrix, rhs):
    a = [row + [x] for row, x in zip(matrix, rhs)]
    n = len(a)
    for j in range(n):
        pivot = a[j][j]
        require(pivot != 0, "zero pivot")
        a[j] = [v / pivot for v in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                k = a[i][j]
                a[i] = [x - k * y for x, y in zip(a[i], a[j])]
    return [row[-1] for row in a]


# Small unequal cells satisfy the size inequalities directly.
N, W = 47, 15
M = ceil(F(6 * N, W))
sites, cells = range(N), range(M)
cell = [x * M // N for x in sites]
blocks = [[x for x in sites if cell[x] == j] for j in cells]
require(all(W <= 8 * len(r) and 4 * len(r) <= W for r in blocks), "cell sizes")


def distance(x, y):
    return min(abs(x - y), N - abs(x - y))


def validate(s):
    for x in sites:
        require(sum(s[x]) == 1, "nonstochastic")
        for y in sites:
            require(s[x][y] == s[y][x], "asymmetry")
            if distance(x, y) <= W:
                require(F(1, 4 * W) <= s[x][y] <= F(1, W), "band hole")
            else:
                require(s[x][y] == 0, "long jump")


S = [[F(int(distance(x, y) <= W), 2 * W + 1) for y in sites] for x in sites]
for i in range(0, N - 1, 3):
    delta = F(1 + i % 5, 16 * (2 * W + 1))
    for x in (i, i + 1):
        S[x][x] -= delta
        S[x][2 * i + 1 - x] += delta
validate(S)
require(all(any(S[x][x] != S[(x + shift) % N][(x + shift) % N] for x in sites)
            for shift in range(1, N)), "accidental periodicity")
print("PASS rough symmetric ring N=47 W=15 cells=19, no nonidentity shift")


def broken():
    t = [row[:] for row in S]
    x, y = 0, N - W
    for a, b in ((x, y), (y, x)):
        t[a][a] += t[a][b]
        t[a][b] = F()
    return t


reject("band hole", lambda: validate(broken()))
reject("nonstochastic", lambda: validate([[2 * v for v in row] for row in S]))


def lifted(u, skip_seam=False):
    p = [sum(u[x] for x in r) / len(r) for r in blocks]
    b = [u[x] - p[cell[x]] for x in sites]
    g = [p[(j + 1) % M] - p[j] for j in cells]
    J = [F() for j in cells]
    internal = [F() for x in sites]
    energy = F()
    # Orient each short pair clockwise once. W is strictly below N/2.
    for x in sites:
        for step in range(1, W + 1):
            y = (x + step) % N
            path = [(cell[x] + k) % M for k in range((cell[y] - cell[x]) % M)]
            if skip_seam:
                path = [j for j in path if j != M - 1]
            diff = sum(g[j] for j in path) + b[y] - b[x]
            require(diff == u[y] - u[x], "omitted seam")
            flux = S[x][y] * diff
            for j in path:
                J[j] += flux / W
            internal[y] += flux
            internal[x] -= flux
            energy += flux * diff / W
    Lu = [a - z for a, z in zip(u, mv(S, u))]
    require(energy == dot(u, Lu) / W, "energy mismatch")
    require(internal == Lu, "site divergence")
    for j in cells:
        require(J[j - 1] - J[j] == sum(Lu[x] for x in blocks[j]) / W,
                "current sign")


ramp = list(map(F, sites))
lifted(ramp)
reject("omitted seam", lambda: lifted(ramp, True))
for lam in (F(1, 16), F(1, 4096)):
    f = S[0][:]
    matrix = [[(1 + lam) * (x == y) - S[x][y] for y in sites] for x in sites]
    u = solve(matrix, f)
    require(mv(matrix, u) == f, "column residual")
    def centered(pole):
        require(sum(v - pole for v in u) == 0, "wrong pole")
    centered(1 / (N * lam))
    reject("wrong pole", lambda: centered((1 + lam) / (N * lam)))
    lifted(u)
    print("PASS exact column, pole, energy and current, lambda =", lam)

# A wrapped arc and a scalar comparison model at E=0, m=4i/5, eta=9/20.
a = [F(int((x - 40) % N < 19)) - F(19, N) for x in sites]
eta, q = F(9, 20), F(16, 25)
require(sum(a) == 0 and F(5, 4) - F(4, 5) == eta, "test parameters")


def resolvent(q):
    return solve([[F(i == j) - q * S[i][j] for j in sites] for i in sites],
                 [q * v for v in a])


plus, minus = resolvent(q), resolvent(-q)
term = (dot(a, plus) - dot(a, minus)) / 2
direct = solve([[F(i == j) - q**2 * dot(S[i], S[j]) for j in sites]
                for i in sites], [q * v for v in a])
require(term == dot(a, direct) and term > 0, "two signs")
reject("missing sign", lambda: require(dot(a, plus) / 2 == term, "missing sign"))
print("PASS deterministic two-sign identity for a wrapped interval")

# Independent dual calculation (20). Use g and all but the last internal
# coordinate in each cell. The last one is minus their sum.
basis = [{} for x in sites]
dual = [F() for j in cells]
running = F()
for j, block in enumerate(blocks):
    running -= sum(a[x] for x in block) / W
    dual[j] = running
    last = block[-1]
    for x in block[:-1]:
        basis[x][len(dual)] = 1
        basis[last][len(dual)] = -1
        dual.append((a[x] - a[last]) / W)
require(len(dual) == N and running == 0, "dual dimension")
gram = [[F() for col in sites] for row in sites]
for x in sites:
    for step in range(1, W + 1):
        y = (x + step) % N
        row = {(cell[x] + k) % M: 1 for k in range((cell[y] - cell[x]) % M)}
        for site, sign in ((x, -1), (y, 1)):
            for k, v in basis[site].items():
                row[k] = row.get(k, 0) + sign * v
        for i, v in row.items():
            for j, w in row.items():
                gram[i][j] += v * w * S[x][y] / W
cycle = [F(i < M) for i in sites]
y0, y1 = solve(gram, dual), solve(gram, cycle)
require(dot(cycle, y1) > 0, "nonpositive circulation cost")
optimum = dot(dual, y0) - dot(cycle, y0)**2 / dot(cycle, y1)
lap = [[F(i == j) - S[i][j] + F(1, N) for j in sites] for i in sites]
primal = dot(a, solve(lap, a)) / W
require(primal == optimum, "dual energy")
reject("fixed zero seam flux", lambda: require(primal == dot(dual, y0),
                                              "fixed zero seam flux"))
print("PASS independent primal and dual energies with optimized circulation")

# (19) on H = [[0,1,0],[1,0,0],[0,0,1]], E=1, eta=1.
# The eigenvalue 1 is double. Y equals 1 on it and 1/5 at -1.
Y = [[F(3, 5), F(2, 5), 0], [F(2, 5), F(3, 5), 0], [0, 0, 1]]
test = [F(2, 3), F(-1, 3), F(-1, 3)]
X = sum(Y[i][j]**2 * test[i] * test[j] for i in range(3) for j in range(3))
require(X > 0, "nonpositive overlap")
for x in range(-3, 4):
    for y in range(-3, 4):
        for z in range(-3, 4):
            norm2 = x*x + y*y + z*z
            residual2 = 2 * (x-y)**2
            mass = dot(test, [x*x, y*y, z*z])
            require(mass**2 <= X * (norm2 + residual2)**2, "residual bound")
print("PASS residual inequality on a repeated eigenspace and nearby vectors")

# Exact test of the trace normalization in (23), after cancelling pi^2.
# H has eigenvalues -1,1,1. The mixed pair touches both endpoints of J.
eigs = [-1, 1, 1]
vectors = [[1, -1, 0], [1, 1, 0], [0, 0, 1]]
norms = [dot(v, v) for v in vectors]
square = [[F(dot(vectors[i], [test[p] * vectors[j][p] for p in range(3)])**2,
             norms[i] * norms[j]) for j in range(3)] for i in range(3)]


def imag_at(center, height):
    # Invert the site matrix (H-center)^2+height^2, without diagonalizing H.
    a0 = 1 + center**2 + height**2
    a1 = 2 * center
    scale = height / (a0**2 - a1**2)
    return [[scale*a0, scale*a1, 0], [scale*a1, scale*a0, 0],
            [0, 0, height / ((1-center)**2 + height**2)]]


def mixed_trace(c1, c2, height):
    g1, g2 = imag_at(c1, height), imag_at(c2, height)
    return sum(g1[i][j] * test[j] * g2[j][i] * test[i]
               for i in range(3) for j in range(3))


for center, radius in [(F(0), F(1)), (F(1, 4), F(1, 3))]:
    offset = [(v - center) / radius for v in eigs]
    x, y = F(-2, 3), F(3, 5)
    for t in [F(1), F(1, 7)]:
        lhs = sum(square[i][j] * t**2 /
                  (((offset[i]-x)**2 + t**2) * ((offset[j]-y)**2 + t**2))
                  for i in range(3) for j in range(3))
        raw = mixed_trace(center + radius*x, center + radius*y, t*radius)
        require(lhs == radius**2 * raw and lhs > 0, "Poisson normalization")
reject("missing radius squared",
       lambda: require(lhs == raw, "missing radius squared"))
require(sum(map(sum, square)) == dot(test, test), "closed endpoints")
require(sum(square[i][j] for i in (1, 2) for j in (1, 2)) == F(5, 36),
        "repeated eigenspace compression")
print("PASS mixed energy normalization, endpoints and spectral compression")

# For a fixed energy difference, the two conjugate boundary values
# give the Lorentzian kernel after taking the real part.
for s in [F(0), F(1, 7), F(3)]:
    for dx in [F(-2), F(0), F(1, 11)]:
        r = s * dx
        u, v = F(1, 1 + r*r), r / (1 + r*r)
        require(u + r*v == 1 and v - r*u == 0, "complex reciprocal")
        require(0 < u <= 1, "kernel positivity")
print("PASS Lorentzian reciprocal and positivity")


# Exhaust all ordered spectra of length 10 with values -3,...,3.
# Verify the inclusion tests in Section 9, including tied boundary ranks.

cases = [0, 0]
for spectrum in combinations_with_replacement(range(-3, 4), 10):
    for start in range(7):
        center = spectrum[start + 1]
        block = set(range(start, start + 4))
        inside = {j for j, val in enumerate(spectrum) if val == center}
        if 3 * len(inside) < 4:
            require(inside <= block, "inner rank inclusion")
            cases[0] += 1
        left = sum(1 <= center - v <= 2 for v in spectrum)
        right = sum(1 <= v - center <= 2 for v in spectrum)
        if min(left, right) >= 4:
            outer = {j for j, val in enumerate(spectrum) if abs(val-center) <= 2}
            require(block <= outer, "outer rank inclusion")
            cases[1] += 1
require(min(cases) > 0, "empty inclusion tests")
print("PASS rank inclusions, inner and outer:", *cases)

# The two separate lower bounds in ER (2.17), checked without square roots.
def scale_ok(n, w, height):
    return min(w*w*height, (n*height)**2) >= 1


for n, w in [(10000, 60), (10000, 240), (10000, 100)]:
    threshold = max(F(1, n), F(1, w*w))
    for ratio in [F(1, 2), F(1), F(3, 2)]:
        require(scale_ok(n, w, ratio*threshold) == (ratio >= 1), "height range")
reject("submicroscopic lower bound",
       lambda: require(scale_ok(10000, 240, F(1, 20000)), "submicroscopic lower bound"))
print("PASS exact height range for the scale inequality")
print("Supplementary finite checks only. No asymptotic or official verdict.")
