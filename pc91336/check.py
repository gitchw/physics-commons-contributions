"""Integer witnesses for PC-91336. Python 3.10+, standard library only."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import isqrt, prod
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
E = [i for i in range(29) if i not in (1, 5, 13)]
D = 1 << 120
L = 1 << 80
S = 1 << 34


def check(ok, message):
    if not ok:
        raise ValueError(message)


def load(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"))


def dot(u, v):
    return sum(map(int.__mul__, u, v))


def sq(v):
    return dot(v, v)


def norm2(a):
    return sum(sq(v) for v in a)


def add(x, y):
    return [a+b for a, b in zip(x, y)]


def matmul(a, b):
    bt = list(zip(*b))
    return [[dot(x, y) for y in bt] for x in a]


def identity(n, scale):
    return [[scale*int(i == j) for j in range(n)] for i in range(n)]


def defect(a, scale):
    return sum(sum((x - scale*int(i == j))**2 for j, x in enumerate(row))
               for i, row in enumerate(a))


def right_inverse(jac, den):
    # Fixed-point Gauss-Jordan with column selection. Only the two
    # inequalities rechecked on the original integer matrix matter.
    n = len(jac)
    a = [[(x*L)//den for x in row] for row in jac]
    b = identity(n, L)
    out = [[0]*n for _ in range(32)]
    used = set()
    for k in range(n):
        i = max((h for h in range(32) if h not in used), key=lambda h: abs(a[k][h]))
        p = a[k][i]
        check(p != 0, "deficient Jacobian")
        used.add(i)
        ak = a[k] = [(x*L)//p for x in a[k]]
        bk = b[k] = [(x*L)//p for x in b[k]]
        for h in range(n):
            if h != k:
                c = a[h][i]
                a[h] = [x-((y*c) >> 80) for x, y in zip(a[h], ak)]
                b[h] = [x-((y*c) >> 80) for x, y in zip(b[h], bk)]
        out[i] = k
    for i in used:
        out[i] = b[out[i]]
    return out


def witness(z, jac, den, target):
    # F(z/D) = jac*z/(2*den*D). jac/den is the derivative at z/D.
    check(len(z) == 32 and all(type(x) is int for x in z), "point format")
    check(len(jac) == len(target) and all(len(row) == 32 for row in jac), "shape")
    check(sq(z) < 16**2*D**2, "point too large")
    x, y = z[:16], z[16:]
    ix = [-a for a in x[8:]] + x[:8]
    check(16*(sq(x)*sq(y)-dot(x, y)**2-dot(ix, y)**2) > D**4, "dependent pair")
    for r, c in zip(jac, target):
        err = dot(r, z)*c.denominator - 2*den*D*c.numerator
        check(abs(err)*2**100 < 2*den*D*c.denominator, "large residual")
    w = right_inverse(jac, den)
    check(norm2(w) < (L*2**30)**2, "large right inverse")
    check(16*defect(matmul(jac, w), L*den) < (L*den)**2, "bad right inverse")


def yu_rows(a, z):
    # Gaussian integer coordinates of a. Directly use the real and
    # imaginary parts of a* x, without the proof's compound matrix.
    rows = []
    for v in a:
        re, im = map(list, zip(*v))
        p, q = re+im, [-c for c in im]+re
        row = []
        for x, sign in ((z[:16], 1), (z[16:], -1)):
            u, w = dot(p, x), dot(q, x)
            row += [sign*(u*b+w*c) for b, c in zip(p, q)]
        rows.append(row)
    return rows


def combine(a, i, j):
    b = a[:]
    if i != j:
        b[i] = add(b[i], b[j])
    return b[:j]+b[j+1:]


def mate(pair):
    return tuple(sorted((i+13) % 26 for i in pair))


def yu_points(a, data):
    all_pairs = set(combinations_with_replacement(range(26), 2))
    got = set()
    for i, j, z in data:
        got.update(((i, j), mate((i, j))))
        witness(z, combine(yu_rows(a, z), i, j), D*S*S, [0]*25)
    check(got == all_pairs and len(data) == 182, "Yu coverage")


def poly_vectors():
    # Coefficients of 2*r, in ascending order. Each pair is (Re, Im).
    r = [[(0, 0) for _ in range(15)] for _ in range(8)]
    for k in range(8):
        r[k][2*k] = (2, 0)
    for k, y in enumerate((2, 1, 2, -2, 2, 1, 2)):
        r[k][2*k+1] = (0, y)
    r[0][5] = r[4][13] = (0, 2)
    r[0][13] = r[1][11] = r[2][9] = (0, -2)
    # Coefficient vectors for the 16 real input coordinates.
    return r + [[(-y, x) for x, y in f] for f in r]


R = poly_vectors()


def kim_blocks():
    # Four times the coefficient matrices for |r(t)^T x|^2.
    blocks = []
    for k in range(29):
        m = [[sum(a*c+b*d for (a, b), (c, d) in
                  zip(f[max(0, k-14):], g[max(0, k-14):min(15, k+1)][::-1]))
              for g in R] for f in R]
        if k not in E:
            check(norm2(m) == 0, "gap")
        else:
            check(norm2(m) <= (4*32)**2, "coefficient bound")
            blocks.append(m)
    return blocks


def kim_rows(blocks, z):
    return [[dot(r, z[:16]) for r in m]+[-dot(r, z[16:]) for r in m] for m in blocks]


def invert(m):
    n = len(m)
    a = [list(map(F, row))+b for row, b in zip(m, identity(n, F(1)))]
    for k in range(n):
        h = next(i for i in range(k, n) if a[i][k])
        a[h], a[k] = a[k], a[h]
        a[k] = [x/a[k][k] for x in a[k]]
        for i in range(n):
            if i != k:
                c = a[i][k]
                a[i] = [x-c*y for x, y in zip(a[i], a[k])]
    return [row[n:] for row in a]


def cardinal():
    m = [[i**j for j in E] for i in range(1, 27)]
    c = list(zip(*invert(m)))
    for i, v in enumerate(c):
        for j, row in enumerate(m):
            check(sum(a*b for a, b in zip(v, row)) == int(i == j), "cardinal values")
    return c


def kim_target(c, i, j):
    v = list(c[i]) if i == j else [x-y for x, y in zip(c[i], c[j])]
    d = max(v, key=abs)
    return [x/d for x in v]


def kim_points(blocks, c, data):
    check([(i, j) for i, j, z in data] ==
          list(combinations_with_replacement(range(26), 2)), "Kim coverage")
    for i, j, z in data:
        witness(z, kim_rows(blocks, z), 4*D, kim_target(c, i, j))

def root_bound(a):
    # Upward rounding of sqrt(a) for a nonnegative integer.
    return isqrt(a)+1 if a else 0


def tail_limits():
    return [F(0) if j == 0 else
            prod(F(i, abs(i-j)) for i in E[1:] if i != j) / 32**j for j in E]


def tail(blocks, c, packet):
    z, w = packet
    h = 2**60
    check(len(z) == len(w) == 32 and all(len(r) == 26 for r in w), "box shape")
    check(all(type(t) is int for r in [z]+w for t in r), "box format")
    a = tail_limits()
    v = [F(1)] + [(-1)**i*a[i]/2 for i in range(1, 26)]
    # The first 25 integers multiplied by 6 give a second lower envelope.
    check(all(abs(c[-1][k]/c[-1][0])/6**j < a[k]
              for k, j in enumerate(E) if k), "spaced nodes")
    t = [t/2 for t in a]
    check(sum(t) < F(1, 7), "box width")
    jac = kim_rows(blocks, z)
    err = [F(dot(r, z), 8*h*h)-x for r, x in zip(jac, v)]
    check(sum(abs(x) for x in err) < F(1, 10**6), "center")
    check(10**12*defect(matmul(jac, w), 4*h*h) < (4*h*h)**2, "linearization")
    # T[k,i,j] = (W^T diag(M_k,-M_k) W)[i,j]/(8*h^2)
    wt = list(zip(*w))
    gram = [[0]*26 for _ in E]
    for m in blocks:
        b = matmul(m, w[:16])+[[-x for x in r] for r in matmul(m, w[16:])]
        q = matmul(wt, b)
        for i in range(26):
            for j in range(26):
                gram[i][j] += q[i][j]**2
    den = 8*h*h
    k = F(root_bound(sum(map(sum, gram))), den)
    b = sum(2*t[i]*root_bound(sum(row)) for i, row in enumerate(gram))/den
    a0 = sum(t[i]*t[j]*root_bound(u) for i, row in enumerate(gram)
             for j, u in enumerate(row))/den
    check(k < F(31, 5) and b < F(37, 100) and a0 < F(6, 1000), "box tensor")
    rho = F(1, 20)
    check(F(2, 10**6)+a0+b*rho+k*rho**2 < rho, "box inclusion")


def exterior(a):
    # 325 projectors onto exterior products, evaluated at i = 256 mod 65537.
    p = 65537
    pairs = list(combinations(range(8), 2))
    def wedge(x, y, unit):
        u = [(b+unit*c) % p for b, c in x]
        v = [(b+unit*c) % p for b, c in y]
        return [(u[k]*v[l]-u[l]*v[k]) % p for k, l in pairs]
    # Retain selected columns to reduce cost. Failure is inconclusive.
    pivots = load("columns.json")
    check(len(pivots) == 325 and len(set(pivots)) == 325
          and all(0 <= i < 784 for i in pivots), "minor")
    basis = {}
    for x, y in combinations(a, 2):
        u, v = wedge(x, y, 256), wedge(x, y, -256)
        row = [(u[i//28]*v[i % 28]) % p for i in pivots]
        for i in range(325):
            b = row[i]
            if b:
                if i not in basis:
                    t = pow(b, -1, p)
                    basis[i] = [(t*g) % p for g in row[i:]]
                    break
                row[i:] = [(g-b*f) % p for g, f in zip(row[i:], basis[i])]
    check(len(basis) == 325, "exterior rank")



def digest(a):
    from hashlib import sha256
    return sha256(json.dumps(a, separators=(",", ":")).encode("ascii")).hexdigest()


def direct(a, z):
    # Direct Gaussian integer products, with no derivative or coefficient matrix.
    def intensity(v, x):
        r = sum(b*u+c*w for (b, c), u, w in zip(v, x[:8], x[8:]))
        s = sum(b*w-c*u for (b, c), u, w in zip(v, x[:8], x[8:]))
        return r*r+s*s
    return [intensity(v, z[:16])-intensity(v, z[16:]) for v in a]


def merge_values(values, i, j):
    a = values[:]
    if i != j:
        a[i] += a[j]
    return a[:j]+a[j+1:]


def cross_check(a, blocks):
    check(digest(a) == "3fc49c521ef3fe1b82fadf6144881a5d1ae470d9823c90afbaada6c625929bde",
          "Yu data mismatch")
    nodes = range(1, 27)
    q = [[[sum(x*t**k for k, (x, y) in enumerate(v)),
           -sum(y*t**k for k, (x, y) in enumerate(v))] for v in R[:8]] for t in nodes]
    check(digest(q) == "103050071a9ce60ba2985cd80faf3373a0f1f8398d850fe0e986a28b9697abfb",
          "Kim data mismatch")
    # This check uses the original node vectors on every stored center.
    for filename, v in (("yu.json", a), ("kim.json", q)):
        factors = [2**68 if v is a else sum(t**k for k in E) for t in nodes]
        for i, j, z in load(filename):
            values = direct(v, z)
            check(values[i] != 0, "missing direction")
            for error, bound in zip(merge_values(values, i, j), merge_values(factors, i, j)):
                check(abs(error)*2**100 < 8*D**2*bound, "raw intensity residual")
    # A basis plus pairwise sums determines every real quadratic form.
    basis = identity(16, 1)
    tests = [list(range(-16, 16))]
    for i in range(16):
        for j in range(i, 16):
            tests.append(add(basis[i], basis[j])+[0]*16)
    for z in tests:
        check(direct(a, z) == [dot(r, z) for r in yu_rows(a, z)], "Yu evaluation")
        coeff = [dot(r, z) for r in kim_rows(blocks, z)]
        check(direct(q, z) == [sum(t**k*v for k, v in zip(E, coeff)) for t in nodes],
              "Kim evaluation")

def controls(a, data, blocks, c):
    def reject(label, f):
        try:
            f()
        except ValueError:
            return
        raise AssertionError(label)
    i, j, z = data[0]
    reject("wrong deletion", lambda: witness(
        z, combine(yu_rows(a, z), 1, 1), D*S*S, [0]*25))
    reject("zero pair", lambda: witness([0]*32, [[0]*32]*25, D, [0]*25))
    reject("singular", lambda: right_inverse([[0]*32]*25, 1))
    _, _, z = load("kim.json")[0]
    reject("wrong target", lambda: witness(
        z, kim_rows(blocks, z), 4*D, kim_target(c, 0, 1)))
    bad = load("box.json")
    bad[1][0] = [0]*26
    reject("tampered box", lambda: tail(blocks, c, bad))
    # A direct nonzero collision for a degenerate real frame.
    z = [D]+[0]*8+[D]+[0]*6+[D]+[0]*8+[-D]+[0]*6
    real = [[(x, 0) for x, y in v] for v in a]
    check(all(dot(r, z) == 0 for r in yu_rows(real, z)), "real frame")


def polynomial_tests():
    # Different construction: multiply 25 prescribed factors by a cubic
    # and solve for its three nonconstant terms via the gap equations.
    cases = [[32]*25, list(range(6, 151, 6)), [32+F(i, 10000) for i in range(25)],
             list(range(32, 57)), [6*i+i*i for i in range(1, 26)], list(range(1, 26))]
    for nodes in cases:
        a = [F(1)]
        for t in nodes:
            a = [x-y/t for x, y in zip(a+[F(0)], [F(0)]+a)]
        gap = (1, 5, 13)
        inv = invert([[a[k-h] if k >= h else F(0) for h in (1, 2, 3)] for k in gap])
        b = [F(1)]+[-sum(x*a[k] for x, k in zip(row, gap)) for row in inv]
        c = [sum(b[h]*a[k-h] for h in range(4) if 0 <= k-h < 26) for k in range(29)]
        check(all(c[k] == 0 for k in gap), "cubic")
        mag = [(-1)**j*c[k] for j, k in enumerate(E) if j]
        check(min(mag) > 0, "signs")
        limits = tail_limits()[1:]
        if nodes[0] == nodes[-1]:
            check(mag == limits, "confluent limit")
        inside = all(x <= y for x, y in zip(mag, limits))
        check(inside == (nodes[0] != 1), "box applicability")


def main():
    a = load("yu_frame.json")
    check(len(a) == 26 and all(len(v) == 8 and 0 < sum(sq(b) for b in v)
          < 2*S*S for v in a), "Yu norms")
    for v, w in zip(a[:13], a[13:]):
        check([[-x, y] for x, y in v[4:]]+[[x, -y] for x, y in v[:4]] == w, "pairing")
    blocks, c = kim_blocks(), cardinal()
    cross_check(a, blocks)
    print("PASS published arrays, direct intensities on 136 polarization tests + one general pair")
    print("PASS raw intensity residuals on all 533 centers")
    tail(blocks, c, load("box.json"))
    print("PASS Kim: missing degrees 1,5,13; exact interpolation and both node bounds")
    print("PASS uniform box: residual and derivative defect < 1e-6; A < .006, B < .37, K < 6.2")
    polynomial_tests()
    print("PASS cubic-factor cross-check on six lists, including the confluent limit and an outside case")
    data = load("yu.json")
    yu_points(a, data)
    print("PASS Yu: 182 certified points cover 26 deletions + 325 mergers by symmetry")
    kim_points(blocks, c, load("kim.json"))
    print("PASS Kim: 351 certified points cover 26 deletions + 325 mergers")
    exterior(a)
    print("PASS Yu: 325 independent exterior projectors modulo 65537")
    controls(a, data, blocks, c)
    print("PASS controls: wrong deletion, dependent pair, singular system, wrong target, altered box, real frame")
    print("Scope: lower-bound certificates only. The two 26-outcome upper bounds are cited.")


if __name__ == "__main__":
    main()
