"""Small, deterministic checks for PC-91541. Python 3.10+, standard library only."""
from fractions import Fraction as Q
from math import ceil, floor, sqrt


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def mat(n, m, fn):
    return [[fn(i, j) for j in range(m)] for i in range(n)]


def eye(n):
    return mat(n, n, lambda i, j: int(i == j))


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def transpose(a):
    return list(map(list, zip(*a)))


def scale(c, a):
    return [[c*x for x in row] for row in a]


def add(*aa):
    return [[sum(xs) for xs in zip(*rows)] for rows in zip(*aa)]


def sub(a, b):
    return add(a, scale(-1, b))


def mul(a, *rest):
    for b in rest:
        check(len(a[0]) == len(b), "dimensions")
        bt = transpose(b)
        a = [[sum(x*y for x, y in zip(row, col) if x and y)
              for col in bt] for row in a]
    return a


def comm(a, b):
    return sub(mul(a, b), mul(b, a))


def zero(a):
    return not any(any(row) for row in a)


def rank(a):
    b = [list(map(Q, row)) for row in a]
    r = 0
    for j in range(len(b[0])):
        k = next((k for k in range(r, len(b)) if b[k][j]), None)
        if k is None:
            continue
        b[k], b[r] = b[r], b[k]
        for k in range(r+1, len(b)):
            if b[k][j]:
                t = b[k][j]/b[r][j]
                b[k] = [x-t*y for x, y in zip(b[k], b[r])]
        r += 1
    return r


def kron(a, b):
    h, w = len(b), len(b[0])
    return mat(len(a)*h, len(a[0])*w,
               lambda i, j: a[i//h][j//w]*b[i % h][j % w])


def psd(a):
    """Exact symmetric Schur complements with zero-pivot check."""
    a = [list(map(Q, row)) for row in a]
    check(a == transpose(a), "symmetry")
    while a:
        p, v = a[0][0], a[0][1:]
        if p < 0 or (not p and any(v)):
            return False
        a = [row[1:] for row in a[1:]]
        if p:
            a = sub(a, mat(len(v), len(v), lambda i, j: v[i]*v[j]/p))
    return True


def projector(v):
    return scale(1 / sum(Q(x)**2 for x in v),
                 mat(len(v), len(v), lambda i, j: v[i]*v[j]))


def cycle(n, sign=1):
    w = [Q(1, 2)**min(i, n-i) for i in range(n)]
    d = scale(0, eye(n))
    for j in range(n):
        a, b = j, (j+1) % n
        if w[a] < w[b]:
            a, b = b, a
        d[j][a], d[j][b] = -w[b]/w[a], sign if j == n//2 else 1
    return d, w


def check_cycles():
    for n in range(4, 14):
        d, w = cycle(n)
        t, _ = cycle(n, -1)
        check(rank(d) == n-1 and rank(t) == n, "rank increase")
        check(zero(mul(d, [[x] for x in w])), "kernel")
        rhs = scale(Q(1, 4), sub(eye(n), projector(w)))
        check(psd(sub(mul(transpose(d), d), rhs)), "untwisted gap")
        res = mul(t, [[x] for x in w])
        q = sum(r[0]**2 for r in res) / sum(x*x for x in w)
        check(q == 4*w[n//2]**2/sum(x*x for x in w), "Rayleigh quotient")
        if n == 12:
            check(q < Q(1, 1000), "small lifted eigenvalue")
            print("L=12 negative control: pi-twist positive eigenvalue <=",
                  q, "< 1/1000 despite zero-flux gap >= 1/4")
    print("Exact cycle checks L=4..13: kernel, gap inequality and rank jump passed")


def maps(n, sign):
    x = kron(cycle(n, sign)[0], eye(n))
    y = kron(eye(n), cycle(n)[0])
    return x+y, [a+b for a, b in zip(scale(-1, y), x)]


def check_two_dimensions():
    n = 4
    t, s = maps(n, 1)
    u, v = maps(n, -1)
    for a, b, r in [(t, s, 15), (u, v, 16)]:
        check(rank(a) == rank(b) == r and zero(mul(b, a)), "complex")
        pos, neg = mul(a, transpose(a)), mul(transpose(b), b)
        check(rank(pos) == rank(neg) == r and zero(mul(pos, neg)), "signs")
    check(not zero(mul(s, u)), "inconsistent seam should break orthogonality")
    print("Exact 4x4 torus: sign ranks (15,15) -> (16,16), m=2, ground rank 4")
    print("Negative control: twisting only one map breaks the zero product")


def check_fock():
    # All matrices are real rational. The commutator sign test is bilinear.
    a = []
    for j in range(4):
        bit = 1 << j
        a.append(mat(16, 16, lambda x, y:
                     (-1)**((y & (bit-1)).bit_count())
                     if y & bit and x == y-bit else 0))

    def ann(vec):
        return add(*(scale(x, op) for x, op in zip(vec, a)))

    def dg(h):
        return add(*(scale(h[i][j], mul(transpose(a[i]), a[j]))
                     for i in range(4) for j in range(4)))

    modes = scale(Q(1, 2), [[1, 1, 1, 1], [1, -1, 1, -1],
                            [1, 1, -1, -1], [1, -1, -1, 1]])
    f, z, e1, e2 = map(projector, modes)
    e = add(e1, e2)
    nf, nz, n1, n2 = map(dg, [f, z, e1, e2])
    h = add(sub(eye(16), nf), scale(2, n1), scale(3, n2), mul(n1, n2))
    vacuum = [[int(j == 0)] for j in range(16)]
    first = mul(transpose(ann(modes[0])), vacuum)
    second = mul(transpose(ann(modes[1])), first)
    p0 = mul(first, transpose(first))
    p = add(p0, mul(second, transpose(second)))
    check(tr(p) == 2 and mul(p, p) == p and zero(mul(h, p)), "ground space")
    check(rank(h) == 14 and psd(sub(h, sub(eye(16), p))), "full-space gap")

    def mean(x):
        return Q(tr(mul(p, x)), 2)

    pos = mat(4, 4, lambda i, j: mean(mul(a[i], h, transpose(a[j]))))
    neg = mat(4, 4, lambda i, j: mean(mul(transpose(a[j]), h, a[i])))
    c = mat(4, 4, lambda i, j: mean(mul(transpose(a[j]), a[i])))
    check(pos == add(scale(2, e1), scale(3, e2)) and neg == f, "forms")
    check(c == add(f, scale(Q(1, 2), z)) and c != f, "trace weight")
    q = projector([1, 0, 0, 0])
    diag = add(*(mul(w, q, w) for w in [e, f, z]))
    check(zero(comm(dg(diag), p)), "admissible string")
    # Lifting the kernel by choosing a preferred zero-mode filling loses nz/2.
    check(mean(nz) == Q(1, 2) and tr(mul(p0, nz)) == 0, "wrong state")
    x, y = projector([1, 0, 0, 0]), scale(0, eye(4))
    y[0][2], y[2][0] = 1, -1
    val = mean(comm(dg(x), dg(y)))
    check(val == tr(mul(c, comm(x, y))) and val != 0, "trace reduction")
    for w in (e, f, z):
        check(tr(mul(w, comm(x, y))) ==
              -tr(mul(w, comm(comm(x, w), comm(y, w)))), "curvature sign")
    print("Exact 16-state interacting check: forms, full gap, strings, sign passed")
    print("Negative control: ground trace of zero occupation = 1/2, chosen sea = 0")

    # Rephase every occupation state. All coefficients are dyadic here.
    phases = [1, 1j, -1, -1j]
    phase = [1 for _ in range(16)]
    for x0 in range(16):
        for j in range(4):
            if x0 & (1 << j):
                phase[x0] *= phases[j]

    def rotate(op, u):
        return mat(len(u), len(u), lambda i, j: u[i]*op[i][j]*u[j].conjugate())

    hp, pp = rotate(h, phase), rotate(p, phase)
    for form, expected in (
            (lambda i, j: mul(a[i], hp, transpose(a[j])), pos),
            (lambda i, j: mul(transpose(a[j]), hp, a[i]), neg),
            (lambda i, j: mul(transpose(a[j]), a[i]), c)):
        actual = mat(4, 4, lambda i, j: tr(mul(pp, form(i, j)))/2)
        check(actual == rotate(expected, phases), "complex index order")
        check(actual != transpose(actual), "transpose should change the answer")
    print("Complex rephasing: both forms and density detect a wrong transpose")


def check_collar():
    # At remote sites, a collar correction acting on the vacuum has a
    # single vacuum matrix element. Even an unknown scalar on the occupied
    # ground sector can only add one common parameter to those amplitudes.
    _, w = cycle(16)
    remote = [2, 3, 4, 11, 12, 13]
    design = [[w[i], -w[i]] for i in remote]
    target = [[w[i]*int(i < 8)] for i in remote]
    check(rank(design) == 1 and rank([x+y for x, y in zip(design, target)]) == 2,
          "inconsistent remote equations")
    print("Exact collar obstruction: coefficient rank 1, augmented rank 2")


def check_geometry():
    # Check local differences on the cover, including the fundamental seams.
    for n in (128, 257):
        y0, delta = -sqrt(3)/8, 1/200

        def clip(x, center):
            d = (x-center+0.5) % 1 - 0.5
            shift = max(0, min(abs(d), delta, 3*delta-abs(d)))
            return center + (shift if d >= 0 else -shift)

        def step(i, j):
            x, y = i/n, j/n
            u = -1/8 + sqrt(1/16-clip(y, y0)**2)
            v = -sqrt(1/16-(clip(x, 0)-1/8)**2)
            return -ceil(x-u), floor(y-v)

        hits = 0
        for i in range(-n//2, -n//2+n):
            for j in range(-n//2, -n//2+n):
                a, b = step(i, j)
                check(step(i+n, j) == (a-1, b) and
                      step(i, j+n) == (a, b+1), "period increments")
                square = [step(i+di, j+dj) for di in (0, 1) for dj in (0, 1)]
                if all(len(set(col)) > 1 for col in zip(*square)):
                    hits += 1
                    check(abs(i/n) < 4/n and abs(j/n-y0) < 4/n, "extra crossing")
        check(hits, "no detected crossing")
        # A finer local patch compares the signs to both disk indicators.
        n2 = n*64
        for i in range(-15, 16):
            for j in range(round(n*y0)-2, round(n*y0)+3):
                # Reuse step at fractional lattice coordinates.
                x, y = i/n2, (round(n2*y0)+j-round(n*y0))/n2
                a, b = step(x*n, y*n)
                check((a+1, b+1) == (int((x+1/8)**2+y*y <= 1/16),
                                      int((x-1/8)**2+y*y <= 1/16)), "disk signs")
    print("Floating geometry checks: periods, lower crossing, both disk signs passed")


if __name__ == "__main__":
    check_cycles()
    check_two_dimensions()
    check_fock()
    check_collar()
    check_geometry()
    print("PASS: finite illustrations only. No official checker or proof automation.")
