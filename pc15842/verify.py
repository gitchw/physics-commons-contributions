"""Exact arithmetic checks for selected steps of proof.md. Standard library only."""
from fractions import Fraction as F
from itertools import product


def require(test, name):
    if not test:
        raise ValueError(name)


def negative(name, fn):
    try:
        fn()
    except ValueError as exc:
        require(str(exc) == name, "unexpected rejection")
        print("PASS negative control - rejected", name)
        return
    raise RuntimeError("undetected error in " + name)


def margins(parameter_width=800, correction=500):
    # Every expression here is affine in d. Positive value at 3 and
    # nonnegative slope check all integer d >= 3, without floating point.
    def check(d):
        r = 2400*d
        return {
            "complex defect after inversion": (r-2)*F(1, 2)-2-2*r*F(1, 5),
            "starting transverse error": parameter_width*d-3-600*d,
            "starting phase error": 2*r*F(1, 5)-600*d,
            "constant matrix perturbation": 100*d-2*d-6-3,
            "triangular solve": 12*d-(2*d+6+3+2*d+3),
            "linear remainder": 40*d-(3+1+12*d),
            "quadratic remainder": 40*d-(10+24*d),
            "Newton decay in h": 2*600*d-40*d-600*d,
            "Newton decay in step": 2*80*d-40*d-80*d,
            "sum of corrections": 600*d-15*d-correction*d,
            "real linear inverse": 30*d-(8*d+6+2*d+3),
            "Taylor derivatives": 30*d-(3+6*(2*d+1)),
            "real interpolation": (correction*d-100*d)*F(1, 2)-150*d,
            "uniqueness": 150*d-2*30*d,
            "parameter determinant": (2*correction-parameter_width)*d,
            "parameter Cauchy estimate": r-parameter_width*d,
            "phase differentiation": 10*r-(4*(r+1)+1),
            "power conversion after division by r cubed": 10**6-10*1000*22,
        }
    a, b = check(3), check(4)
    for key in a:
        require(0 < a[key] <= b[key], key)
    print("PASS", len(a), "affine exponent margins for all d >= 3")


def inverse_bound(slope, intercept, chart):
    # Candidate inverse exponent slope*j+intercept. In a partition with
    # k parts their orders sum to j, so the residual is affine in k.
    require(slope+intercept >= 1, "first inverse")
    def slack(k):
        outer = k if chart else 1
        return intercept-(1+outer+k*intercept)
    require(0 <= slack(2) <= slack(3), "inverse recurrence")


def matrix(q, v):
    return (q[0]*v[0]+q[1]*v[1], q[2]*v[0]+q[3]*v[1])


def inv(q):
    a, b, c, d = q
    require(a*d-b*c == 1, "unit determinant")
    return (d, -b, -c, a)


def sub(a, b):
    return (a[0]-b[0], a[1]-b[1])


def mean(v):
    return sum(v, F(0))/len(v)


def solve_zero_mean(v):
    # R for a finite cyclic shift, on projected data.
    out = [F(0)]
    for val in v[:-1]:
        out.append(out[-1]-val+mean(v))
    return [x-mean(out) for x in out]


def direct_test(frame, bp, S, omit_mean=False):
    """Assemble (8) directly and find its rank, without cohomology solves."""
    n = len(frame)
    dim = 2*n+2
    rows = [[F(0)]*dim for i in range(dim)]
    for i in range(n):
        for j in range(2):
            row = rows[2*i+j]
            row[2*i+j] += 1
            row[2*((i+1) % n)+j] -= 1
            if j == 0:
                row[2*i+1] += S[i]
            for k in range(2):
                row[2*n+k] -= bp[i][2*j+k]
                if not (omit_mean and j == 0):
                    rows[2*n+j][2*i+k] = frame[i][2*j+k]
    for j in range(dim):
        pivot = next((i for i in range(j, dim) if rows[i][j]), None)
        require(pivot is not None, "missing normalization")
        rows[j], rows[pivot] = rows[pivot], rows[j]
        for i in range(j+1, dim):
            ratio = rows[i][j]/rows[j][j]
            rows[i] = [x-ratio*y for x, y in zip(rows[i], rows[j])]


def cyclic_test(wrong_sign=False, omit_mean=False):
    # Check the mean system in (8) against manufactured vector solutions,
    # with exact fractions and both zero and nonconstant shear.
    size = 7
    idx = range(size)
    frame = [(1, F(i-2, 29), F(3-i, 31), 1+F((i-2)*(3-i), 29*31)) for i in idx]
    bp = [inv(frame[(i+1) % size]) for i in idx]
    u = [(F(i-3), F((i-3)**2-4)) for i in idx]
    x = [matrix(inv(q), v) for q, v in zip(frame, u)]
    mu = (F(2, 3), F(-4, 7))
    for S in ([F(0)]*size, [F(i*i-7, 11) for i in idx]):
        direct_test(frame, bp, S, omit_mean)
        b = [sub(sub((x[i][0]+S[i]*x[i][1], x[i][1]), x[(i+1) % size]),
                 matrix(bp[i], mu)) for i in idx]
        z = [matrix(bi, mu) for bi in bp]
        v2 = solve_zero_mean([b[i][1]+z[i][1] for i in idx])
        v2 = [t+mean([p[1] for p in x]) for t in v2]
        v1 = solve_zero_mean([b[i][0]+z[i][0]-S[i]*v2[i] for i in idx])
        v1 = [t+mean([p[0] for p in x]) for t in v1]
        require(list(zip(v1, v2)) == x, "cyclic reconstruction")
        norm = [matrix(frame[i], (v1[i], v2[i])) for i in idx]
        require(all(mean(col) == 0 for col in zip(*norm)), "normalization")
        sign = -1 if wrong_sign else 1
        for j in range(2):
            residual = [z[i][j]+sign*b[i][j]-(0 if j else S[i]*v2[i])
                        for i in idx]
            require(mean(residual) == 0, "translation sign")
    print("PASS full rank, triangular reconstruction and means on two exact cyclic models")


def test_frame():
    # Check (7) algebra before taking norms.
    count = 0
    for u, v, shear in product(range(-3, 4), repeat=3):
        a, c, b = 1+F(u, 10), F(v, 13), F(shear, 3)
        entry = (1+b*c)/a
        inv((a, b, c, entry))
        require(entry-1 == (b*c-(a-1))/a, "frame remainder")
        count += 1
    print("PASS", count, "determinant-one frame identities")


if __name__ == "__main__":
    margins()
    inverse_bound(4, -3, True)
    inverse_bound(3, -2, False)
    print("PASS inverse derivative recurrences for all orders")
    test_frame()
    cyclic_test()
    negative("inverse recurrence", lambda: inverse_bound(3, -2, True))
    negative("parameter determinant", lambda: margins(parameter_width=1000))
    negative("unit determinant", lambda: inv((1, 2, 3, 8)))
    negative("missing normalization", lambda: cyclic_test(omit_mean=True))
    negative("translation sign", lambda: cyclic_test(True))
    print("Scope: algebra and exponent checks only. Expert proof review required.")
