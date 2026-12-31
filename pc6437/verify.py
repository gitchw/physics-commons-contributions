"""Exact supporting tests for PC-6437. No analytical theorem is machine-verified."""
from fractions import Fraction as Q
from itertools import product


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rejects(test, label):
    try:
        test()
    except ArithmeticError:
        print("REJECTED as intended | " + label)
        return
    raise RuntimeError("negative control accepted: " + label)


axes = range(3)
eye = tuple(tuple(int(i == j) for j in axes) for i in axes)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i-2]*y[i-1] - x[i-1]*y[i-2] for i in axes)


def det(rows):
    return dot(rows[0], cross(rows[1], rows[2]))


def cof(rows):
    return tuple(cross(rows[i-2], rows[i-1]) for i in axes)


def transpose(rows):
    return tuple(zip(*rows))


def moments(multiplier, dipole_derivative):
    # Green flux on r=1 divided by pi. Six axes integrate degree <=2 exactly.
    # Tests 1,x,y,z against each of the four tail basis functions.
    for j in range(4):
        for k in range(4):
            total = 0
            for sign, e in product((-1, 1), eye):
                n = (1,) + tuple(sign*x for x in e)
                w = n[k]
                wr = (-1 if k == 0 else dipole_derivative)*w
                total += n[j]*wr - (j != 0)*n[j]*w
            require(multiplier*Q(4, 6)*total == 32*(j == k), "flux")


def trace_inverse(c):
    for terms in product(range(-1, 2), repeat=6):
        a, b, d, x, y, z = terms
        S = ((a, x, y), (x, b, z), (y, z, d))
        k = [[S[i][j]-c*(a+b+d)*eye[i][j] for j in axes] for i in axes]
        tr = sum(k[i][i] for i in axes)
        require(all(k[i][j]-eye[i][j]*tr == S[i][j]
                    for i in axes for j in axes), "trace reversal")


def piola(transposed=False):
    # Jacobian of (xy+z^2, yz+2x^2, zx+3y^2).
    def P(x, y, z):
        d = ((y, x, 2*z), (4*x, z, y), (z, 6*y, x))
        p = cof(d)
        require(all(dot(d[i], p[j]) == det(d)*eye[i][j]
                    for i in axes for j in axes), "cofactor contraction")
        return transpose(p) if transposed else p

    for x in product(range(-1, 2), repeat=3):
        for i in axes:
            # Exact centered differences for quadratic entries.
            div = sum(sign*P(*(x[k]+sign*eye[j][k] for k in axes))[i][j]
                      for j in axes for sign in (-1, 1))
            require(div == 0, "row divergence")


def quat(x, y):
    c = cross(x[1:], y[1:])
    return (x[0]*y[0]-dot(x[1:], y[1:]),) + tuple(
        x[0]*y[i+1]+y[0]*x[i+1]+c[i] for i in axes)


def frame(conjugate=True):
    for q in product(range(-2, 3), repeat=4):
        bar = (q[0], -q[1], -q[2], -q[3]) if conjugate else q
        cols = [quat(quat(bar, (0,)+v), q) for v in eye]
        require(all(w[0] == 0 for w in cols), "imaginary part")
        M = [w[1:] for w in cols]
        r2 = dot(q, q)
        require(det(M) == r2**3, "orientation and scale")
        require(all(dot(M[i], M[j]) == eye[i][j]*r2**2
                    for i in axes for j in axes), "orthogonality")


def powers(first, second):
    # Coefficients represented by exponents of a,b. s/D has powers (4,-3).
    for a, b in [(Q(1, 4), Q(3)), (Q(1, 2), Q(1)), (Q(1), Q(4))]:
        s = a**4/b**3
        eta2 = a**3*s/b**2
        require(b**3*eta2**3/a**6 == (a/b)**3*s**3, "threshold (16)")
        require(eta2*b**5/a**7 == 1, "second term (11)")
        require(s*b**3/a**4 == 1, "first term (11)")
    for logs in product((-1, 1), repeat=3):
        for subset in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2)):
            require(sum(logs[i] for i in subset)-Q(sum(logs), 2) <= Q(3, 2),
                    "form comparison")
    require(first == 1+7+3 and second == 1+12+5, "mass powers")
    require(second-14 == first-7, "threshold in (4)")


if __name__ == "__main__":
    moments(-8, -2)
    trace_inverse(Q(1, 2))
    piola()
    frame()
    powers(11, 18)
    print("PASS | 16 affine flux entries, 729 trace inversions")
    print("PASS | polynomial Piola identity on 27 points, 625 quaternion samples")
    print("PASS | scaling in (11), (16), (18)-(20) and final mass bound")
    rejects(lambda: moments(8, -2), "wrong scalar curvature sign")
    rejects(lambda: moments(-8, -1), "incorrect dipole radial derivative")
    rejects(lambda: trace_inverse(Q(1, 3)), "incorrect trace coefficient")
    rejects(lambda: piola(True), "transposed cofactor in row divergence")
    rejects(lambda: frame(False), "omitted quaternion conjugation")
    rejects(lambda: powers(10, 18), "missing metric distance factor")
    print("PASS | 6 negative controls, supporting algebra only")
