"""Exact checks of finite estimates in proof.md. No simulation or proof checker."""
from fractions import Fraction as Q


def require(condition, label):
    if not condition:
        raise ValueError(label)


def reject(label, test, *args):
    try:
        test(*args)
    except ValueError as exc:
        if str(exc) != label:
            raise
        print("REJECTED as expected -", label)
        return
    raise RuntimeError("negative test passed unexpectedly: " + label)


def centers(first, zero):
    # Common nonzero factor N3 / (sqrt(2) N2) removed.
    require(first != zero, "coincident scaled centers")
    return abs(first - zero)


def annulus_exponents(a, order):
    # r_* = d^a. Powers of h and its inverse are subpower in d.
    # The entries must tend to zero as d tends to zero.
    twist = 1 + a
    margins = {
        "polar displacement": 1 - a,
        "scaled interpolation derivative": a + Q(2, 3) - 1,
        "accumulated angular Taylor error": 2 - twist,
        "accumulated radial remainder": a * order - 1 - twist,
        "accumulated angular remainder": a * (order - 1) - twist,
    }
    for name, exponent in margins.items():
        require(exponent > 0, name)
    return margins


def determinant(x, y):
    return x[0] * y[1] - y[0] * x[1]


def translation_rank(first, second):
    value = determinant(first, second)
    require(value != 0, "translations of rank less than two")
    return value


def cone(error, mesh):
    # Lambda is the large root of s^2 - 7s + 1.
    f = lambda s: s * s - 7 * s + 1
    require(f(6) < 0 < f(7), "spectral bracket")
    m = Q(1, 4)
    offset = error + mesh
    trim = Q(5, 4)
    require(6 - error > 5, "insufficient horizontal expansion")
    require(m / 6 + error < 5 * m, "cone escape")
    require(7 * max(offset, m) < 10, "insufficient translation range")
    require(trim - offset > 1, "missing side crossing")
    require(trim + offset < 2, "domain overrun")
    require(m * trim + offset < Q(1, 2), "large transverse height")


def resolution(a, b):
    require(a > b > 0, "insufficient angular grid")
    require(1 - 2 * a > b, "rotation error too large")


def main():
    distance = centers(Q(5, 8), Q(1, 24))
    require(distance == Q(7, 12), "center separation")
    print("PASS - scaled center separation after common factor =", distance)
    # First-harmonic derivative versus the product of (48) and linear twist.
    require(2 * Q(3, 4) == 4 * Q(3, 8), "kick coefficient")
    require(Q(9, 2) - 3 == Q(3, 2), "kick scale")
    # Powers of T in h*s^4 and (h*s^2)^(3/2), with s proportional to T^-2.
    require(3 + 2 * 4 > (3 + 2 * 2) * Q(3, 2), "small twist error")
    print("PASS - coefficient magnitude, kick power and small twist inequality")
    for name, exponent in annulus_exponents(Q(1, 2), 8).items():
        print("PASS -", name, "has positive d-exponent", exponent)
    matrix = ((2, 1), (1, 1))
    squared = tuple(tuple(sum(matrix[i][j] * matrix[j][k] for j in range(2))
                          for k in range(2)) for i in range(2))
    require(squared == ((5, 3), (3, 2)), "square of linear part")
    require(determinant(*squared) == 1 and sum(squared[i][i] for i in range(2)) == 7,
            "characteristic polynomial")
    require(translation_rank((matrix[0][0], matrix[1][0]), (1, 0)) == -1,
            "translation determinant")
    cone(Q(1, 100), Q(1, 100))
    print("PASS - hyperbolic square, translation determinant and crossing margins")
    reject("coincident scaled centers", centers, Q(1), Q(1))
    reject("scaled interpolation derivative", annulus_exponents, Q(1, 3), 8)
    reject("accumulated radial remainder", annulus_exponents, Q(1, 2), 5)
    reject("translations of rank less than two", translation_rank, (2, 0), (1, 0))
    reject("missing side crossing", cone, Q(1, 100), Q(1, 4))
    # A target resolution E^b tolerates a polynomial factor in E^a
    # and angular error E^(1-2a) precisely with both strict margins.
    resolution(Q(1, 5), Q(1, 6))
    print("PASS - rational-grid and accumulated rotation error margins")
    reject("rotation error too large", resolution, Q(1, 2), Q(1, 6))
    print("PASS - finite arithmetic only. Analytic inputs and existence require review.")


if __name__ == "__main__":
    main()
