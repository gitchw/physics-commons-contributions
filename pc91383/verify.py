"""Exact, standard-library check of the optional finite comparisons in proof.md."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt

# Signed tenths, h in thousandths and X in hundredths of a radian.
# For j = -3 the last endpoint 4.19 is supplemented by X < 4*pi/3.
ROWS = [
    (-5, 499, 507, 390, 393),
    (-3, 542, 547, 416, 419),
    (-2, 570, 576, 429, 432),
    (-1, 605, 612, 442, 445),
    (0, 649, 656, 455, 458),
    (1, 703, 711, 468, 471),
    (2, 772, 780, 481, 484),
    (3, 862, 872, 494, 498),
    (5, 1155, 1164, 523, 527),
]
N = 1024
SCALE = 10**9


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rectangles(square, a, b):
    """Enclose the integral of a decreasing nonnegative square root."""
    step = (b - a) / N
    down = 0
    up = 0
    for i in range(N + 1):
        z = square(a + i * step)
        require(z >= 0, "negative radicand")
        k = isqrt((SCALE**2 * z.numerator) // z.denominator)
        if i:
            down += k
        if i < N:
            up += k + 1
    return down * step / SCALE, up * step / SCALE


def moment(h, t):
    def a2(u):
        z = 1 - u*u
        return 4*z*z / ((1 + z)*(h + z))

    def b2(u):
        z = h*(1 - u*u)
        require(0 <= z < 1, "outside real integration domain")
        return 4*h*z*z / (1 - z*z)

    lo, hi = rectangles(a2, Q(0), Q(1))
    ranges = [(t, Q(1))] if t >= 0 else [(Q(0), Q(1)), (Q(0), -t)]
    for a, b in ranges:
        left, right = rectangles(b2, a, b)
        lo, hi = lo - right, hi - left
    return lo, hi


def cos_sum(x, n):
    return sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(n+1))


def verify_row(row):
    j, hl, hu, xl, xu = row
    t, l, u = Q(j, 10), Q(hl, 1000), Q(hu, 1000)
    left, right = Q(xl, 100), Q(xu, 100)
    require(-1 < t < 1 and 0 < l < u,
            "malformed bracket")
    require(u * (1 - max(t, 0)**2) < 1, "invalid h bound")
    require(moment(l, t)[0] > 0, "wrong lower h")
    require(moment(u, t)[1] < 0, "wrong upper h")
    require(Q(22, 7) < left < right < 2*Q(314, 100), "angle outside interval")
    # -cos(x/2) is increasing. Partial sums ending at j=9,10 bound cos.
    require(-cos_sum(left/2, 9) < l*(1-t*t), "wrong lower X")
    require(-cos_sum(right/2, 10) > u*(1-t*t), "wrong upper X")
    if j == -3:
        require(u*(1-t*t) < Q(1, 2), "failed 4*pi/3 test")
    return left, right


def angle_bracket():
    # Optional independent verification of the bracket from Miura, Lemma 3.10.
    def coefficient(j):
        return Q(2*j+1, 2*j-1) * Q(comb(2*j, j), 4**j)**2

    def trunc(m):
        return 1 - sum(coefficient(j)*m**j for j in range(1, 9))

    m = Q(3, 4)
    require(trunc(m) - coefficient(8)*m**9/(1-m) > Q(16, 100), "m lower")
    require(trunc(Q(17, 20)) < -Q(2, 100), "m upper")


def main():
    angle_bracket()
    print("PASS free-angle bracket (optional series check)")
    L, U = {}, {}
    for row in ROWS:
        j = row[0]
        L[j], U[j] = verify_row(row)
        print("PASS t=%+d/10   %s < X < %s" % (j, L[j], U[j]))
    pi_lower = Q(314, 100)
    triple = 3*(U[0]+U[-1]+U[-2]-4*pi_lower)/10
    mixed = sum(2*pi_lower-2*U[j]+L[-j] for j in (1, 2, 3))/10
    pos = sum(L[5]-U[j] for j in (1, 2, 3))/10
    neg = sum(L[-j]-U[-5] for j in (1, 2, 3))/10
    require(triple < mixed and triple < 3*min(pos, neg), "overlapping bounds")
    print("PASS triple upper", triple, "mixed lower", mixed)
    print("PASS single-arc excess lower at t=+1/2:", pos, "at t=-1/2:", neg)
    for bad, expected in [
        ((0, 660, 670, 455, 458), "wrong lower h"),
        ((0, 649, 656, 455, 456), "wrong upper X"),
        ((5, 1155, 1400, 523, 527), "invalid h bound"),
    ]:
        try:
            verify_row(bad)
        except ValueError as exc:
            require(str(exc) == expected, "unexpected rejection")
            print("PASS rejected:", exc)
        else:
            raise ValueError("accepted a corrupt row")
    print("All finite comparisons verified.")


if __name__ == "__main__":
    main()
