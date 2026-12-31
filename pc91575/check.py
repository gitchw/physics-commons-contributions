"""Local cross-checks for PC-91575. Standard library only. No files written."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import comb, gamma, log, pi, prod, sqrt


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def corner(alpha, beta):
    if not (0 < alpha < 2 and alpha != 1 and beta > 0):
        raise ValueError("admissible corner and temperature required")
    b = Q(beta) / 2
    h = lambda x: (x - 1) ** 2 / x
    return h(Q(alpha)) / 12 + (b - 1) ** 2 * h(2 - Q(alpha)) / (4 * b)


def jack_factor(n, rows, a):
    if len(rows) > n:
        return Q(0)
    return prod((n + 1 - i + a * (j - 1)) / (n - i + a * j)
                for i, width in enumerate(rows, 1) for j in range(1, width + 1))


def check_jack():
    # Coefficient of r^2 for f(z) = z + r/z and n = 2.
    # Two independent routes, a circular Beta integral and degree-two Jacks.
    for beta in (Q(1, 2), Q(1), Q(2), Q(3), Q(4), Q(9)):
        b = beta / 2
        a = 1 / b
        cos1 = -b / (b + 1)
        cos2 = 1 - (2 * b + 1) / ((b + 1) * (b + 2))
        direct = cos2 + 2 * b * cos1 + b * b
        p2 = 2 * a * a / (a + 1)
        p11 = a * (a + 1) / 2
        via_jack = (p2 / 4 * jack_factor(2, [2], a)
                    + (1 / (a + 1) - b)**2 * p11 * jack_factor(2, [1, 1], a))
        require(direct == via_jack, "ellipse degree-two discrepancy")
        # For a single particle the length coefficient is always 1/4.
        require(p2 / 4 * jack_factor(1, [2], a) == Q(1, 4), "length")
        require(jack_factor(1, [1, 1], a) == 0, "length cutoff")
    print("PASS  exact length and two-particle Jack comparison at six couplings")


def side_integral(p, q):
    # Independent direct expansion, used only for small indices.
    return sum(Q(2 * comb(p, j) * comb(q, k) * (-1)**(k + (j+k)//2), j+k+1)
               for j in range(p + 1) for k in range(q + 1) if (j + k) % 2 == 0)


def square(nmax, prec):
    """Leading Gram determinants for a sharp square, blocked by C4 symmetry."""
    with localcontext() as ctx:
        ctx.prec = prec
        # J[p,q] = integral_{-1}^1 (1+i*x)^p (1-i*x)^q dx.
        # The integration by parts recurrence uses exact integer endpoint data.
        re, im = 1, 1
        blocks = [[] for _ in range(4)]
        for p in range(nmax):
            x, y = re, im
            j = D(0)
            row = []
            for q in range(p + 1):
                j = (2 * y + 2 * q * j) / (p + q + 1)
                if p < 9:
                    require(abs(Q(j) - side_integral(p, q)) < Q(1, 10**30),
                            "moment recursion")
                if (p - q) % 4 == 0:
                    row.append(j)
                x, y = x + y, y - x
            blocks[p % 4].append(row)
            re, im = re - im, re + im
        # Unpivoted LDL^t on positive definite real blocks.
        pivots = [None] * nmax
        for residue, mat in enumerate(blocks):
            for i, row in enumerate(mat):
                for j in range(i + 1):
                    val = row[j] - sum(row[k] * mat[j][k] * mat[k][k] for k in range(j))
                    if j < i:
                        row[j] = val / mat[j][j]
                    else:
                        require(val > 0, "nonpositive Gram pivot")
                        row[i] = val
                        pivots[4*i + residue] = val
        # Half-side from the exterior derivative sqrt(1-z^-4).
        half_side = sqrt(2*pi) * gamma(.75) / (4 * gamma(1.25))
        result = {}
        det = D(1)
        for n, pivot in enumerate(pivots, 1):
            det *= pivot
            if n & (n - 1) == 0:
                result[n] = float(det.ln()) + n * log(2/pi) + n*n * log(half_side)
        return result


def main():
    print("PC-91575 local checks only, no official verdict")
    check_jack()
    require(4 * corner(Q(1, 2), 2) == Q(1, 6), "square coefficient")
    require(4 * corner(Q(1, 2), 1) == Q(1, 4), "temperature correction")
    require(4 * corner(Q(1, 2), 4) == Q(1, 4), "dual coefficient")
    require(4 * corner(Q(3, 2), 2) != Q(1, 6), "angle swap undetected")
    require(jack_factor(16, [1]*16, Q(1, 2)) > 1, "false all-beta contraction")
    for angle, beta in [(0, 2), (1, 2), (2, 2), (Q(1, 2), 0)]:
        try:
            corner(angle, beta)
        except ValueError:
            continue
        raise ArithmeticError("bad input accepted")
    print("PASS  coefficients and negative cases for angle swap, invalid inputs and contraction")
    first = square(128, 150)
    second = square(128, 220)
    require(max(abs(first[n] - second[n]) for n in first) < 1e-9, "precision drift")
    print("PASS  side moments vs binomial integration and two Gram precisions")
    print("n    log ratio      doubling slope    residual at 1/6")
    for n in (8, 16, 32, 64, 128):
        slope = (second[n] - second[n//2]) / log(2)
        residual = second[n] - log(n)/6
        print(f"{n:3d}  {second[n]:.8f}     {slope:.8f}        {residual:.8f}")
    slope = (second[128] - second[64]) / log(2)
    require(abs(slope - 1/6) < .01, "finite-size square sanity check")
    bad = slope - (128**2 - 64**2) * second[1] / log(2)
    # This mutation changes the half-side to give perimeter 2*pi.
    require(abs(bad - 1/6) > 1, "perimeter normalization went undetected")
    print("PASS  sharp square sanity check and rejection of perimeter normalization")
    print("Finite checks do not certify the asymptotic estimates.")


if __name__ == "__main__":
    main()
