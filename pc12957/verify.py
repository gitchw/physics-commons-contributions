"""PC-12957. Enclose the three spectral margins using integer arithmetic.

Run with python -B verify.py. No packages or data files are needed.
"""
from fractions import Fraction as F

UNIT = 10**16
B = F(7, 10)
BOXES = 32
TERMS = 512
RADIAL = 48


def round_ratio(num, den, up):
    """Directed rounding of a nonnegative ratio to an integer."""
    if num < 0 or den <= 0:
        raise ValueError("invalid ratio")
    return (num + (den - 1 if up else 0)) // den


def bounds(x, up, terms):
    """One-sided bounds for I_n(B)/x and D_n/(x(1-x)), finite sums."""
    # At zero, use d_m(0) = 1/m. The recurrence has no division by x.
    a, b = x.numerator, x.denominator
    d = [0, UNIT]
    for m in range(1, terms + 8):
        d.append(round_ratio(d[-1] * (m*b + a), (m+1)*b, up))
    c = [UNIT] + [round_ratio(a*v, b, up) for v in d[1:]]
    radial = {}
    for n in (1, 4, 8):
        val = sum(c[l]*d[l+n]*B**(2*l+n) for l in range(RADIAL))
        radial[n] = val / UNIT**2
        if up:
            radial[n] += B**(2*RADIAL+n) / (1-B**2)
    diag = {}
    for n in (4, 8):
        total = 0
        for l in range(terms):
            total += c[l]*sum(round_ratio(d[l+i], l+i+1, up)
                              for i in range(1, n))
        diag[n] = F(total, UNIT**2)
    return radial, diag


def margins(boxes=BOXES, terms=TERMS):
    if boxes < 1 or terms < RADIAL:
        raise ValueError("invalid partition or cutoff")
    for j in range(boxes):
        u, v = F(j, 2*boxes), F(j+1, 2*boxes)
        low, dlow = bounds(u, False, terms)
        high, dhigh = bounds(v, True, terms)
        zlow = (1/B+B*(1-F(4, 5)*v))*low[1]/2
        zhigh = (1/B+B*(1-F(3, 5)*u))*high[1]/2
        coupling = F(4, 5)*low[4]
        yield (coupling + zlow - ((1-u)*dhigh[4] + F(6, terms)),
               coupling + (1-v)*dlow[4] - zhigh,
               (1-v)*dlow[8] - zhigh - high[8])


def require(rows, count):
    if len(rows) != count or any(len(r) != 3 for r in rows):
        raise ValueError("incomplete certificate")
    minima = tuple(map(min, zip(*rows)))
    if any(x <= 0 for x in minima):
        raise ValueError("positive margin not certified")
    return minima


def main():
    rows = list(margins())
    minima = require(rows, BOXES)
    print("PC-12957 | rational bounds on 0 <= alpha/2 <= 1/2")
    print("boxes =", BOXES, "| diagonal terms =", TERMS, "| radial terms =", RADIAL)
    print("lower bounds rounded down in millionths")
    for name, x in zip(("C + Z - D4", "C + D4 - Z", "D8 - Z - I8"), minima):
        print(name, ">=", (x*10**6)//1, "/ 1000000")
    print("PASS: two strict mode-four bounds and the high-mode gap")
    for label, test, count in (
            ("coarse enclosures", list(margins(16, 256)), 16),
            ("missing final interval", rows[:-1], BOXES),
            ("zero first margin", [(F(0), *rows[0][1:])] + rows[1:], BOXES)):
        try:
            require(test, count)
        except ValueError as exc:
            print("PASS: rejected", label, "-", exc)
        else:
            raise RuntimeError("negative control was accepted")
    print("Scope: finite inequalities only. No official checker or PDE verdict.")


if __name__ == "__main__":
    main()
