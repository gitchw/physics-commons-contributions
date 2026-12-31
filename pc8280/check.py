"""Rational checks for PC-8280. Only the Python standard library is used."""

from fractions import Fraction as F
from math import factorial


def require(ok, what):
    if not ok:
        raise ValueError(what)


def trig(x, odd):
    """Taylor polynomial through degree 30 and Lagrange error."""
    z = sum((-1) ** ((n - odd) // 2) * x**n / factorial(n)
            for n in range(odd, 31, 2))
    err = abs(x)**31 / factorial(31)
    return z - err, z + err


def contact(left, right, b_lo, b_hi):
    require(2 < left < right < F("2.1"), "outside the second quadrant bracket")
    sl, sh = trig(left, 1)
    cl, ch = trig(left, 0)
    tl, th = trig(right, 1)
    dl, dh = trig(right, 0)
    require((left**2 - 2)*sl + 2*left*cl > 0, "left derivative")
    require((right**2 - 2)*th + 2*right*dh < 0, "right derivative")
    # sin and cos decrease in this interval.
    lo, hi = 2*tl/right - ch, 2*sh/left - dl
    require(1 < lo < hi, "maximum lower bound")
    # M=(A+1/A)/2 is decreasing here.
    al, ah = F("0.4546700"), F("0.4546701")
    require((ah + 1/ah)/2 < lo and hi < (al + 1/al)/2, "amplitude")
    require((al + 1)**2 > 2 and ah < F(1, 2), "amplitude ordering")
    # B*^2=M^2/(M^2-1), decreasing in M.
    require(1 < b_lo < b_hi and
            b_lo**2 < hi**2/(hi**2-1) and lo**2/(lo**2-1) < b_hi**2,
            "speed constant")
    require((b_lo-F("0.1"))**2 > 2, "separation from onset")


def algebra():
    # Independent cross-check of the axial formula using HW (43).
    # After clearing (1-A^2)(1-t)^3 with t signed on the two axes,
    # both sides are polynomials of degrees <=1 in a=A^2 and <=3 in t.
    for a in (F(1, 16), F(1, 5)):
        for t in map(F, ("-0.4", "-0.2", "0.1", "0.3")):
            p = (1 - 3*a)/(1-a)
            j = (1+t)**2/(1-t)**2
            lhs = p + 4*t*j/(1-t) - 8*((1-2*a)*t*t+a*t)/((1-a)*(1-t)**3)
            rhs = (p + 4*t*t/(1-t*t))*j
            require(lhs == rhs, "axial identity")
    # d'=1-8r/(1+r)^2, d''=-16r(1-r)/(1+r)^3.
    # At onset r=3-2 sqrt(2), equivalently r^2=6r-1.
    # The following pairs are coefficients in Q[r]/(r^2-6r+1).
    def mul(x, y):
        a, b = x
        c, d = y
        return a*c-b*d, a*d+b*c+6*b*d

    require(mul((1, 1), (1, 1)) == (0, 8), "stationarity")
    require(mul((1, -1), (1, -1)) == (0, 4), "curvature ratio")
    # Thus d''=-sqrt(2). Write coefficients of 1/sqrt(2).
    # The slope is -nu/sqrt(2) and d_b=-2.
    tilt, curvature, sensitivity = F(1), F(2), F(2)
    require(tilt/curvature == F(1, 2), "height shift")
    require(tilt**2/(2*curvature*sensitivity) == F(1, 8), "event shift")


# Bounds transcribed from CH v2 Tables 1 and 6. Columns give endpoints
# in nu, O, C, height, gap, J, d_O and d_C. No CAP is rerun here.
rows = [
    ("0", "1/25", "4/25", "1/5", ".7477993", ".7420161", ".001884480", "-.08159830", "-.1037026"),
    ("1/25", "1/10", "3/20", "19/100", ".7649126", ".6663537", ".01463292", "-.03261724", "-.03704970"),
    ("1/10", "13/100", "27/200", "17/100", ".7576854", ".8625498", ".01339284", "-.05690727", "-.04548190"),
    ("13/100", "3/20", "117/1000", "3/20", ".7491746", ".9245775", ".009148053", "-.05501418", "-.06472554"),
    ("3/20", "1/6", "1/10", "13/100", ".7294130", ".9357503", ".002611889", "-.03295062", "-.05979240"),
]


def margins(table):
    end = F(0)
    for row in table:
        l, r, o, c, height, gap, jac, do, dc = map(F, row)
        require(l == end and l < r, "parameter coverage")
        require(F(1, 10) <= o < c <= F(1, 5), "witness order")
        require(height >= F(".7294130") and gap >= F(".6663537")
                and jac >= F(".001884480") and do < 0 and dc < 0, "surface margins")
        end = r
    require(end == F(1, 6), "missing edge")
    # Geometric majorant on the exponential tail starting at n=21.
    upper = sum(F(4**n, factorial(n)) for n in range(21))
    upper += F(4**21, factorial(21))/(1-F(4, 22))
    T = F(".965")
    require((upper-1)/(upper+1) < T, "tanh bound")
    require(T*T + 4*T*end < (F("2.22")-T)**2, "flat mass bound")
    require(F(".22") < F(".23") < F(".72")**2/2, "negative bed datum bound")


def reject(func, args, expected):
    try:
        func(*args)
    except ValueError as exc:
        require(str(exc) == expected, "wrong rejection")
        print("PASS negative test:", expected)
    else:
        raise RuntimeError("missed negative test: " + expected)


def main():
    l, r = F("2.0815759778180"), F("2.0815759778182")
    a, b = F("1.5211932"), F("1.5211933")
    contact(l, r, a, b)
    print("PASS 2.0815759778180 < y_* < 2.0815759778182")
    print("PASS 0.4546700 < A_* < 0.4546701 and sqrt(2)-1 < A_* < 1/2")
    print("PASS 1.5211932 < B_* < 1.5211933 and B_* - sqrt(2) > 0.1")
    algebra()
    print("PASS axial polynomial identity and local saddle coefficients")
    margins(rows)
    print("PASS CH table implications, flux and bed-sign margins")
    reject(contact, (l, F("2.08157597781805"), a, b), "right derivative")
    reject(contact, (l, r, a, F("1.52119321")), "speed constant")
    reject(margins, (rows[:-1],), "missing edge")
    corrupt = [list(row) for row in rows]
    corrupt[0][2], corrupt[0][3] = corrupt[0][3], corrupt[0][2]
    reject(margins, (corrupt,), "witness order")
    corrupt = [list(row) for row in rows]
    corrupt[-1][-1] = "0"
    reject(margins, (corrupt,), "surface margins")
    print("Arithmetic only. No official checker or PDE continuation run.")


if __name__ == "__main__":
    main()
