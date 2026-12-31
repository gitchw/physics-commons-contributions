"""Conservative data-only diameter bounds for five observed widths.

Examples and conventions in README.md. Uses exact rational inputs and outward
bounds for positive radicals. Feasibility of a fit is a separate question.
"""
from fractions import Fraction as F
from math import isqrt
import argparse

GRID = 10**30


def roots(x):
    x = F(x)
    n = isqrt((x.numerator*GRID**2)//x.denominator)
    low = F(n, GRID)
    return low, low if low*low == x else F(n+1, GRID)


def image_budget(h, inst, kappa, nu, alpha, arc):
    h, inst, kappa, nu, alpha, arc = map(F, (h, inst, kappa, nu, alpha, arc))
    if not (0 < kappa <= 1 and 0 <= nu < alpha < F(1, 2)
            and 0 < arc <= 1 and kappa*arc > alpha+nu and min(h, inst) >= 0):
        raise ValueError("invalid coverage, trim or noise parameters")
    # pi < 22/7. Error bounds are deliberately rounded up.
    return 2*h+inst, F(81, 64)*(F(22, 7)*arc)**2


def bounds(widths, r0, r1=0):
    widths = list(map(F, widths))
    r0, r1 = F(r0), F(r1)
    mean = sum(widths)/5
    if len(widths) != 5 or mean <= 0 or r0 < 0 or not 0 <= r1 < 1:
        raise ValueError("require five widths, positive mean, r0 >= 0 and 0 <= r1 < 1")
    s0, s1 = roots(sum((x/mean-1)**2 for x in widths)/5)
    a, b = roots(3)
    y = roots(2)[1]
    rho = 2*(r0+r1*mean)/(a*mean*(1-r1))
    eps = 2*rho
    p = 4*a*max(F(0), s0-rho)
    top = min(F(1), 36*y*(s1+rho))
    if p > top or top == 0 or p >= 1:
        return None  # incompatible with (7) and p in (0,1)
    k = 7/(13122*y)
    dd, angle = F(1), F(1)
    j = roots(eps/k)[1]
    if p:
        w = eps/(k*p*(1+p/24))
        j = min(j, w)
        dd, angle = min(dd, w/p), min(angle, 333*eps/p)
    j = min(j, top*dd)
    # exp(9/4)-1 < 9, as also verified by the series check below.
    z = min(2*top, 666*eps+F(5, 2)*j,
            18*(2*y+b)*eps+(y+F(1, 4))*min(dd, 9*j))
    return {"p_lower": p, "p_upper": top, "rho": rho, "d_gap": dd,
            "C_Z_gap": 37*eps, "Z_gap": z, "sin_angle_gap": angle,
            "spin_squared_gap": min(F(1), dd+z)}


def display(d):
    if d is None:
        print("incompatible with necessary bounds")
        return
    for key, val in d.items():
        u = val*10**15
        n = u.numerator//u.denominator if key == "p_lower" else -(-u.numerator//u.denominator)
        print(f"{key} {n//10**15}.{n%10**15:015d}")


def check_sample(sample):
    # Equatorial p=3/4, horizontal, ideal mean 100. The normalized profile w
    # solves (4w^3-3w)^2=1-t on [sqrt(3)/2,1]. Enclose with rational bisection.
    lo, hi = roots(5)
    data = [(F(3, 4), F(3, 4)),
            (3*(3+lo)/32, 3*(3+hi)/32),
            (3*(3-hi)/32, 3*(3-lo)/32)]
    def bracket(t):
        a, b = F(87, 100), F(1)
        def poly(w):
            return (4*w**3-3*w)**2 - 1+t
        if not poly(a) < 0 < poly(b):
            raise ArithmeticError("bad profile bracket")
        for _ in range(70):
            mid = (a+b)/2
            if poly(mid) > 0:
                b = mid
            else:
                a = mid
        return a, b
    ws = [(bracket(h)[0], bracket(l)[1]) for l, h in data]
    ws += ws[1:][::-1]
    a, b = (sum(x)/5 for x in zip(*ws))
    for val, (l, h) in zip(sample, ws, strict=True):
        if not val-F("5e-10") <= 100*l/b <= 100*h/a <= val+F("5e-10"):
            raise ArithmeticError("infeasible sample")
    print("Synthetic equatorial widths enclosed within 5e-10 of the input.")


def test():
    t = total = F(1)
    for i in range(1, 13):
        t *= F(9, 4*i)
        total += t
    if total + t*F(9, 52)/(1-F(9, 52)) >= 10:
        raise ArithmeticError("exponential upper bound")
    sample = list(map(F, ("96.577647566", "99.354184431", "102.356991786",
                          "102.356991786", "99.354184431")))
    check_sample(sample)
    x = bounds(sample, "1e-6")
    if x != bounds([7*z for z in sample], "7e-6"):
        raise ArithmeticError("gain dependence")
    if x is None or not 0 < x["d_gap"] < 1 or not 0 < x["sin_angle_gap"] < 1:
        raise ArithmeticError("uninformative demo")
    pole = bounds([1]*5, "1e-6")
    if pole["p_lower"] or pole["sin_angle_gap"] != 1 or pole["d_gap"] != 1:
        raise ArithmeticError("false pole claim")
    if bounds([1]*5, 0) is not None or bounds([1, 1, 1, 1, 10], 0) is not None:
        raise ArithmeticError("incompatible data")
    for fn, args in [(bounds, ([0]*5, 0)), (bounds, ([1]*4, 0)),
                     (bounds, (sample, -1)), (bounds, (sample, 0, 1)),
                     (image_budget, (0, 0, 1, 0, "0.01", "0.01")),
                     (image_budget, (0, 0, 1, "0.01", "0.01", "0.05"))]:
        try:
            fn(*args)
        except ValueError:
            continue
        raise ArithmeticError("accepted invalid budget")
    print("Gain, pole and incompatibility tests passed. Six invalid inputs rejected.")
    print("Synthetic widths with absolute RMS budget 1e-6")
    display(x)
    print("Same widths with conditional image budget from README.md")
    display(bounds(sample, *image_budget("1e-7", "1e-7", "0.5", "1e-6", "2e-6", "1e-5")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*")
    parser.add_argument("--noise", nargs=2, metavar=("R0", "R1"))
    parser.add_argument("--image", nargs=6, metavar=("H", "INST", "KAPPA", "NU", "ALPHA", "ARC"))
    args = parser.parse_args()
    if not args.widths and not args.noise and not args.image:
        test()
    elif len(args.widths) == 5 and bool(args.noise) != bool(args.image):
        try:
            display(bounds(args.widths, *(args.noise or image_budget(*args.image))))
        except (ValueError, ZeroDivisionError) as exc:
            parser.error(str(exc))
    else:
        parser.error("give five widths and either --noise or --image")
