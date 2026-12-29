"""Independent arithmetic checks and deliberately failing certificates."""

from fractions import Fraction as F
from pathlib import Path
import runpy

vfy = runpy.run_path(str(Path(__file__).with_name("verify.py")))
require, S, I = (vfy[n] for n in ("require", "S", "I"))


def rejected(label, fn, phrase):
    try:
        fn()
    except ValueError as exc:
        require(phrase in str(exc), "unexpected reason for rejection")
        print("Rejected:", label)
    else:
        raise RuntimeError("false pass: " + label)


def product(a, b):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(4)]


def series(v):
    # Solve y=v+v^3/3 around a rational base v. Compute the power series
    # of G=3v(v^2+2)/[(v^2+1)(v^2+3)] through degree three in delta y.
    u = [v, F(0), F(0), F(0)]
    for j in range(1, 4):
        u[j] = ((1 if j == 1 else 0)-product(product(u, u), u)[j]/3)/(1+v*v)
    w = product(u, u)

    def shift(c):
        return [w[0]+c]+w[1:]

    a = product(u, shift(2))
    b = product(shift(1), shift(3))
    G = []
    for j in range(4):
        G.append((3*a[j]-sum(b[i]*G[j-i] for i in range(1, j+1)))/b[0])
    # In units 1, pi and pi^2, respectively.
    return G[1]/2, 2*G[2], 12*G[3]


def check_formula():
    pi = vfy["PI"]
    for x in [F(0), F(1, 9), F(1, 3), F(1), F(2), F(5), F(12), F(18)]:
        y = x+x**3/3
        lo = int(10**6*y*S//(2*pi.hi))
        hi = int(-((-10**6*y*S)//(2*pi.lo)))
        box = vfy["kernel"](lo, hi)
        for k, (computed, coefficient) in enumerate(zip(box, series(x))):
            a = coefficient*F(pi.lo, S)**k*S
            b = coefficient*F(pi.hi, S)**k*S
            require(computed.lo <= min(a,b) and computed.hi >= max(a,b),
                    "independent series mismatch")
    print("Independent inverse-cubic Taylor checks: PASS (8 sites)")


def main():
    check_formula()
    old, new = vfy["ROWS"][-2:]
    stage = vfy["stage"]
    rejected("reversed interval", lambda: I(2, 1), "reversed")
    rejected("division through zero", lambda: I(S)/I(-1, 1), "denominator")
    rejected("negative abscissa", lambda: vfy["root"](-1), "negative")
    rejected("overstated first cap .390",
             lambda: stage(old, (390,)+new[1:]), "nonpositive cut margin")
    rejected("only three inward labels",
             lambda: stage(old, new, length=3), "nonpositive cut margin")
    rejected("unsupported edge lower bound .293",
             lambda: vfy["edge"](293), "edge surplus")
    rejected("false force ceiling .01634 at the peak",
             lambda: vfy["cover"](777,779,
                lambda x,y,k,g,h: 100000*g.hi < 1634*S, "peak"), "unresolved")
    print("Negative tests: PASS (7 expected rejections)")


if __name__ == "__main__":
    main()
