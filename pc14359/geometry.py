"""Exact directional tests on widened intervals from Lilloy, #15294."""
from fractions import Fraction as F
import hashlib
from pathlib import Path
import re

# Table tab_twist.tex, commit 819e316eec7e7185aafad97afed57c4b257641a6.
# Decimal strings retain the printed precision. "<" means a magnitude bound.
TABLE = {
    1: "0.04047966 3.502161 -18.76217 0.11413 3.2450 7535.1 -55423",
    5: "-21.81510 -40.78858 -4.969260 6535.4 62886 -402.14 456.25",
    6: "-69.61767 -290.9220 5.749607 -50734 -1.2037e6 709270 -20908",
    7: "-31.165 <2e-3 -0.778 <4e6 <5e6 <5e6 <4e6",
    4: "21.22283 -106.7520 773.6475 14419 -2110 2.4121e6 -4.3299e6",
    20: "-691.5719 733.2023 587.0735 5.7177e6 1.9955e8 2.5390e8 1.9928e7",
    22: "-1177.311 197.9105 17.69385 -5.0680e7 -2.6143e7 -8.5130e6 48500",
    46: "-24.00478 472.1986 103.9104 1926.7 1.3133e7 2.6384e7 3.3049e6",
    45: "-42.14536 -315.1585 -365.6359 20897 1.4871e6 -2.2322e6 -3.4559e6",
}


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def audit_table(path):
    data = Path(path).read_bytes()
    require(hashlib.sha256(data).hexdigest() == "37db69e2ef68d59ac6bee3498b9fa3ce981fc991fbb075045e5a4268d4dc8280", "wrong source")
    rows = []
    for line in data.decode().splitlines():
        if " & " not in line or "mathcal" in line:
            continue
        values = []
        for part in line.split(" & ")[1:]:
            part = part.split("$")[1].replace(r"|\cdot|", "")
            values.append(re.sub(r"\\cdot10\^\{(-?\d+)\}", r"e\1", part))
        rows.append(" ".join(values))
    require(rows == list(TABLE.values()), "transcription")
    print("Pinned full-period twist table: all 63 entries matched.")


def interval(s):
    if s.startswith("<"):
        a = 2*F(s[1:])
        return -a, a
    x = F(s)
    t, _, p = s.partition("e")
    # A trailing integer zero may be padding, not a significant digit.
    unit = F(10)**(int(p or 0)-len(t.partition(".")[2]))
    if "." not in t:
        unit *= 10**(len(t)-len(t.rstrip("0")))
    return x-3*unit, x+3*unit


def mul(a,b):
    values = [x*y for x in a for y in b]
    return min(values),max(values)


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def horner(coeffs,t):
    v = coeffs[-1]
    for x in reversed(coeffs[:-1]):
        v = add(mul(v,t),x)
    return v


def away(v,m):
    return v[0]>m or v[1]<-m


def certify(row):
    a,b,c,*tail = [interval(s) for s in row.split()]
    require(len(tail)==4, "shape")
    determinant = add(mul((4,4),mul(a,c)),mul((-1,-1),mul(b,b)))
    require(away(determinant,1),"singular Hessian")
    require(max(abs(v) for col in [a,b,c] for v in col)<2000, "Hessian entries")
    require(max(abs(v) for col in tail for v in col)<10**9, "cubic entries")
    q = [a,b,c]
    count = 0
    for reverse in [False,True]:
        if reverse:
            q.reverse()
            tail.reverse()
        stack = [(F(-1),F(1),0)]
        while stack:
            lo,hi,depth = stack.pop()
            if any(away(horner(poly,(lo,hi)),F(1,10**6)) for poly in [q,tail]):
                count += 1
                continue
            require(depth<40,"direction not separated")
            mid = (lo+hi)/2
            stack.extend([(lo,mid,depth+1),(mid,hi,depth+1)])
    return ("+" if determinant[0]>0 else "-"),count


def scales(D,a,definite=False):
    g = 2*a+F(1,10)
    b = 3*a-2+F(1,5)
    u = D-1-b
    barrier = 2+b if definite else 4+2*b
    margins = [g-2*a, g-a-2, 2+b-a-g, u-2*a-g, u-barrier]
    require(min(margins)>=F(1,10), "power margin")
    return str(min(margins))


def geometry():
    for item,row in TABLE.items():
        sign,n = certify(row)
        print(f"Item {item:2}: det {sign}, |det|>1, projective cover {n} intervals.")
    for D,a in [(18,2),(64,7),(50000,5500)]:
        print(f"D={D}, a={a}, smallest exponent slack {scales(D,a)}.")

    require(50000*(2000000+5)+10**7<2*10**11, "global envelope")
    require(44850*11+64*37+100<2000000 and 50000*37+100<2000000, "domains")
    require(10**27*64**2*10**6 < 10**37, "one flow at 8 rho-prime")
    require(10**27*32**2*10**6 < 10**37, "summed displacement constant")
    require(4*10**11+200<10**14//20, "cube diameter versus excursion")
    require(6*2*6000<10**7 and F(1,12*10**6)>F(1,10**8), "twist scaling")
    require(F(1,864*10**8)>F(1,10**12), "finite difference margin")
    require(16*64*10000<10**8, "local estimates")
    print("Normalization domains, envelope, directional and onset margins passed.")
    require(10**14//10>4*10**11+200, "small radius")
    for invalid in [lambda:certify("1.0000 2.0000 1.0000 2 3 4 5"),
                    lambda:certify("1.0000 0.0000 -1.0000 1.0000 0.0000 0.0000 -1.0000"),
                    lambda:scales(64,8),lambda:scales(64,10,True)]:
        try:
            invalid()
        except ArithmeticError:
            continue
        raise ArithmeticError("missed negative control")
    print("Rejected singular Hessian, common null ray and two oversized local cutoffs.")


if __name__=="__main__":
    geometry()
