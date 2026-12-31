"""Rational enclosures for all numerical constants in check.cpp."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import re


def atan_inv(m):
    s = sum(F((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(44))
    return s, s + F(1, 89*m**89)


a, b = atan_inv(5)
c, d = atan_inv(239)
lo, hi = 16*a - 4*d, 16*b - 4*c
# Keep rational denominators small before taking powers.
scale = 10**43
lo, hi = F(int(lo*scale), scale), F(int(hi*scale)+1, scale)
if not 3 < lo < hi < F(22, 7):
    raise ValueError("pi")


def sin_lower(x):
    return sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(20))


def near(l, h, approx):
    if not approx-F(1, 10**15) < l <= h < approx+F(1, 10**15):
        raise ValueError("constant too far away")


source = Path(__file__).with_name("check.cpp").read_text(encoding="utf8")
for n in (5, 7, 9):
    block = source.split("BODIES=="+str(n)+"\n")[1].split("#")[0]
    fields = re.search(r"S=(.*?),fstart=(.*?);\nconstexpr double ds\[\]=\{(.*?)\};", block)
    s, f, *ds = map(lambda x: F(float(x)), [fields[1], fields[2], *fields[3].split(",")])
    if len(ds) != (n+1)//2 or ds[0]:
        raise ValueError("sine table")
    lows, highs = [], []
    for j, value in enumerate(ds[1:], 1):
        x, y = j*lo/n, j*hi/n
        l = 2*sin_lower(x)
        h = 2*(sin_lower(y)+y**41/factorial(41))
        near(l, h, value)
        if max(abs(value-l), abs(value-h)) >= F(4, 10**16)*l:
            raise ValueError('relative link bound')
        lows.append(l)
        highs.append(h)
    sl, sh = sum(1/t for t in highs), sum(1/t for t in lows)
    near(sl, sh, s)
    eps = F(1, 10**15)
    if not 1 < f < 2 or not (f-eps)**2 < 4-sum(highs)/sl <= 4-sum(lows)/sh < (f+eps)**2:
        raise ValueError("initial frequency")
    print(f"n={n}: sine table, S, fstart within 1e-15 of exact values")
