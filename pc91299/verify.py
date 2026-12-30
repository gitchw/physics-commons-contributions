"""Exact checks for the six-ion chain. Uses the Python standard library only."""
from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path
import gzip
import json

EDGES = list(combinations(range(6), 2))
K = F(2, 5)
B_LO = F("3.45314186095736")
B_HI = F("3.45314186095737")
E_HI = F("12.10618016120398")
EPS = F(1, 10**22)
Q = 1 << 44                  # reciprocal-distance denominator
S = 1 << 24                  # axial grid denominator
LOCAL = F(1, 20000)


class Invalid(ValueError):
    pass


def need(test, why):
    if not test:
        raise Invalid(why)


def odd(a, b, c):
    x, y, z = map(F, (a, b, c))
    return [-z, -y, -x, x, y, z]


Q0 = odd(".50205953199171306406840268487", "1.54195932114175694114968352312",
         "2.73107692054806351867778178963")
V0 = odd("-.6405787637255251", ".2953913550063941", "-.0490183113883408")
W0 = odd(".54137354605148", ".98500661946722", ".92483130729717")


def positive(matrix):
    """Integer symmetric elimination, no pivoting. Every pivot must be positive."""
    a = [row[:] for row in matrix]
    previous = 1
    for k in range(len(a)):
        pivot = a[k][k]
        need(pivot > 0, "nonpositive pivot")
        for i in range(k + 1, len(a)):
            for j in range(i, len(a)):
                num = pivot * a[i][j] - a[k][i] * a[k][j]
                a[i][j], rem = divmod(num, previous)
                need(rem == 0, "inexact elimination")
        previous = pivot


def rational_pd(matrix):
    scale = lcm(*(x.denominator for row in matrix for x in row))
    positive([[int(x * scale) for x in row] for row in matrix])


def lap(weights):
    a = [[0] * 6 for _ in range(6)]
    for (i, j), weight in zip(EDGES, weights, strict=True):
        a[i][i] += weight
        a[j][j] += weight
        a[i][j] = a[j][i] = -weight
    return a


def norm2(x):
    return sum(u*u for u in x)


def diffs(x):
    return [x[j] - x[i] for i, j in EDGES]


def anchors(q=Q0, v=V0, w=W0):
    """Return certified intervals for the five actual equilibrium gaps."""
    d = diffs(q)
    need(min(d) > 1 + 2*EPS and max(d) < 6 - 2*EPS, "reference range")
    force = [K*x for x in q]
    for (i, j), z in zip(EDGES, d, strict=True):
        force[i] += 1/z**2
        force[j] -= 1/z**2
    need(norm2(force) < (K*EPS)**2, "axial residual")
    need(K*norm2(q)/2 + sum(1/z for z in d) < E_HI, "energy upper bound")
    lo = [z - 2*EPS for z in d]
    hi = [z + 2*EPS for z in d]
    need(sum(1/z for z in lo) < 9, "edge mass")
    dv = diffs(v)
    need(abs(norm2(v) - 1) < F(1, 10**13), "mode norm")
    need(sum(t*t/z**3 for t, z in zip(dv, hi)) > B_LO*norm2(v), "Rayleigh")
    upper = lap([1/z**3 for z in lo])
    for beta, shift in [(B_HI, 0), (F("2.55"), 1)]:
        rational_pd([[beta*(i == j) - upper[i][j] + shift*v[i]*v[j]
                      for j in range(6)] for i in range(6)])
    # A Rayleigh deficit below 10^-14 and a spectral gap above .9
    # give coordinate errors below 10^-6 after the choice of sign.
    need(B_HI - B_LO <= F(1, 10**14) and B_LO - F("2.55") > F(".9"),
         "eigenpair enclosure")
    dw = diffs(w)
    need(sum(t*t/z**3 for t, z in zip(dw, lo)) < F("1.569")**2, "w norm")
    small = F(2, 10**6)
    magnitudes = [(max(0, abs(t) - small), abs(t) + small) for t in dv]
    need(sum(l**4/z**5 for (l, _), z in zip(magnitudes, hi)) > F("3.91"),
         "soft fourth moment")
    # Residual of ell - Lw, accumulated as signed lower/upper edge loads.
    low = [F(0)]*6
    high = [F(0)]*6
    for (i, j), a, b, (l, h), t in zip(EDGES, lo, hi, magnitudes, dw, strict=True):
        left = l*l/b**4 - max(t/a**3, t/b**3)
        right = h*h/a**4 - min(t/a**3, t/b**3)
        low[i] -= right
        high[i] -= left
        low[j] += left
        high[j] += right
    need(sum(max(x*x, y*y) for x, y in zip(low, high)) < F(".0001")**2,
         "projection residual")
    need((F("1.569") + 6*F(".0001"))**2 < F(".64")*F("3.91"), "projection")
    rho = 3*LOCAL
    need(F("2.45")*rho + 10*rho*rho < F(".001"), "tangent range")
    need(F("1.51")**3*F(".997")**5 > F("1.5")**3, "cube-root remainder")
    need(3 < B_LO < B_HI < F("3.5") and F(".9") - 8*rho > F(".89")
         and 90*F(".89") > 64, "spectral correction")
    need(F("1.49")*F(".36") - F(".5015") - 90*rho
         - F("1.51")*(60*rho+900*rho*rho) > F(".007"), "local margin")
    # Scalar inequalities for the optional uniform modulus in the proof.
    need(F(".007") > F("8e-12")*(10**8+1), "large strain")
    need(F("2.45")/10000 + F(10, 10**8) < F(".00025"), "small strain")
    gain = F(1,90) - F(".0005")
    need(gain - F(".00075")*(1+gain) > F("1.004")**2-1, "pair stretch")
    need(F(".99925") > F(".96")**3 and F(".08")*F(".004")**2 > F("1e-6"),
         "pair remainder")
    bounds = [(q[i+1]-q[i]-2*EPS, q[i+1]-q[i]+2*EPS) for i in range(5)]
    coarse = [1189117599406, 1039899789150, 1004119063983, 1039899789150, 1189117599406]
    for (left, right), center in zip(bounds, coarse, strict=True):
        need(right < 2 and left*10**12 >= center-2 and right*10**12 <= center+2,
             "audit gap bounds")
    return bounds


def check_leaf(mid, radius, coeff):
    """Return the exact lower bound minus E_HI in units of 1 / UNITS."""
    need(type(coeff) is list and len(coeff) == 15 and
         all(type(u) is int and 0 < u <= 2*Q for u in coeff), "tangent format")
    cubes = [u**3 for u in coeff]
    laplacian = lap(cubes)
    positive([[B_LO.numerator*Q**3*(i == j) - B_LO.denominator*laplacian[i][j]
               for j in range(6)] for i in range(6)])
    # Twice the energy lower bound, multiplied by 15 Q^3 S^2.
    total = 45*sum(coeff)*Q**2*S**2
    slope = [0]*5
    for (i, j), cube in zip(EDGES, cubes):
        z = sum(mid[i:j])
        r = sum(radius[i:j])
        weight = Q**3 - 15*cube
        total += weight*z*z + min(0, weight)*r*r
        for k in range(i, j):
            slope[k] += weight*z
    total -= 2*sum(abs(f)*r for f, r in zip(slope, radius))
    margin = total*E_HI.denominator - E_HI.numerator*(30*Q**3*S**2)
    need(margin > 0, "axial lower bound")
    return margin


UNITS = 30*Q**3*S**2*E_HI.denominator


def replay(tree, gaps):
    need(type(tree) is list, "tree type")
    stack = [((2*S,)*5, (2*S,)*5, 0)]
    splits = near = remote = depth = volume = 0
    worst = UNITS*100
    for node in tree:
        need(stack, "trailing nodes")
        mid, rad, level = stack.pop()
        depth = max(depth, level)
        if type(node) is int and node == -1:
            axis = level % 5
            need(rad[axis] > 1 and rad[axis] % 2 == 0, "grid exhaustion")
            r = list(rad)
            r[axis] //= 2
            for sign in (1, -1):
                x = list(mid)
                x[axis] += sign*r[axis]
                stack.append((tuple(x), tuple(r), level+1))
            splits += 1
            continue
        if type(node) is int and node == 0:
            for m, r, (l, h) in zip(mid, rad, gaps, strict=True):
                need(F(m-r, S) >= h-LOCAL and F(m+r, S) <= l+LOCAL, "local inclusion")
            near += 1
        else:
            worst = min(worst, check_leaf(mid, rad, node))
            remote += 1
        volume += (1 << (5*25-level))
    need(not stack, "missing nodes")
    need(volume == 1 << (5*25) and remote + near == splits + 1, "partition")
    need(remote and near, "missing leaf class")
    need(worst*10**12 > 8*UNITS, "uniform margin")
    return splits, near, remote, depth, worst


def main():
    gaps = anchors()
    print("PASS equilibrium, energy upper bound, simple top eigenvalue and gap")
    print("PASS projection, tangent range, spectral correction, local surplus > 0.007 rho^2 for rho > 0")
    tree = json.loads(gzip.decompress(Path(__file__).with_name("tree.json.gz").read_bytes()))
    splits, near, remote, depth, worst = replay(tree, gaps)
    print("PASS exact 5-gap cover, relative volume = 1")
    print(f"nodes {len(tree)}, splits {splits}, local {near}, supported {remote}, max depth {depth}")
    print(f"floor of minimum supported excess over E_HI in units of 1e-15 = {worst*10**15//UNITS}")
    print("PASS uniform modulus constants and N=6 certificate")


if __name__ == "__main__":
    main()
