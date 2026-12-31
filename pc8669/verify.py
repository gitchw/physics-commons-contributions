"""Exact scalar certificates for proof.md, using only the Python standard library."""
from fractions import Fraction as Q
from math import isqrt


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def root(x):
    """Lower and upper rational bounds on the nonnegative square root."""
    x = Q(x)
    scale = 10**12
    n = isqrt(x.numerator * scale**2 // x.denominator)
    lo, hi = Q(n, scale), Q(n + 1, scale)
    require(lo**2 <= x < hi**2, "root enclosure")
    return lo, hi


def atan_bounds(n):
    # The alternating series through term 11 is a lower bound.
    lower = sum(Q((-1)**k, (2*k + 1)*n**(2*k + 1)) for k in range(12))
    return lower, lower + Q(1, 25*n**25)


a, b = atan_bounds(5)
c, d = atan_bounds(239)
# Machin's identity: pi = 16 atan(1/5) - 4 atan(1/239).
pl, pu = 16*a - 4*d, 16*b - 4*c
require(Q(314159, 100000) < pl < pu < Q(314160, 100000), "pi")
print("PASS  Machin bounds and rational square-root enclosures")

r2, R2 = root(2)
r3, R3 = root(3)
r53, R53 = root(Q(5, 3))
alpha, beta = Q(7, 40), Q(9, 10)

# First band. Separate lower bounds for the two terms of the tangent.
p = Q(159, 125)
rl, ru = root(p*p - 1)
for end in (1, 2):
    # d(p) + (end-p)d'(p) = end*pi/4 - sqrt(p^2-1)/p
    #                         - (end-p)/(p^2 sqrt(p^2-1)).
    lower = end*pl/4 - ru/p - (end-p)/(p*p*(rl if end >= p else ru))
    require(lower > Q(19, 50), "first-band tangent")
require(Q(19, 50) > Q(1, 2) - alpha/R2, "first-band comparison")
print("PASS  first-band lower tangent at 159/125 and both endpoints")

# Two last trapezoids. Enclose F and F' at the tangency point.
s = Q(3, 10)
x, X = root(s)
y, Y = root(s + 1)
z, Z = root(s + 2)
h = Q(5, 6) + 2*s/3
flo, fhi = x+y-h*Z, X+Y-h*z
dlo = 1/(2*X)+1/(2*Y)-2*Z/3-h/(2*z)
dhi = 1/(2*x)+1/(2*y)-2*z/3-h/(2*Z)
for end in (0, Q(3, 4)):
    tangent_hi = fhi + (end-s)*(dhi if end >= s else dlo)
    require(0 < tangent_hi and R2*tangent_hi < alpha, "two trapezoids")
print("PASS  square-root error upper tangent at 3/10 and both endpoints")

require(pu/2 < Q(5, 2)-beta, "unselected gaps")
require(2+pu/2-r3 < Q(5, 2)-beta/r2, "padded n=2")
require(1/(8*r2)+2*R2/3+beta < 3*r53/2, "all n>=3")
print("PASS  unselected gaps, padded n=2, uniform n>=3 comparison")

require(beta/5-alpha == Q(1, 200), "strict margin")
require(Q(1, 5) == 6*Q(1, 30), "comparison of sufficient widths")
# The ellipse projections are [2^-j, (6/5) 2^-j], j >= 1.
ratio = Q(1, 2)
require(Q(6, 5)*ratio < 1, "separated projections")
require(Q(1, 5)*ratio/(1-ratio) == Q(1, 5), "infinite width sum")
print("PASS  endpoint margin 1/200 and geometric example at width 1/5")

# Negative controls. These test the certificate, not failure of Polya.
require(r2*flo > Q(17, 100), "false upper bound escaped")
require(1/(8*R2)+2*r2/3+Q(91, 100) > 3*R53/2,
        "overstrong uniform comparison escaped")
require(Q(5, 2)*Q(201, 1000) > Q(1, 2), "overwidth escaped")
print("REJECT  17/100 two-trapezoid bound already fails at s=3/10")
print("REJECT  91/100 fails the uniform n>=3 sufficient comparison")
print("REJECT  201/1000 exceeds the width test even at limiting coefficients")
print("Scope: scalar certificate only. The operator argument needs review.")
