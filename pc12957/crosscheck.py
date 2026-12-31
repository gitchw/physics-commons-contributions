"""Independent check of (2) by the Gauss product, using Fraction throughout."""
from fractions import Fraction as Q
from math import prod

b = Q(7, 10)
boxes = 48
limit = 40
scale = 10**9


def power(j):
    # Enclose b^(j/(2*boxes)) by exact integer comparisons.
    y = (10**(18*boxes) * 7**j) // (10**j)
    lo, hi = 0, scale+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**(2*boxes) <= y:
            lo = mid
        else:
            hi = mid
    return Q(lo, scale), Q(hi, scale)


def radial(t, n):
    # Hypergeometric sum, with the initial x factored out.
    term = b**n*prod(1+t/i for i in range(1, n))/n
    total = 0
    for l in range(24):
        total += term
        term *= b*b*(t+l)*(t+n+l)/((1+l)*(1+n+l))
    return total, total+term/(1-b*b)


def diag(t, n):
    # D_n/t = (1-t)/(2-t) times the product and a sum of positive terms.
    v = prod(1+t*t/(i*(i-2*t)) for i in range(2, limit+1))
    v *= sum(prod((i+t)/(i+2-t) for i in range(1, j))
             for j in range(1, n))
    return v, v/(1-t*t/limit)


def box(j):
    a, z = Q(j, 2*boxes), Q(j+1, 2*boxes)
    s, h = power(j+1)[0], power(j)[1]
    lower = (1/b+b*s*s)*radial(a, 1)[0]/2
    upper = (1/b+b*h*h)*radial(z, 1)[1]/2
    c = s*radial(a, 4)[0]
    return (c+lower-(1-a)/(2-a)*diag(z, 4)[1],
            c+(1-z)/(2-z)*diag(a, 4)[0]-upper,
            (1-z)/(2-z)*diag(a, 8)[0]-upper-radial(z, 8)[1])


ms = tuple(map(min, zip(*(box(j) for j in range(boxes)))))
if min(ms) <= 0:
    raise ValueError("not certified")
print("Gauss product cross-check, lower bounds in millionths:",
      [x*10**6//1 for x in ms])
