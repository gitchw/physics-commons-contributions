import math
from fractions import Fraction

sqrt3 = math.sqrt(3)
A = [[Fraction(5,4), -3*sqrt3/8],
     [-sqrt3/2, Fraction(5,4)]]
M = [[A[0][0]*A[0][0] + A[0][1]*A[1][0],
      A[0][0]*A[0][1] + A[0][1]*A[1][1]],
     [A[1][0]*A[0][0] + A[1][1]*A[1][0],
      A[1][0]*A[0][1] + A[1][1]*A[1][1]]]
assert abs(M[0][0] - Fraction(17,8)) < 1e-12
assert abs(M[1][1] - Fraction(17,8)) < 1e-12
assert abs(M[0][1] + 15*sqrt3/16) < 1e-12
assert abs(M[1][0] + 5*sqrt3/4) < 1e-12
trace = M[0][0] + M[1][1]
det = M[0][0]*M[1][1] - M[0][1]*M[1][0]
assert abs(trace - Fraction(17,4)) < 1e-12
assert abs(det - 1) < 1e-12
assert abs((4*4 - trace*4 + 1)) < 1e-12
L = 3*sqrt3/2
rate = 2*math.log(4)/(3*sqrt3)
assert abs(rate - 0.533584948379086) < 1e-12
print("period-2 endpoints s=+/-1/2")
print("one-flight length =", repr(L))
print("DT^2 trace =", trace, "determinant =", det)
print("multipliers = 4, 1/4")
print("physical-time limsup bound =", format(rate, ".15f"))


