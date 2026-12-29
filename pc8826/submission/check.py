from fractions import Fraction
import math

class Q3:
    """Exact a+b*sqrt(3), with rational a,b."""
    def __init__(self, a=0, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)
    def __add__(self, o):
        o = as_q3(o); return Q3(self.a+o.a, self.b+o.b)
    __radd__ = __add__
    def __neg__(self): return Q3(-self.a, -self.b)
    def __sub__(self, o): return self + (-as_q3(o))
    def __rsub__(self, o): return as_q3(o) - self
    def __mul__(self, o):
        o = as_q3(o)
        return Q3(self.a*o.a + 3*self.b*o.b,
                  self.a*o.b + self.b*o.a)
    __rmul__ = __mul__
    def inv(self):
        d = self.a*self.a - 3*self.b*self.b
        assert d
        return Q3(self.a/d, -self.b/d)
    def __truediv__(self, o): return self * as_q3(o).inv()
    def __eq__(self, o):
        o = as_q3(o); return self.a == o.a and self.b == o.b
    def __repr__(self):
        return f"Q3({self.a}, {self.b})"

def as_q3(x):
    return x if isinstance(x, Q3) else Q3(x)

def matmul(A, B):
    return [[sum((A[i][k]*B[k][j] for k in range(len(B))), Q3())
             for j in range(len(B[0]))] for i in range(len(A))]

sqrt3 = Q3(0, 1)
L = Q3(0, Fraction(3, 2))
period = 2*L
assert period == Q3(0, 3)

q_plus = (Q3(Fraction(3, 4)), Q3(0, Fraction(3, 4)))
q_minus = (Q3(Fraction(3, 4)), Q3(0, Fraction(-3, 4)))
dx, dy = q_plus[0]-q_minus[0], q_plus[1]-q_minus[1]
assert dx*dx + dy*dy == L*L == Q3(Fraction(27, 4))

r = Q3(Fraction(3, 2))
rp = Q3(0, Fraction(-1, 2))
rpp = Q3(Fraction(-1, 2))
num = r*r + 2*rp*rp - r*rpp
den_sq = r*r + rp*rp
kappa = Q3(0, Fraction(1, 2))
assert num*num == kappa*kappa*den_sq*den_sq*den_sq
assert num.a > 0

L12 = L.inv()
L11 = L12 - kappa
Atilde = [
    [-L11/L12, -Q3(1)/L12],
    [L12 - L11*L11/L12, -L11/L12],
]
expected_tilde = [
    [Q3(Fraction(5, 4)), Q3(0, Fraction(-3, 2))],
    [Q3(0, Fraction(-1, 8)), Q3(Fraction(5, 4))],
]
assert Atilde == expected_tilde

A = [
    [Atilde[0][0], Atilde[0][1]/4],
    [Atilde[1][0]*4, Atilde[1][1]],
]
expected_A = [
    [Q3(Fraction(5, 4)), Q3(0, Fraction(-3, 8))],
    [Q3(0, Fraction(-1, 2)), Q3(Fraction(5, 4))],
]
assert A == expected_A
M = matmul(A, A)
assert M == [
    [Q3(Fraction(17, 8)), Q3(0, Fraction(-15, 16))],
    [Q3(0, Fraction(-5, 4)), Q3(Fraction(17, 8))],
]
trace = M[0][0] + M[1][1]
det = M[0][0]*M[1][1] - M[0][1]*M[1][0]
assert trace == Q3(Fraction(17, 4))
assert det == Q3(1)
assert (Q3(4)*Q3(4) - trace*Q3(4) + Q3(1)) == Q3(0)

period_float = 3*math.sqrt(3)
rate = math.log(4)/period_float
assert abs(rate*period_float - math.log(4)) < 1e-15
old_rate = 2*rate
assert abs(old_rate*period_float - 2*math.log(4)) < 1e-15
assert abs(old_rate-rate) > 0.2
print("exact field: Q(sqrt(3))")
print("endpoints: s=+/-1/2, p=0")
print("one-flight length: 3*sqrt(3)/2")
print("two-flight return time: 3*sqrt(3)")
print("normalized one-step matrix: [[5/4,-3*sqrt(3)/8],[-sqrt(3)/2,5/4]]")
print("return trace=17/4, determinant=1, multipliers=4 and 1/4")
print("corrected bound:", format(rate, ".15f"))
print("negative test: old factor-two value gives", format(old_rate, ".15f"))
