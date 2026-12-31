"""Finite checks for PC-10301. Use python -B -I -S verify.py."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial


def check(ok):
    if not ok:
        raise ValueError("failed identity")


def reject(test):
    try:
        test()
    except ValueError:
        return
    raise ValueError("negative control passed")


def add(*vs):
    return tuple(map(sum, zip(*vs)))


def scale(k, v):
    return tuple(k*x for x in v)


# Pad Laurent products by their displayed powers of t. Work in s=t^2.
J = 15
size = J + 4


def mul(*vs):
    a = vs[0]
    for b in vs[1:]:
        a = tuple(sum(a[i]*b[j-i] for i in range(j+1)) for j in range(size))
    return a


B = [F(1)]
for j in range(1, size):
    B.append(F((-1)**j, factorial(2*j)) -
             sum(B[i]*F((-1)**(j-i), factorial(2*(j-i)+1)) for i in range(j)))


@lru_cache(None)
def y(n):
    return tuple(F(n)**(2*i-1)*v for i, v in enumerate(B))  # t cot(nt)


@lru_cache(None)
def d(n):
    return add(B, scale(-n, y(n)))  # t d_n


def quadratic(n):
    return mul(d(n), d(n))[2:J+2]


@lru_cache(None)
def z(n):
    return mul(d(n), y(n))


def cubic(triple):
    check(sum(triple) == 0)
    terms = []
    for a, b, c in permutations(triple):  # keep all six, even for a=b
        terms += [scale(F(-1, 6), mul(B, d(a), d(b), d(c))[3:]),
                  scale(F(-1, 2), mul(d(a), d(b))[2:]),
                  scale(c, mul(B, d(a), z(b))[3:]),
                  scale(F(c*c, 2), mul(z(a), z(b))[3:])]
    return add(*terms)[:J]


def poly(j):
    # Coefficient of t^(2j) in d_n^2, variable x=n^2, ascending.
    p = [F(0)]*(j+2)
    for k in range(1, j+1):
        b = B[k]*B[j+1-k]
        p[0] += b
        p[k] -= b
        p[j+1-k] -= b
        p[j+1] += b
    return p


def val(p, x):
    return sum(a*x**i for i, a in enumerate(p))


def quotient(p, x):
    check(val(p, x) == 0)
    out = [p[-1]]
    for a in p[-2:0:-1]:
        out.append(a+x*out[-1])
    return out[::-1]


def eliminate(rows, n):
    mat = [list(map(F, row)) for row in rows]
    check(len(mat) == n and all(len(row) >= n for row in mat))
    det = F(1)
    for j in range(n):
        u = next((i for i in range(j, n) if mat[i][j]), None)
        check(u is not None)
        if u != j:
            mat[u], mat[j] = mat[j], mat[u]
            det *= -1
        a = mat[j][j]
        det *= a
        mat[j] = scale(1/a, mat[j])
        for i in range(n):
            if i != j:
                mat[i] = add(mat[i], scale(-mat[i][j], mat[j]))
    return det, mat


def positive(w):
    p = [F(0)]*(J+2)
    for i, t in enumerate(w, 1):
        for j, c in enumerate(poly(i)):
            p[j] += t*c
    for n in [1, 1, *modes]:
        p = quotient(p, n*n)
    check(len(p) == 8)
    shifted = [sum(a*comb(j, k)*81**(j-k) for j, a in enumerate(p) if j >= k)
               for k in range(8)]
    check(all(a > 0 for a in shifted))
    return [int(x/shifted[-1]) for x in shifted]


def relation(rows, weights):
    check(len(rows) == len(weights))
    check(not any(add(*(scale(a, b) for a, b in zip(weights, rows)))))


modes = list(range(2, 9))
triples = [(a, b, -a-b) for a in modes for b in modes if a <= b and a+b <= 8]
Q = [quadratic(n) for n in modes]
T = [cubic(v) for v in triples]
all_rows = Q + T
check(all(len(v) == J for v in all_rows))
check(Q[0][:3] == (1, F(2, 3), F(17, 45)))
check(T[0][:3] == (25, F(179, 3), F(1105, 9)))
for n in [*modes, 9, 19]:
    check(tuple(val(poly(j), n*n) for j in range(1, J+1)) == quadratic(n))
print("Q and T series through t^30: OK")
print("det(first seven quadratic columns) =", eliminate(Q, 7)[0])
rel1 = [39, 16, 0, 0, -7, 0, 0, -3, 0, 3, 0, 0, 0, 0, 0, 0]
rel2 = [-1344, 224, 24, -120, -80, 0, 120, 48, 21, 0, 0, -48, 0, 0, 9, 0]
relation(all_rows, rel1)
relation(all_rows, rel2)
basis = Q + [t for i, t in enumerate(T) if i not in (2, 7)]
det, reduced = eliminate(basis, 14)
w = [-row[-1] for row in reduced] + [F(1)]
check(all(sum(x*y for x, y in zip(row, w)) == 0 for row in all_rows))
print("two dependencies, rank 14, first minor sign =", 1 if det > 0 else -1)
print("positive shifted coefficients, floors after monic normalization =", positive(w))

phase = [[v.count(n)-v.count(-n) for n in modes] for v in triples]
minors = [int(eliminate([row[:i]+row[i+1:] for row in phase[:6]], 6)[0])
          for i in range(7)]
check(minors == [2, -3, 4, -5, 6, -7, 8])
relation(phase, [1, -1, 0, -1, 0, 0, 1, 0, 0])
relation(phase, [0, 1, 0, 0, -1, -1, 0, 1, 0])
relation(phase, [1, 0, -1, 0, -1, 0, 0, 0, 1])
print("phase relations and signed deletion minors =", minors)

# The eight pairwise directions have five distinct Gram entries, indexed
# by circular distance. Test all parity-preserving permutations.
def distance(i, j):
    return min((i-j) % 8, (j-i) % 8)


def preserves(p):
    return all(distance(p[i], p[j]) == distance(i, j)
               for i in range(8) for j in range(i))


valid = set()
for a, b in product(permutations(range(0, 8, 2)), permutations(range(1, 8, 2))):
    perm = sum(zip(a, b), ())
    if preserves(perm):
        valid.add(perm)
check(valid == {tuple((u+s*i) % 8 for i in range(8))
                for u in range(0, 8, 2) for s in (-1, 1)})
print("Gram-preserving parity permutations =", len(valid), "of 576")

reject(lambda: cubic((2, 3, -4)))
reject(lambda: eliminate(basis[:-1]+[basis[0]], 14))
reject(lambda: relation(all_rows, rel2[:-2]+[-9, 0]))
reject(lambda: positive(scale(-1, w)))
reject(lambda: check(preserves((2, 1, 0, 3, 4, 5, 6, 7))))
print("algebraic negative controls rejected: 5 of 5")

# An explicit leading block. Evaluate integer identities in Z[omega],
# omega^4 = -1, at a modular root. Nonzero images prove inequality.
mod, omega = 1000000009, 827747651
check(pow(omega, 4, mod) == mod-1)
raw = [(1, 2), (1, 3), (3, 5), (2, 5), (7, 11), (3, 7), (1, 0)]


def o(k):
    return pow(omega, k % 8, mod)


def v(n):
    a, b = raw[abs(n)-2]
    return (a + (b if n > 0 else -b)*o(2)) % mod


def tri(t, s=1):
    a, b, c = t
    return v(s*a)*v(s*b)*v(s*c) % mod


def nonreal(terms):
    x = y = 1
    for j, s in terms:
        x = x*tri(triples[j-1], s) % mod
        y = y*tri(triples[j-1], -s) % mod
    return x != y


check(all(nonreal([(j, 1)]) for j in (1, 2, 4, 5, 6, 7, 8, 9)))
check(nonreal([(5, 1), (2, -1)]))
for a, b, c in product((1, -1), repeat=3):
    if (a, b, c) != (1, 1, 1):
        check(nonreal([(2, a), (4, b), (7, -c), (1, -1)]))


def fourier_power(y):
    return (sum(x*o(j) for j, x in enumerate(y)) *
            sum(x*o(-j) for j, x in enumerate(y))) % mod


samples = [sum(v(2*n)*o(n*j) for n in (-3, -2, -1, 1, 2, 3)) % mod
           for j in range(8)]
check(len(set(samples)) == 8)
for a, b in product(permutations(range(0, 8, 2)), permutations(range(1, 8, 2))):
    perm = sum(zip(a, b), ())
    y = [samples[i] for i in perm]
    check((fourier_power(y) == fourier_power(samples)) == (perm in valid))
print("explicit block: phase exclusions and all 568 forbidden permutations separated")

# Equation (4), before passing to the two curvature integrals.
# With theta=u(x), v=u'=A R^(-1/3), dx=dtheta/v, the v'' term
# produces -2 R v (v')^2 after cancellation. Units are A^4/1920.
midpoint = F(1, 8) / 24
gap = 3 * F(1, 24) / 24
check(midpoint == gap == F(1, 192))
lift_term = -2 * gap * 1920 * F(1, 3)**2
curvature_term = F(4, 3)
check(lift_term == F(-20, 9) and lift_term + curvature_term == F(-8, 9))
# Direct chain rule before integration by parts gives the same lift term.
# v''=A^3*(5(R')^2 R^(-3)/9 - R'' R^(-2)/3).
direct = 1920 * (midpoint * F(-1, 3) + gap * (F(5, 9) - curvature_term / 3))
check(direct == lift_term)
print("fifth-order derivative terms:", lift_term, "+", curvature_term, "=", direct + curvature_term)

# Periodic test v=1+a*cos(2x), R(u)=v^(-3). R' denotes dR/dtheta.
# In x, R' v' v^3 + R v^2 v'' = -3 (v')^2/v^2 + v''/v.
# Extract the a^4 coefficient. At a^2 an extra factor of v is invisible.
cos4 = F(comb(4, 2), 2**4)
sin2_cos2 = F(1, 2) - cos4
raw_fourth = -3 * 4 * 3 * sin2_cos2 + 4 * cos4


def integrated_fourth(power):
    # -2 R v^power (v')^2 = -8 a^2 sin^2(2x) v^(power-3).
    k = power - 3
    return -8 * F(k*(k-1), 2) * sin2_cos2


check(raw_fourth == integrated_fourth(1) == -3)
check(integrated_fourth(2) == -1)
reject(lambda: check(raw_fourth == integrated_fourth(2)))
print("periodic lift: raw and corrected a^4 coefficients = -3, extra factor rejected (-1), total negative controls 6 of 6")

# Independent check from the first two curvature integrals, equation (4).
# W1=(1-A^3)/6, W2=7/360-A^3/36+A^4 <R^(-1/3)+...>/120.
for n, row in zip(modes, Q):
    rr = 2*(1-n*n)**2
    check(row[0] == rr*F(1, 18))
    check(row[1] == rr*(F(1, 108)+F(8*n*n-2, 1080)))
for triad, row in zip(triples, T):
    a, b, c = triad
    rr = 6*(1-a*a)*(1-b*b)*(1-c*c)
    slope = F(a*a+b*b+c*c, 6)
    check(row[0] == -rr*F(5, 162))
    check(row[1] == rr*(-F(5, 972)+(F(6, 81)-F(56, 27)*slope)/120))
print("independent curvature-integral comparison for W1 and W2: 16 rows agree")
