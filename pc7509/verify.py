from fractions import Fraction

M = (
    (1, 1, 0, 0),
    (0, 1, 1, 1),
    (0, 0, 1, 1),
    (1, 1, 0, 1),
)

def matmul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)) for i in range(4))

M2 = matmul(M, M)
assert M2 == (
    (1, 2, 1, 1),
    (1, 2, 2, 3),
    (1, 1, 1, 2),
    (2, 3, 1, 2),
)
assert all(x > 0 for row in M2 for x in row)
assert not all(x > 0 for row in M for x in row)

def epsilon(R):
    if R < 0:
        raise ValueError('R must be nonnegative')
    return Fraction(1, 304 * (R + 1) * (2 ** R))

assert epsilon(0) == Fraction(1, 304)
assert epsilon(1) == Fraction(1, 1216)
assert epsilon(5) == Fraction(1, 58368)
print('M^2 =', M2)
print('primitive_matrix_square = PASS')
print('negative_test_M_not_positive = PASS')
print('epsilon_formula_tests = PASS')
print('all_checks = PASS')
