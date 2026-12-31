"""Finite exact checks accompanying the proof. Run with python -B check.py."""
from fractions import Fraction as F


def require(ok, message):
    if not ok:
        raise ValueError(message)


def reject(label, operation):
    try:
        operation()
    except ValueError as exc:
        require(str(exc) == label, "wrong rejection")
        print("REJECT", label)
        return
    raise RuntimeError("negative control passed: " + label)


def primitive_q(x):
    return (x**3 - x) / 2


def cells(n, c):
    """Exact breakpoints, sign and primitive value at the segment's left."""
    value = F(0)
    for j in range(n):
        left, right = F(j, n), F(j + 1, n)
        mass = c * (primitive_q(right) - primitive_q(left))
        cut = (left + right + mass) / 2
        require(left < cut < right, "invalid cell fraction")
        start = value
        for x, y, sign in [(left, cut, 1), (cut, right, -1)]:
            yield x, y, sign, value
            value += sign * (y - x)
        require(value - start == mass, "wrong cell mass")
    require(value == 0, "nonzero mean")


def bounds(n, c):
    # For an even zonal function with primitive F vanishing at both endpoints,
    # H = integral_0^1 F(z)^2 / (1-z^2) dz. Bound the denominator on each
    # linear segment, treating the removable singularity separately.
    lo = hi = moment = F(0)
    for x, y, sign, fx in cells(n, c):
        fy = fx + sign * (y - x)
        moment += sign * (primitive_q(y) - primitive_q(x))
        area = (y - x) * (fx * fx + fx * fy + fy * fy) / 3
        lo += area / (1 - x * x)
        if y == 1:
            require(fy == 0, "nonzero pole primitive")
            hi += (1 - x)**2 / (2 * (1 + x))
        else:
            hi += area / (1 - y * y)
    require(lo <= hi and hi >= 5 * moment**2 / 6, "energy bounds")
    return lo, hi


def bracket(n, target):
    upper = bounds(n, F(0))[1]
    lower = bounds(n, F(1))[0]
    require(upper < target < lower, "missing energy bracket")
    # Outward rounding to 1/10000 for legibility.
    u, v = -((-10000 * upper) // 1), (10000 * lower) // 1
    require(F(u, 10000) < target < F(v, 10000), "rounded bracket")
    print(f"n={n}  H(0) <= {u}/10000 < {target} < {v}/10000 <= H(1)")


def exponents(m, k, A):
    require(k == 2 * (4 * (m + 1) + 1), "wrong Gram power")
    require(A - F(3 * k, 2) >= 1, "insufficient correction margin")
    gamma = F(1, 4 * m)
    beta = gamma / (2 + 2 * gamma)
    require(beta == F(1, 8 * m + 2), "interpolation power")
    require((2 * A - k) * beta >= 1, "lower endpoint power")
    require(A + 1 == 12 * m + 17, "tail power")


def slack(values, q):
    # Four equally likely rows, two equally likely values in each row.
    row_means = [(x + y) / 2 for x, y in values]
    corrected = [b + h for b, h in zip(row_means, q)]
    require(sum(q) == 0, "mean changed")
    old = [v for pair in values for v in pair]
    for s in set(old + corrected):
        cost = 2 * sum(max(0, v - s) for v in corrected)
        require(cost <= sum(max(0, v - s) for v in old), "convex order failed")


def main():
    for m in range(1, 1001):
        exponents(m, 8 * m + 10, 12 * m + 16)
    print("PASS exponent identities for m=1..1000")
    rows = [(-F(1), F(1))] * 4
    slack(rows, [F(1, 64), -F(1, 64), F(0), F(0)])
    print("PASS piecewise linear convex order control")
    for n in (16, 32, 64, 128):
        bracket(n, F(1, 120))
    reject("wrong Gram power", lambda: exponents(1, 17, 28))
    reject("insufficient correction margin", lambda: exponents(1, 18, 27))
    reject("mean changed", lambda: slack(rows, [1, 0, 0, 0]))
    reject("convex order failed", lambda: slack(rows, [2, -2, 0, 0]))
    reject("missing energy bracket", lambda: bracket(32, F(1, 2)))
    print("PASS finite checks and five negative controls")


if __name__ == "__main__":
    main()
