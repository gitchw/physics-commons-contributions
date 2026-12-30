"""Exact sanity checks accompanying the analytic proof. Standard library only."""

from fractions import Fraction as F
from math import isqrt


def require(condition, message):
    if not condition:
        raise ValueError(message)


def square_root_bounds(x, scale=10**14):
    floor = isqrt(x.numerator * scale**2 // x.denominator)
    return F(floor, scale), F(floor + 1, scale)


def exp_negative(x):
    # Reciprocal of the positive series. Bound the tail by a geometric series.
    require(0 <= x <= 6, "outside Taylor range")
    term = total = F(1)
    for k in range(1, 61):
        term *= x / k
        total += term
    tail = term * x / 61 / (1 - x / 62)
    return 1 / (total + tail), 1 / total


def constants():
    # log(2) = 2 atanh(1/3), with a geometric tail majorant.
    x = F(1, 3)
    ll = sum(2 * x**k / k for k in range(1, 42, 2))
    lu = ll + 2 * x**43 / (43 * (1 - x*x))
    sl, su = square_root_bounds(F(2))
    low = 16 * ((1-lu)/2 * exp_negative(F(5))[0]
                + (ll-F(1, 2)) * exp_negative(3 + 2*su)[0])
    high = 16 * ((1-ll)/2 * exp_negative(F(5))[1]
                 + (lu-F(1, 2)) * exp_negative(3 + 2*sl)[1])
    old_upper = 2 * (1-ll) * exp_negative(F(6))[1]
    require(low > old_upper, "lower bound did not improve")
    a = square_root_bounds(low)[0]
    b = square_root_bounds(high)[1]
    print("c_* in [%s, %s]" % (a, b))
    # Put t = pi*c in (4). The two terms are 4t and 2/t for (6).
    # At the minimum, t^2 = 1/2, and the two squared terms equal 8.
    t2 = F(1, 2)
    require(16*t2 == 4/t2 == 8, "imbalance")
    require(4*8 == 32 < 8*3**2, "comparison using pi > 3")
    print("squared leading constant = 32 < 8*pi^2")


def check_grid(n, positions, ratios):
    # Positions are in units of L. Ratios encode squared unnormalized
    # weights. Take positive square roots and divide by their sum.
    require(len(positions) == len(ratios) == n and n > 1, "bad length")
    require(len(set(positions)) == n, "collision")
    for j, (x, r) in enumerate(zip(positions, ratios), 1):
        require(x == F(2*j-1, n) - 1, "bad position")
        require(r > 0 and r == 1-x*x, "bad weight")
    require(ratios == ratios[::-1], "broken symmetry")


def check_flux(positive, negative, claimed_loss):
    require(positive and min(positive) >= 1, "no valid minimum")
    require(all(b > 0 for b in negative), "nonpositive flux")
    p = len(positive)
    total = sum(positive) + sum(negative)
    loss = total - 1 - int(total >= 2)
    require(loss == claimed_loss, "incorrect loss")
    w = int(p == 1 and total >= 2)
    require(loss == total-p + max(0, p-2) - w, "equation (7)")
    # Evaluate the image-plane kernel from the recovered squared shear.
    trunc = F(0)
    for flux in positive:
        u2 = 1 - 1/flux
        trunc += flux * max(0, 2*u2-1)
    for flux in negative:
        u2 = 1 + 1/flux
        trunc += flux * max(0, 2-u2)
    require(trunc <= loss, "two-parity loss bound")


def reject(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise AssertionError("changed input passed")


def main():
    constants()
    for n in [2, 3, 17, 64]:
        grid = [F(2*i+1-n, n) for i in range(n)]
        weights = [F((2*i+1)*(2*n-2*i-1), n*n) for i in range(n)]
        check_grid(n, grid, weights)
    print("4 exact midpoint grids passed")
    cases = [
        ([1], [F(1, 5)], F(1, 5)),
        ([F(5, 4)], [F(1, 4)]*3, 0),
        ([1], [F(6, 5)], F(1, 5)),
        ([F(9, 4)], [F(3, 2)], F(7, 4)),
        ([1, 1], [F(1, 20)], F(1, 20)),
        ([1, F(5, 4), F(5, 2)], [F(1, 4)], 3),
    ]
    for pos, neg, loss in cases:
        check_flux(list(map(F, pos)), neg, loss)
    print("6 synthetic flux budgets passed, including equality at two")
    reject(check_grid, n, [grid[1]] + grid[1:], weights)
    reject(check_grid, n, grid, [0] + weights[1:])
    reject(check_grid, n, grid, weights[:-1] + [F(1)])
    reject(check_flux, [F(5, 4)], [F(1, 4)]*3, 1)
    reject(check_flux, [], [F(2)], 0)
    print("5 changed inputs rejected")
    print("Arithmetic checks only. The asymptotic argument is in proof.md.")


if __name__ == "__main__":
    main()
