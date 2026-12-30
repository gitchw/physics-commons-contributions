"""Finite consistency checks for sections 2 and 4. Python >= 3.9, no dependencies."""
from fractions import Fraction as F
from itertools import product
from math import prod


def require(ok, message):
    if not ok:
        raise ValueError(message)


def ratio(n, sigma, j, x):
    r = F(0)
    for i in range(1, j):
        r = F(x) / (2 * (n + sigma * i) - r)
    return r


def rank(a):
    a = [list(map(F, row)) for row in a]
    row = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(row, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[row], a[pivot] = a[pivot], a[row]
        for i in range(row + 1, len(a)):
            r = a[i][col] / a[row][col]
            a[i] = [v - r * u for v, u in zip(a[i], a[row])]
        row += 1
    return row


def channels(n, cutoff, keep_internal_two=False):
    internal = [(-1, j) for j in range(2 if keep_internal_two else 3, n + 1)]
    external = [(1, j) for j in range(2, cutoff - 2 * n + 1)]
    pairs = internal + external
    # Negative nodes are regular and test rational identities only.
    rows = [[F(1)] + [s * (ratio(n, s, j, -x) - (n + s*j)) for s, j in pairs]
            for x in range(1, 2 * cutoff + 1)]
    return rank(rows), 1 + len(pairs)


def connected(cutoff):
    seen = {2}
    for j in range(3, cutoff - 3):
        seen.update((j, j + 2))
    return seen == set(range(2, cutoff - 1))


def cosine_equal(a, b):
    # Angles measured in multiples of pi.
    return (a - b) % 2 == 0 or (a + b) % 2 == 0


def good(beta, cutoff):
    if any(t % 1 == 0 for t in beta.values()) or (beta[3] - beta[6]) % 1 == 0:
        return False
    for j in range(3, cutoff - 3):
        a, b, c = beta[j], beta[j + 2], -beta[2]
        for i, k, l in product((-1, 1), repeat=3):
            if i == k == l:
                continue
            if cosine_equal(a + b + c, i*a + k*b + l*c):
                return False
    return True


def main():
    for x in map(F, range(-9, 1)):
        require(ratio(3, -1, 3, x) == 4*x/(8-x), "internal 3,3")
        require(ratio(4, -1, 3, x) == 6*x/(24-x), "internal 4,3")
        require(ratio(4, -1, 4, x) == x*(24-x)/(48-8*x), "internal 4,4")
    print("Internal rational entries agree at x = -9,...,0.")
    for N in (8, 10, 16):
        def q(k):
            return prod(k*k - j*j for j in range(1, N+1))
        require(all(q(k) == 0 for k in range(1, N+1)), "quadratic kernel")
        require(all(q(k) > 0 for k in range(N+1, 2*N+1)), "positive high modes")
        ranks = [channels(n, N) for n in range(1, 5)]
        require(all(r == size for r, size in ranks), "rational rank")
        beta = {j: F(1, 2**j) for j in range(2, N-1)}
        require(connected(N) and good(beta, N), "phase conditions")
        print(f"N={N}: ranks with constant {[r for r, _ in ranks]}, phases and Q pass.")
    bad_rank, columns = channels(2, 8, True)
    require(bad_rank == columns - 1, "affine ambiguity was missed")
    require(not connected(7), "connectivity test below cutoff")
    beta = {j: F(1, 2**j) for j in range(2, 7)}
    beta[3] = beta[2]  # a sign flip on two cancelling entries
    require(not good(beta, 8), "accidental cosine ambiguity was missed")
    beta[3] = beta[6]  # gamma and eta no longer resolve the last phase
    require(not good(beta, 8), "last phase degeneracy was missed")
    print("Negative controls pass: affine dependence, N=7, sign tie, sine degeneracy.")
    print("Finite algebra checks only. The proof for arbitrary N is analytic.")


if __name__ == "__main__":
    main()
