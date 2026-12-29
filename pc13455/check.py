"""Exact finite regression checks for proof.md. Standard library, no input files."""

from fractions import Fraction as F
from itertools import combinations, product
from math import lcm


def require(truth, message):
    if not truth:
        raise AssertionError(message)


def make_mesh(size):
    """Square rational unit points on a semicircle to get rational chords."""
    half = []
    for i in range(size):
        t = F(i, size - i)
        half.append(((1 - t*t) / (1 + t*t), 2*t / (1 + t*t)))
    points = [(x*x-y*y, 2*x*y) for x, y in half]
    chords = []
    for i, (x, y) in enumerate(half):
        row = []
        for j, (u, v) in enumerate(half):
            length = 2 * abs(x*v-y*u)
            a, b = points[i]
            c, d = points[j]
            require(length**2 == (a-c)**2 + (b-d)**2, "chord formula")
            row.append(length)
        chords.append(row)
    scale = lcm(*(z.denominator for row in chords for z in row))
    return [[int(z*scale) for z in row] for row in chords]


def cuts(size, n):
    weights = make_mesh(size)

    def length(path):
        return sum(weights[i % size][j % size]
                   for i, j in zip(path, path[1:]))

    def best(k):
        return max(length(t + (t[0]+size,))
                   for t in combinations(range(size), k))

    max_one = {k: best(k) for k in (n-1, n, n+1)}
    require(2*max_one[n] > max_one[n-1]+max_one[n+1],
            "mesh must distinguish the two comparison bounds")
    checked = [0, 0]
    strict_swaps = [0, 0]
    doubled = 0
    misses = 0
    for j in (0, 1, 2):
        for first, second in product(combinations(range(size), n+j),
                                     combinations(range(size), n-j)):
            # Cut just before label zero. Labels record order, not arclength.
            p = first + tuple(x+size for x in second)
            ext = p + tuple(x+2*size for x in p) + (p[0]+4*size,)
            if any(ext[i+1]-ext[i] >= size for i in range(2*n)):
                continue
            total = length(ext[:2*n+1])
            if first == second:
                doubled += 1
                require(total == 2*length(first+(first[0]+size,)), "iterate length")
            for shift in (0, 1):
                k = n+shift
                z = [ext[i+k]-ext[i]-size for i in range(2*n)]
                require(sum(z) == 2*size*shift, "sum of lifted differences")
                if j == 1 and shift == 1 and min(z) > 0:
                    misses += 1
                if shift and j != 2:
                    continue
                if shift:
                    require(z[0] < 0 < max(z), "unbalanced shift")
                else:
                    require(all(z[i] == -z[i+n] for i in range(n)), "antipodal shift")
                if 0 in z:
                    i = z.index(0)
                    a, b = ext[i:i+k+1], ext[i+k:i+2*n+1]
                else:
                    i = next(i for i in range(2*n)
                             if z[i] > 0 > z[(i+1) % (2*n)])
                    a = ext[i+1:i+k+1] + (ext[i+1]+size,)
                    b = ext[i+k+1:i+2*n+1] + (ext[i+k+1]+size,)
                    require(length(a)+length(b) > total, "strict diagonal gain")
                    strict_swaps[shift] += 1
                for path, links in ((a, k), (b, 2*n-k)):
                    require(len(path) == links+1, "wrong link count")
                    require(path[-1]-path[0] == size, "wrong turn count")
                    require(all(x < y for x, y in zip(path, path[1:])), "bad order")
                    require(length(path) <= max_one[links], "one-turn bound")
                require(total <= length(a)+length(b), "cut decreases length")
                checked[shift] += 1
    require(all(strict_swaps) and doubled, "missing branches")
    require(misses > 0, "negative control did not distinguish shifts")
    print(f"size={size} n={n} cuts={checked} strict_swaps={strict_swaps} "
          f"doubles={doubled} negative_one_vertex_transfer={misses}")


def exponents():
    beta = F(3, 8)
    gain = 3+2*beta
    error2 = F(3, 2)-2*beta-F(2, 7)*F(7, 2)
    error4 = F(3, 2)-4*beta
    require(gain < 4 and error2 < 0 and error4 == 0, "flat displacement")
    # At j=4 the remaining factor d^(11/2) tends to zero.
    require(3+2*F(1, 2) == 4, "borderline negative control")
    require(F(3, 2)-4*F(1, 4) > 0, "insufficient error bound control")
    print(f"flat_gain_exponent={gain} relative_n_powers={error2},{error4}")
    print("negative controls: beta=1/2 loses strict gain, beta=1/4 loses uniform decay")


def support():
    count = 0
    for m, ell in combinations(range(2, 15, 2), 2):
        for mode in range(13):
            a = F(m*m, ell*ell)
            b = F(1, 1-(ell*mode)**2)
            require((a+(1-a)*b)*F(1, 1-(m*mode)**2) == b, "support comparison")
            if mode:
                require(((1-a)+a*b)*F(1, 1-(m*mode)**2) != b, "reversed weights")
            count += 1
    print(f"support_modes={count} reversed weights rejected on all nonzero modes")


if __name__ == "__main__":
    for n in (4, 5, 6):
        cuts(8, n)
    exponents()
    support()
    print("PASS: exact finite checks only. The continuum arguments are in proof.md.")
