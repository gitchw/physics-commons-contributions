"""Finite consistency tests for proof.md. Standard library only.

No table is simulated. These tests do not certify a theorem about infinite time.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def derivative(mutate=False):
    # Independent flight/reflection update versus the displayed matrix (7).
    count = 0
    for k, kp, tau, u, v in product((Q(1, 3), Q(2)), repeat=5):
        u, v = u / 2, v / 2
        a, b = tau * k + u, tau
        c, d = kp * a + k * v, tau * kp + v
        if mutate:
            c -= k * v
        require(a * d - b * c == u * v, "determinant")
        for x, y in ((1, 0), (0, 1), (-2, 3)):
            direction = k * x + y
            xp = -(u * x + tau * direction) / v
            yp = kp * xp - direction
            require((xp, yp) == (-(a*x + b*y)/v, -(c*x + d*y)/v),
                    "flight and reflection")
            count += 1
    return count


def return_blocks(mutate=False):
    # Pairwise admissibility need not imply full concatenability (Section 3).
    blocks = ("000", "010", "011", "110", "111")
    bad = "10001"
    m = len(blocks)
    require(all(bad not in a+b for a, b in product(blocks, repeat=2)), "pairs")
    excluded = {w for w in product(blocks, repeat=3) if bad in "".join(w)}
    if mutate:
        excluded.clear()
    counts = [1]
    for j in range(1, 7):
        n = 0
        for w in product(blocks, repeat=j):
            safe = all(w[i:i+3] not in excluded for i in range(j-2))
            require(safe == (bad not in "".join(w)), "missed spanning exclusion")
            n += safe
        loss = len(excluded) * counts[j-3] if j >= 3 else 0
        require(n >= m * counts[-1] - loss, "extension count")
        require(2*n >= m*counts[-1], "growth bound")
        counts.append(n)
    return len(excluded), counts


def triangles():
    cases = 0
    for n in range(1, 101):
        for i in range(n):
            left = set(range(1, i))
            remainder = set(range(i+1, n))
            require(not (left & remainder) and len(left | remainder) >= n-2,
                    "shifted remainder")
            for j in range(n-i):
                l, r, d = max(0, i-1), max(0, j-1), n-i-j
                require(l+r+d >= n-2 and d > 0, "triangular exponent")
                require((i-l == 1 or i == 0) and (n-j+r == n-1 or j == 0),
                        "exterior alignment")
                cases += 1
    return cases


# A finite language for an exact check of the weighted failure identity (11).
forbidden = ("111", "10001")
left_end, right_start, step, length = 2, 6, 2, 9
grid = range(left_end, right_start, step)


def valid(s):
    return all(w not in s for w in forbidden)


def exchange(x, y, naive=False):
    i = left_end
    intervals = []
    while i < right_start:
        if x[i] != y[i]:
            i += step
            continue
        a, b = x[:i+1] + y[i+1:], y[:i+1] + x[i+1:]
        hits = [(j+len(w)-1, j) for s in (a, b) for w in forbidden
                for j in range(max(0, i-len(w)+2), i+1) if s.startswith(w, j)]
        if not hits:
            require(valid(a) and valid(b), "cut test")
            return (a, b), True, intervals
        end, start = min(hits)
        intervals.append(set(range(start, end+1)))
        i += step if naive else ((end-i+step-1)//step)*step
    return (x, y), False, intervals


def coupling(naive=False):
    words = ["".join(w) for w in product("01", repeat=length) if valid("".join(w))]
    # Scaled integer weights for U and V. The sign uses the adjacent end symbol.
    def u(w):
        return prod(2 if v == "1" else 3 for v in w[:left_end])

    def v(w):
        return prod(3 if z == "1" else 1 for z in w[right_start+1:])

    f = {w: u(w)*(-1)**int(w[left_end]) for w in words}
    g = {w: v(w)*(-1)**int(w[right_start]) for w in words}
    failures = obstruction = error = bound = 0
    for x, y in product(words, repeat=2):
        (a, b), success, intervals = exchange(x, y, naive)
        require(exchange(a, b, naive)[0] == (x, y), "exchange is not involutive")
        error += f[a]*g[a] - f[x]*g[y]
        if success:
            require(a[:left_end+1] == x[:left_end+1] and
                    a[right_start:] == y[right_start:], "successful tails")
        else:
            failures += 1
            bound += u(x)*(v(x)+v(y))
            # No forbidden word here has length <= step.
            good = {i for i in grid if x[i] == y[i]}
            require(good <= set().union(*intervals), "uncovered good site")
            if good:
                obstruction += 1
                longest = max(sum(map(len, fam)) for k in range(len(intervals)+1)
                              for fam in combinations(intervals, k)
                              if len(set().union(*fam)) == sum(map(len, fam)))
                require(4*longest >= step*len(good), "disjoint extraction")
    cov = len(words)*sum(f[w]*g[w] for w in words) - sum(f.values())*sum(g.values())
    require(error == cov and 0 < abs(cov) <= bound, "weighted failure sum")
    require(0 < obstruction < failures < len(words)**2, "empty test branch")
    return len(words)**2, failures, obstruction, cov, bound


def reject(fn, message):
    try:
        fn(True)
    except AssertionError as exc:
        require(str(exc) == message, "unexpected rejection")
        print("PASS negative", fn.__name__, "-", exc)
        return
    raise AssertionError("mutant passed")


if __name__ == "__main__":
    print("PASS rational derivative comparisons", derivative())
    print("PASS excluded triples and block counts", return_blocks())
    print("PASS triangular index cases", triangles())
    print("PASS pairs, failures, obstructed failures, covariance numerator, bound",
          coupling())
    reject(derivative, "determinant")
    reject(return_blocks, "missed spanning exclusion")
    reject(coupling, "exchange is not involutive")
    print("PASS finite consistency tests only. Expert review required.")
