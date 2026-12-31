"""Exact finite checks for proof.md. Python 3.9+ standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


def require(test, explanation):
    if not test:
        raise ArithmeticError(explanation)


def families():
    sites = frozenset(range(11))
    counts = Counter()
    for t in combinations(sites, 7):
        rest = sites.difference(t)
        mult = Counter()
        for i, j in product(t, repeat=2):
            if i == j:
                continue
            mult[frozenset(t).difference((i, j))] += 1
            mult[rest.union((i,))] += F(1, 3)
        require(len(mult) == 28 and set(mult.values()) == {2}, "local incidence")
        counts.update(mult.keys())
    require(len(counts) == 462 and set(counts.values()) == {20}, "cover")
    require(all(len(u) == 5 for u in counts), "cut sizes")
    print("PASS 330 local families, 28 cuts each, 462 cuts with multiplicity 20")


def exp_lower(x, n):
    return sum(x**i / factorial(i) for i in range(n + 1))


def scalar():
    u = F(33, 95)
    require((1 + u) / (1 - u) == F(64, 31), "log argument")
    require(2 * (u + u**3 / 3) > F(18, 25), "entropy lower bound")
    log2_upper = F(7, 10)
    require(exp_lower(log2_upper, 3) > 2, "log 2")
    k, c, a = 11, F(24, 5), F(1, 128)
    require(exp_lower(1 + k - c - k * a, 13) > 1200, "small x")
    require(7 * log2_upper - 1 - k + c + 2 * k * a < 0, "derivative")
    require(a < F(1, 2 * k) < F(1, 2), "inflection")
    require((log2_upper + c) / 2 - F(k, 4) <= 0, "midpoint")
    require(c < k, "tail after y <= 2(1-x)")
    print("PASS logarithm, exponential, derivative and convexity endpoints")

    # At x = 3/2 use log(x) <= x-1 and log(x) >= 0.
    x = F(3, 2)
    rest = c * (x - 1) + k * x * (x - 1)
    require(rest - x * (x - 1) > F(1, 1200), "uncorrected tail should fail")
    require(rest + k * x * 2 * (1 - x) < 0, "corrected tail")
    print("NEGATIVE x=3/2 breaks the uncorrected scalar bound as expected")


def budget(denominator, rounding=True):
    r = 274
    n, m = 3**7, 3**5
    t = F(r - m, 2)
    pair_floor = (49*r + F((14*r)**2, n-r) - 21*r) / 42
    # Tr(B^2) = m + 8t - 4E.
    emax = (m + 8*t - pair_floor) / 4
    energy = F(28*m, denominator)
    require(energy < F(1, 21**2), "spectral condition")
    g2 = (1 + 3 * F(11, 10)) * 2 * energy / 42
    beta2 = t - t*t/m
    reward = F(24, 5) * min(t % 1, 1 - t % 1) if rounding else F(0)
    entropy_floor = F(31, 12) * F(18, 25)
    allowance = (entropy_floor + reward - F(m, 1200)) / 11 - emax - g2/4
    certified = allowance > 0 and allowance**2 > beta2*g2
    return certified, emax, g2, beta2, allowance


def arithmetic():
    ok, e, g2, b, a = budget(4_000_000)
    require(ok and e == F(2275, 7652), "overlap budget")
    require(g2 == F(3483, 10**7) and b == F(14105, 972), "pairing")
    require(b*g2 == F(121303, 24_000_000) < F(711, 10_000)**2, "root")
    require(a > F(711, 10_000), "strict separation")
    print(f"PASS E <= {e}, g^2 <= {g2}, beta^2 = {b}")
    print(f"PASS strict separation before multiplying by 11 = {a - F(711, 10_000)}")
    require(not budget(4_000_000, False)[0], "missing rounding cost")
    require(not budget(3_100_000)[0], "overstated precision")
    print("NEGATIVE dropping the rounding term fails the certificate as expected")
    print("NEGATIVE replacing 1/4000000 by 1/3100000 fails this estimate")
    # An integral trace can round with zero loss.
    require(sum(min(x, 1-x) for x in [1]*16 + [0]*227) == 0, "integer trace")
    print("NEGATIVE trace 16 permits zero rounding cost")


def sample_defect():
    # Diagonal rank-31 projector, with one fixed site and five binary sites.
    words = [(0,) + word for word in product(range(2), repeat=5) if any(word)]
    require(len(words) == 31, "sample rank")
    singletons = []
    for j in range(6):
        m = Counter(w[:j] + w[j+1:] for w in words)
        xs = [F(v, 2) for v in m.values()]
        require(sum(xs) == F(31, 2) and max(xs) <= 1, "sample trace")
        require(sum(min(x, 1-x) for x in xs) >= F(1, 2), "sample rounding")
        singletons.append(xs.count(F(1, 2)))
    require(singletons == [31, 1, 1, 1, 1, 1], "deletion spectra")
    # Average h is 3 log 2. Compare with (31/12) log(64/31).
    require(2**36 * 31**31 > 64**31, "sample entropy")
    print("PASS six exact spectra of a rank-31 test projector, average h = 3 log 2")


def above_one():
    # P projects onto the 243 words of digit sum 0 mod 3.
    # Rotate |000000> in P toward |111112> outside P by squared sine 1/2501.
    # D contains the orthogonal partner plus the first 30 words outside
    # the original P. Tracing the last digit kills the rotation cross term.
    words = list(product(range(3), repeat=6))
    p = [w for w in words if sum(w) % 3 == 0]
    out = [w for w in words if sum(w) % 3 != 0]
    u, v = p[0], (1, 1, 1, 1, 1, 2)
    require(v in out[30:] and u[-1] != v[-1], "rotation")
    a, b = Counter(w[:-1] for w in p), Counter(w[:-1] for w in out[:30])
    w = F(1, 2501)
    a[u[:-1]] -= w
    a[v[:-1]] += w
    b[u[:-1]] += w
    b[v[:-1]] += 1-w
    require(len(a) == 243 and sum(a.values()) == 243 and sum(b.values()) == 31,
            "rotated traces")
    require(max(a[i]+b[i] for i in a) <= 3 and b[u[:-1]] > 2, "tail spectrum")
    print(f"PASS rotated projectors, X has eigenvalue {b[u[:-1]]/2} above one")


def matrix_test():
    # Two rational projectors on AB and BC, all dimensions three.
    # Matrices are scaled by 4. Both lifts fix |000>.
    pairs = list(product(range(3), repeat=2))
    triples = list(product(range(3), repeat=3))

    def scaled(v):
        require((0, 0) not in v and sum(x*x for x in v.values()) == 4, "vector")
        return {(p, q): 4 * int(p == q == (0, 0)) + v.get(p, 0)*v.get(q, 0)
                for p in pairs for q in pairs}

    left = scaled({(0, 1): 1, (1, 1): 1, (1, 2): -1, (2, 2): 1})
    right = scaled({(0, 1): 1, (1, 0): 1, (1, 1): 1, (2, 1): 1})
    for mat in (left, right):
        require(all(sum(mat[p, u]*mat[u, q] for u in pairs) == 4*mat[p, q]
                    for p, q in mat), "projector")
    l = {(p, q): left[p[:2], q[:2]] * int(p[2] == q[2])
         for p in triples for q in triples}
    r = {(p, q): right[p[1:], q[1:]] * int(p[0] == q[0])
         for p in triples for q in triples}
    require(any(sum(l[p, u]*r[u, q] - r[p, u]*l[u, q] for u in triples)
                for p, q in l), "noncommuting lifts")
    direct = sum(l[p, q] * r[q, p] for p, q in l)
    bl = {(x, y): sum(left[(z, x), (z, y)] for z in range(3)) for x, y in pairs}
    br = {(x, y): sum(right[(x, z), (y, z)] for z in range(3)) for x, y in pairs}
    require(direct == sum(bl[p]*br[p] for p in pairs), "overlap")
    require(2*direct < sum(bl[p]**2 + br[p]**2 for p in pairs), "strict bound")
    print(f"PASS noncommuting lifts, overlap = {F(direct, 16)} by both contractions")


if __name__ == "__main__":
    families()
    scalar()
    arithmetic()
    sample_defect()
    above_one()
    matrix_test()
    print("Finite checks passed. The proof of the theorem is in proof.md.")
