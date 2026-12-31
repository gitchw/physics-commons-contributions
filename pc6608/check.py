"""Exact, finite algebra checks for proof.md. No numerical integration."""
from fractions import Fraction as F
from itertools import product


def require(ok, message):
    if not ok:
        raise ValueError(message)


def changes(values):
    signs = [x > 0 for x in values if x]
    return sum(s != t for s, t in zip(signs, signs[1:]))


def certificate(a):
    """Apply (14) by cross multiplication, with a[0] the constant term."""
    d = len(a) - 1
    require(d >= 3 and d % 2 and a[0] == 0 and a[-1] == 1, "convention")
    require(all(type(x) in (int, F) for x in a), "exact inputs")
    Q = 2 ** (12 * (d + 6))
    C = list(map(abs, a[1::2]))
    require(all(C), "missing odd coefficient")
    require(C[0] >= Q, "linear term")
    for i in range(1, len(C)):
        require((a[2*i]*Q)**2 <= C[i-1]*C[i], "even coefficient")
        if i > 1:
            require(C[i-1]**2 >= Q**2*C[i-2]*C[i], "separation")
    return changes(a[1::2])


def constants(d):
    t = F(1, 2 ** (d + 6))
    e, Q, eps = t**8, t**-12, t**24
    require((F(1, 4) + 1/Q)*F(4, 3) + d/Q < F(3, 8), "dominant term")
    require(F(3, 8) + 1/Q < F(5, 8), "gap")
    require(d*d*2**d/Q <= e and d*t <= 1, "norm")
    l = 24*t
    require(48*t - e > e + 2/Q and e + 2/Q < l, "intercepts")
    require(6*eps/l < l/2 and e < l/6, "outgoing")
    require(18*eps/(t*l) <= t**22, "fast loss")
    require(t**7/2 - 2*e >= t**7/4, "incoming speed")
    require(2*d*t**3 + e <= 3*t*t, "near minimum")
    require(2*(3 + e + 2/Q) <= 8, "scaled time")
    require(t**22 + 12*t**16 + 24*t*t < 4*t, "multiplier margin")
    for p in range(1, d, 2):
        h2 = F(p, p + 2)
        D2 = h2**p*(1-h2)**2
        require((F(1, 2) + t**3)**2 < h2 < 1, "minimum location")
        y = F(3, 4 * 2**p)
        require(48*t <= y and y*y <= D2 <= 1, "minimum depth")
        require(F(1, 2**(p-1)) >= t, "slope factor")


def degree_nine():
    Q = 2**180
    # Formula (15), independently entered exponents in increasing order.
    signs = (1, -1, 1, -1, 1)
    odd = [s*Q**p for s, p in zip(signs, (20, 18, 14, 8, 0))]
    even = [Q**p for p in (18, 15, 10, 3)]
    for corner in product((-1, 1), repeat=4):
        a = [0] * 10
        a[1::2] = odd
        a[2::2] = [s*b for s, b in zip(corner, even)]
        require(certificate(a) == 4, "degree nine")
        for j in range(1, 5):
            # Recompute the entire scaled polynomial and both endpoint sums.
            R = Q**j
            H = abs(a[2*j+1])*R**(2*j+1)
            b = [F(v*R**i, H) for i, v in enumerate(a)]
            require(abs(b[2*j-1]) == 1 and b[2*j-1] == -b[2*j+1], "radii")
            require(F(R, H) <= F(1, Q), "time scaling")
            b[2*j-1] = b[2*j+1] = F(0)
            err = sum(abs(v)*2**i for i, v in enumerate(b))
            der = sum(i*abs(v)*2**(i-1) for i, v in enumerate(b) if i)
            require(max(err, der) <= F(1, 2**120), "scaled errors")
    return a


def reject(a, index, value, why):
    bad = a.copy()
    bad[index] = value
    try:
        certificate(bad)
    except ValueError as error:
        require(str(error) == why, "unexpected rejection")
        return
    raise AssertionError("bad input accepted")


def independent_tests():
    # Construct odds from target radii, test every sign list up to degree 13.
    total = 0
    for d in range(3, 14, 2):
        Q, n = 2**(12*(d+6)), d//2
        for signs in product((-1, 1), repeat=n):
            a = [0]*d + [1]
            for j in range(n, 0, -1):
                a[2*j-1] = signs[j-1]*abs(a[2*j+1])*Q**(2*j)
            want = sum(a[i-2]*a[i] < 0 for i in range(3, d+1, 2))
            require(certificate(a) == want, "exact sign list")
            total += 1
    print("All odd sign lists, d=3,5,...,13:", total, "passed")

    # Zeros and skipped degrees in the last inequality of (3).
    total = 0
    for start in product((-1, 0, 1), repeat=6):
        seq = start + (1,)
        for m in range(1, 6):
            if not seq[m]:
                continue
            for mask in range(1 << (5-m)):
                ids = [m] + [j for j in range(m+1, 6) if mask >> (j-m-1) & 1] + [6]
                if not all(seq[j] for j in ids):
                    continue
                bound = changes(seq[:m+1]) + changes([seq[j] for j in ids])
                require(bound <= changes(seq) <= 6, "deleted terms")
                total += 1
    print("Zero and subsequence tests in (3):", total, "passed")

    # Family (4) at unit bounds, independent of (15) and its finite test.
    for T in (2, 7, 31):
        b = [0, 1, T**6, -T**12, T**11, T**10, -T**8, -T**6, T**3, 1]
        for j, r in enumerate((F(1, T**6), F(T), F(T**2), F(T**3)), 1):
            triple = [abs(b[i])*r**i for i in range(2*j-1, 2*j+2)]
            require(len(set(triple)) == 1, "family (4)")
    print("Family (4): 12 radius identities passed, no finite cycle verdict")

    # A strict divergence obstruction outside the region of exact equality.
    require(changes([1, 1, -1, 1]) == 2 and 5**2 - 4*7*3 < 0, "septic obstruction")
    print("Outside (14): x^7-x^5+x^3+x has 2 variations, 0 cycles by divergence")

    # Removing the sign constraint on the leading even terms can destroy (7)'s shape.
    def f(x):
        return x**7 - 10*x**6 + 10*x**4 - x**3

    def df(x):
        return 7*x**6 - 60*x**5 + 40*x**3 - 3*x**2

    xs = (F(1, 20), F(1, 2), F(2), F(20))
    for fun in (f, df):
        require(changes([fun(x) for x in xs]) == 3, "mixed even terms")
    print("Outside (7): mixed even signs give >=3 positive roots and >=3 critical points")


if __name__ == "__main__":
    print("Auxiliary exact algebra only. No ODE solver or official checker.")
    for d in range(3, 64, 2):
        constants(d)
    print("Section 7 inequalities: all 31 odd degrees from 3 to 63 passed")
    a = degree_nine()
    print("Family (15): 16 corners, 64 scaled profiles passed, bound attained by (14) = 4")
    Q = 2**180
    reject(a, 1, Q-1, "linear term")
    reject(a, 2, Q**18+1, "even coefficient")
    reject(a, 3, 0, "missing odd coefficient")
    reject(a, 1, Q**20+1, "separation")
    reject(a, 9, -1, "convention")
    reject(a, 0, 1, "convention")
    print("Rejected: weak linear term, excessive even term, missing odd term,")
    print("          insufficient separation, wrong leading sign, nonzero constant")
    independent_tests()
    print("PASS")
