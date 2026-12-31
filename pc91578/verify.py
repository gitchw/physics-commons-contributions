"""Arithmetic certificate for the bounds in proof.md. Python 3.9+, standard library."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache

C, U, V = F(179, 40), F(11, 20), F(613, 1000)
L = tuple(F(n, 100) for n in (440, 516, 616, 700, 780, 865, 940))
J, R = len(L), F(25, 2)
GRID = 200
S = 10**14
PI_LO, PI_HI = F(314159, 100000), F(355, 113)


def require(flag, why):
    if not flag:
        raise ValueError(why)


def floor_num(x):
    return x.numerator // x.denominator


def ceil_num(x):
    return -floor_num(-x)


def pi_check():
    def atan_pair(q):
        terms = [F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(13)]
        return sum(terms[:-1]), sum(terms)
    a, b = atan_pair(5)
    c, d = atan_pair(239)
    require(PI_LO < 16*a - 4*d < 16*b - 4*c < PI_HI, "Machin check")


def ln_up(x):
    """Upper bound on ln(x) for rational x >= 1."""
    require(x >= 1, "log domain")
    def small(y):
        z = (y-1)/(y+1)
        return (2*sum(z**(2*i+1)/(2*i+1) for i in range(16))
                + 2*z**33/(33*(1-z*z)))
    n = 0
    while x > 2:
        x /= 2
        n += 1
    return F(ceil_num(S*(small(x) + n*small(F(2)))), S)


def local_bounds():
    def upper_root(f):
        lo, hi = F(0), F(1)
        require(f(lo) < 0 < f(hi), "root bracket")
        for _ in range(50):
            mid = (lo+hi)/2
            if f(mid) > 0:
                hi = mid
            else:
                lo = mid
        require(f(lo) <= 0 < f(hi) and hi < 1, "root enclosure")
        return hi
    a = upper_root(lambda x: (1-V)*x*x - C*V*(1-x))
    b = upper_root(lambda x: 2*(1-V)**2*x**3 - PI_HI*(C*U)**2*(1-x))
    require(C > 1 and a > V, "local hypotheses")
    g0 = a + ln_up((1-V)/(1-a))
    g1 = b + ln_up((1-V)**2/(1-b))/2
    return g0, g1


def q_up(x):
    """Upper bound on S times a standard normal tail at x/S, x an integer."""
    require(x > 0, "tail domain")
    # Lower bound S*exp((x/S)^2/2) by a truncated series.
    term = total = S
    for i in range(1, 61):
        term = term*x*x // (2*i*S*S)
        total += term
    # Mills ratio. Omit positive residual after 16 numerators.
    num, den = 0, 1
    for i in range(16, 0, -1):
        num, den = i*S*den, x*den + S*num
    mills = F(S*den, x*den + S*num)
    root = isqrt(floor_num(2*PI_LO*S*S))
    return ceil_num(S**3 * mills / (root*total))


@lru_cache(None)
def pair_up(square):
    d = isqrt(floor_num(square*S*S))
    x = floor_num(F(d, 2) - U*U*S*S/d)
    return ceil_num(2*C*q_up(x))


def log_penalty(left):
    # S times an upper bound on log(1-left^2)/2
    return ceil_num(-S*sum(left**(2*k)/k for k in range(1, 13))/2)


def levels(grid):
    require(grid >= 2 and grid % 2 == 0, "angular grid")
    require(2*U < L[0] and all(a < b for a, b in zip(L, L[1:])), "radii")
    # Saturation begins by 1/2 for every non-parent group.
    penalty = [log_penalty(F(i, grid)) for i in range(grid//2)]
    out = []
    for j, t in enumerate(L):
        values = [None]*(1 << (J-j-1))
        for i, pay in enumerate(penalty):
            right = F(i+1, grid)
            groups = [(1 << k)*pair_up(max(t*t, w*w, t*t+w*w-2*t*w*right))
                      for k, w in enumerate(L)]
            base = pair_up(t*t) + pay + sum(groups[:j])
            rows = [base]
            for extra in groups[j+1:]:
                rows += [x+extra for x in rows]
            require(len(rows) == len(values), "pattern count")
            for m, val in enumerate(rows):
                if values[m] is None or val > values[m]:
                    values[m] = val
        mean = F(sum(values), S*len(values))
        out.append((ln_up(t/U)+mean) / (2 << j))
    return out


def tails():
    x = R/2-2*U
    require(x > 0 and 2 < (1+x/2+F(1, 8)), "tail decay")
    # e^z >= 1 + z + z^2/2 + z^3/6 + z^4/24 + z^5/120
    z = x/2 + F(1, 8)
    require(1+z+z**2/2+z**3/6+z**4/24+z**5/120 > 12, "ratio < 1/6")
    cap = C*2**J * F(q_up(floor_num(S*x)), S)*F(6, 5)
    edges = ln_up((R+2*U+1)/U)/2**J
    return edges, cap


def certify(values, target):
    require(len(values) == J+3 and all(x > 0 for x in values), "missing cost")
    require(sum(values) < target, "strict margin")


def upward(x):
    n = ceil_num(10**9*x)
    return f"{n//10**9}.{n%10**9:09d}"


def main():
    pi_check()
    g0, g1 = local_bounds()
    parts = levels(GRID)
    h, e = tails()
    costs = [max(g0, g1)] + parts + [h, e]
    certify(costs, C)
    print("PC-91578 | rational upper bounds rounded upward")
    print("G0", upward(g0), "G1", upward(g1))
    for j, v in enumerate(parts, 1):
        print("level", j, upward(v))
    print("tail entropy", upward(h), "tail caps", upward(e))
    print("total", upward(sum(costs)), "<", C)
    print("PASS | strict asymptotic inequality")
    tests = [("missing cap cost", lambda: certify(costs[:-1], C)),
             ("insufficient budget", lambda: certify(costs, F(447, 100))),
             ("equality", lambda: certify(costs, sum(costs))),
             ("incomplete angular grid", lambda: levels(GRID-1)),
             ("nonpositive tail argument", lambda: q_up(0))]
    for label, fn in tests:
        try:
            fn()
        except ValueError as exc:
            print("REJECT |", label, "|", exc)
        else:
            raise RuntimeError("negative test failed: " + label)


if __name__ == "__main__":
    main()
