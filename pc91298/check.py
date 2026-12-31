"""PC-91298. Outward fixed-point intervals. Run with python -B -I -S check.py.

The marked angular identities and the idea of covering whole cells are
from Zhang and Cui, proof.md section 4, linked in README.md. This verifier
implements integer enclosures and adds a contact-orbit test.
"""
from itertools import product
from math import isqrt

S = 10**18


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def ceildiv(a, b):
    return -((-a) // b)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        require(type(lo) is int and type(hi) is int and lo <= hi, "bounds")
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        b = point(other)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = point(other)
        p = [a * y for a in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return I(min(p) // S, ceildiv(max(p), S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = point(other)
        require(b.lo > 0, "nonpositive divisor")
        return self * I(S * S // b.hi, ceildiv(S * S, b.lo))

    def __rtruediv__(self, other):
        return point(other) / self

    def square(self):
        top = max(self.lo**2, self.hi**2)
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return I(low // S, ceildiv(top, S))

    def sqrt(self):
        require(self.lo >= 0, "negative radicand")
        return I(isqrt(S * self.lo), isqrt(S * self.hi) + 1)

    def clip(self, low, high):
        x, y = max(self.lo, point(low).lo), min(self.hi, point(high).hi)
        return I(x, y) if x <= y else None


def point(x):
    if isinstance(x, I):
        return x
    require(type(x) is int, "exact integer required")
    return I(x * S, x * S)


def box(low, high):
    return I(point(low).lo, point(high).hi)


def above(x, threshold):
    return x.lo > point(threshold).hi


def below(x, threshold):
    return x.hi < point(threshold).lo


def down6(x):
    n = x.lo * 10**6 // S
    require(n > 0, "nonpositive result")
    return f"{n // 10**6}.{n % 10**6:06d}"


q = point(19) / 20
a = -q
zeta = point(7) / 9
w = (1 + q).sqrt()
vstar = q * (1 - (w - 2).square())
b = 2 + (1 + vstar / q).sqrt()
R = b.square() - 1
G = box(1405, 1407) / 1000
M = box(7999, 8000) / 1000


def scalar_checks():
    s = box(0, 1) / 10**6
    for n, higher in [(11, False), (13, True)]:
        z = zeta * n * (1 - s * n).sqrt()
        require((above if higher else below)(z, R - vstar), "marked bracket")
    g0 = (R - 8 * vstar) * 2 / 7
    shift = 13 * (1 - (1 - s * 13).sqrt())
    require(g0.lo > G.lo and (g0 + shift).hi < G.hi, "g-star range")
    sz = s * 18
    root = (1 - sz).sqrt()
    D = 1 - zeta * root + zeta * sz / (2 * root)
    require((2 / D - 1).lo > M.lo, "open slope floor")
    # Exact upper bound 8 follows from D >= 2/9.
    corr = 18 * zeta * (1 - root) / (1 - zeta)
    require(below(corr, point(1) / 1000), "open value error")
    require(above(R, 9) and below(R, 10), "R bounds")
    require(above(M * q * (2 / w - 1), 3), "left endpoint")
    require(above(M * q * (1 - 2 / b), point(29) / 10), "right endpoint")
    for y, low, high in [(point(69) / 10, 2, point(5) / 2),
                         (point(7), point(5) / 2, 3), (point(10), 10, 11)]:
        z = (1 + y).sqrt()
        v = q * ((z - 2).square() - 1)
        g = G - box(0, 1) / 1000
        d = g + 2 * v
        val = 8 * v + 7 * g / 2 - box(0, 1) / 1000
        require(above(d, 0) and below(d, 4), "high open")
        require(above(val, low) and below(val, high), "high image")
        require(above(M * q * (1 - 2 / z), 2), "high slope")
    print("PASS marked bracket, slope and high-branch bounds")


def branches(x):
    # Y and L are respectively the marked image and squared angular slope.
    for sign, low, high in [(-1, a, 0), (1, 0, R)]:
        u = x.clip(low, high)
        if u is None:
            continue
        z = (1 + sign * u).sqrt()
        v = sign * q * ((z - 2).square() - 1)
        d = G + 2 * v
        if d.lo <= 0:
            require(sign == 1, "negative closed input")
            L = q * (u - a) * (R - u) / ((1 + u) * (R - v))
            yield "closed", v, L, d
        if d.hi >= 0:
            Y = R - M * (vstar - v)
            if sign < 0:
                J = (R - u) * (w + z) / (q * (4 - w - z))
            else:
                J = (u - a) * (b + z) / (q * (b + z - 4))
            L = (M * q * (1 - 2 / z)).square() * J / ((Y - a) * M)
            yield "open", Y, L, d


def two_steps(n=8192):
    minimum = point(1000)
    count = 0
    for j in range(n):
        x = a + (R - a) * box(j, j + 1) / n
        first = list(branches(x))
        require(first, "missing first step")
        for _, y, L, _ in first:
            second = list(branches(y))
            require(second, "missing second step")
            for _, _, P, _ in second:
                bound = (L * P).sqrt()
                if bound.lo < minimum.lo:
                    minimum = bound
                count += 1
    require(above(minimum, point(117) / 100), "two-step floor")
    print(f"PASS {n} cells, {count} pairs, angular product >= {down6(minimum)}")
    return minimum


def contacts():
    out = []
    for side in (-1, 1):
        y = (2 + side * (1 - G / (2 * q)).sqrt()).square() - 1
        # The open slope at contact is eight times the closed slope.
        P = q * (y - a) * (R - y) / ((1 + y) * (R + G / 2))
        y = -G / 2
        row = {}
        for i in range(1, 9):
            choices = list(branches(y))
            require(len(choices) == 1, "ambiguous sign or contact")
            _, y, L, d = choices[0]
            require(d.lo > 0 or d.hi < 0, "possible contact")
            P = P * L
            row[i + 1] = P.sqrt()
        require(above(row[8], 12) and above(row[9], 12), "contact expansion")
        print(f"PASS contact {side:+d}, steps 1..8 clear, "
              f"products at 8,9 >= {down6(row[8])}, {down6(row[9])}")
        out.append(row)
    return out

def direct_check(rows):
    """Pointwise cross-check via the implicit pressure equation, no secants."""
    from decimal import Decimal as D, localcontext

    with localcontext() as ctx:
        ctx.prec = 80
        Q, Zeta = D(19) / 20, D(7) / 9

        def refl(y):
            return Q * y * (1 - 4 / (1 + (1 + abs(y)).sqrt()))

        def solve(left, right, residual):
            require(residual(left) <= 0 <= residual(right), "root bracket")
            for _ in range(250):
                mid = (left + right) / 2
                if residual(mid) < 0:
                    left = mid
                else:
                    right = mid
            return (left + right) / 2

        v = refl(-Q)
        end = (2 + (1 + v / Q).sqrt())**2 - 1
        for s in (D(0), D("0.0000001"), D("0.000001")):
            star = solve(D(11), D(13), lambda z: Zeta * z * (1-s*z).sqrt() - end + v)
            g = star - end - v
            for side, row in zip((-1, 1), rows):
                start = (2 + side * (1 - g / (2*Q)).sqrt())**2 - 1
                y = start
                derivative = D(1)
                for j in range(9):
                    rv = refl(y)
                    slope = Q * (1 - 2 / (1 + abs(y)).sqrt())
                    d = g + 2 * rv
                    if j == 0:
                        require(abs(d) < D("1e-60"), "inexact contact")
                    if j and d > 0:
                        z = solve(D(0), D(18), lambda z: z*(1-Zeta*(1-s*z).sqrt())-d)
                        root = (1-s*z).sqrt()
                        slope *= 2 / (1-Zeta*root+Zeta*s*z/(2*root)) - 1
                        y = z - g - rv
                    else:
                        y = rv
                    derivative *= slope
                    if j:
                        prod = abs(derivative) * (((start+Q)*(end-start)) /
                                                  ((y+Q)*(end-y))).sqrt()
                        require(row[j+1].lo <= prod * S <= row[j+1].hi,
                                "direct product outside enclosure")
    print("PASS numerical cross-check of 48 products via implicit equation")



def witnesses(cost, depth):
    """Independent exhaustive search in order of increasing length."""
    n = len(cost)
    E, d = cost * 2, depth * 2
    for length in range(1, n + 1):
        hits = []
        for i in range(n):
            total = sum(E[i:i+length])
            if (10 * d[i] >= 7 * total and
                    100 * sum(d[i+1:i+1+length]) >= total):
                hits.append((E[i:i+length], d[i:i+length+1]))
        if hits:
            return hits
    return []


def inspect(E, d):
    n = len(E)
    for j in range(1, n):
        require(100 * sum(d[1:j+1]) < sum(E[:j]), "prefix")
    j = 1
    saved = 0
    spans = []
    while j < n:
        if not d[j]:
            j += 1
            continue
        k = j
        while k < n and 100 * sum(E[j:k]) < 103 * d[j]:
            k += 1
        value = sum(E[j:k])
        require(100 * value >= 103 * d[j], "unfinished block")
        require(10000 * sum(d[j+1:k]) < 103 * d[j], "internal depth")
        saved += value
        spans.append(k - j)
        j = k
    require(100 * saved >= 101 * sum(d[1:n]), "insufficient saving")
    return spans


def discrete_tests():
    count = 0
    for n in range(1, 5):
        for E in product((100, 200), repeat=n):
            for d in product((0, 1, 2, 50, 80, 202, 600), repeat=n):
                if sum(d) < sum(E):
                    continue
                hits = witnesses(E, d)
                require(hits, "no segment")
                for e, u in hits:
                    inspect(e, u)
                count += 1
    E = (40000, 100, 100, 100, 100, 300)
    d = (41000, 260, 0, 0, 0, 180)
    hits = witnesses(E, d)
    require(len(hits) == 1 and inspect(*hits[0]) == [3], "long block")
    print(f"PASS {count} short abstract cycles and a three-symbol forced block")
    require(not any(10 * x >= 7 * y and 100 * z >= y
                    for x, y, z in zip(d, E, d[1:] + d[:1])), "one-symbol test")
    print("NEGATIVE one-symbol-only selection misses the long-block example")
    E = (100000,) + (100,) * 12 + (500,)
    d = (102000,) + (260, 0, 1, 0) * 3 + (260,)
    hits = witnesses(E, d)
    require(len(hits) == 1 and inspect(*hits[0]) == [3, 3, 3], "repeated blocks")
    print("PASS three disjoint forced blocks with nonzero interior depths")
    require(not witnesses((100, 100), (0, 0)), "zero depths")
    print("NEGATIVE no segment for the zero-depth control")


if __name__ == "__main__":
    scalar_checks()
    minimum = two_steps()
    rows = contacts()
    direct_check(rows)
    require(not above(minimum, point(118) / 100), "overstrong floor passed")
    print("NEGATIVE the same enclosure does not certify a two-step floor of 1.18")
    require(below(rows[1][6], 12), "early contact control")
    print("NEGATIVE six steps from the right contact on the closed side give < 12")
    discrete_tests()
