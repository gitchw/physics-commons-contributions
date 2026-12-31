"""Finite exact checks for PC-91627. Python 3.10+, standard library only."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from math import sqrt, log, prod, lcm


# a + b*p,  p^2 = 1-p. Use integer components whenever possible.
class Q:
    __slots__ = "a", "b"

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    def __add__(self, y):
        if not isinstance(y, Q):
            return Q(self.a+y, self.b)
        return Q(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if not isinstance(y, Q):
            return Q(self.a*y, self.b*y)
        a, b, c, d = self.a, self.b, y.a, y.b
        return Q(a*c+b*d, a*d+b*c-b*d)

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, Q):
            y = Q(y)
        a, b = y.a, y.b
        return self * Q(a-b, -b) * F(1, a*a-a*b-b*b)

    def __pow__(self, n):
        return prod([self]*n, start=Q(1))

    def __eq__(self, y):
        t = self-y
        return t.a == 0 and t.b == 0

    def positive(self):
        # sign of (2a-b) + b*sqrt(5)
        x, y = 2*self.a-self.b, self.b
        if y < 0:
            return x > 0 and x*x > 5*y*y
        return x > 0 or (y > 0 and 5*y*y > x*x)

    def __repr__(self):
        return f"({self.a}) + ({self.b}) p"


p = Q(0, 1)
b, z = 1-p, 4*p*p
bits = (0, 1)
pi = (b, p)
gate = [int((i & 3) == 3 or (i & 12) == 12) for i in range(16)]


def require(test, label):
    if not test:
        raise AssertionError(label)


def words(n):
    return product(bits, repeat=n+1)


def branch_terms(n, tables, mixed_only=False):
    # Enumerate the child receiving each generator. Child words include
    # diagonal steps. The four current bits determine every parent bit.
    ans = defaultdict(lambda: Q(0))
    # Clear denominators by order so the inner loop uses only integers.
    common = [lcm(*(t.denominator for y in row.values() for t in (y.a, y.b)))
              for row in tables]
    lifted = [[(w, Q(int(y.a*m), int(y.b*m))) for w, y in row.items()]
              for row, m in zip(tables, common)]
    for order in product(range(4), repeat=n):
        if mixed_only and len(set(order)) < 2:
            continue
        counts = [order.count(i) for i in range(4)]
        blocks = [lifted[i] for i in counts]
        denom = prod(common[i] for i in counts)
        subtotal = defaultdict(lambda: Q(0))
        for rows in product(*blocks):
            paths, coeff = zip(*rows)
            current = sum(w[0] << i for i, w in enumerate(paths))
            history = [gate[current]]
            indices = [0]*4
            for i in order:
                indices[i] += 1
                bit = paths[i][indices[i]]
                current = (current & ~(1 << i)) | (bit << i)
                history.append(gate[current])
            subtotal[tuple(history)] += prod(coeff)
        for word, value in subtotal.items():
            ans[word] += value / denom
    return ans


def level_zero(n):
    def entry(w):
        return pi[w[0]] * prod(int(i == j)-pi[j] for i, j in zip(w, w[1:]))
    return {w: entry(w) for w in words(n)}


def direct_diamond(n):
    # Independent 16-state calculation via bit flips. Retain diagonal
    # entries even when some off-diagonal transitions are killed.
    u = {(i, (gate[i],)): prod(pi[(i >> j) & 1] for j in range(4))
         for i in range(16)}
    for _ in range(n):
        v = defaultdict(lambda: Q(0))
        for (i, w), x in u.items():
            for j in range(4):
                other = i ^ (1 << j)
                a = x*pi[(other >> j) & 1]
                v[i, w+(gate[i],)] += a
                v[other, w+(gate[other],)] -= a
        u = v
    return {w: sum(u.get((i, w), Q(0)) for i in range(16)) / (z**n)
            for w in words(n)}


def direct_two(n):
    # For each bottom diamond track the two branch counts, sorted.
    # Their product chain has 6^4 states, a lumping of the 16-bond chain.
    counts = [(i, j) for i in range(3) for j in range(i, 3)]
    binom = (b*b, 2*b*p, p*p)
    weights = {s: binom[s[0]]*binom[s[1]]*(1+(s[0] != s[1])) for s in counts}
    moves = defaultdict(list)
    for s in counts:
        for i, value in enumerate(s):
            for step, rate in ((1, (2-value)*p), (-1, value*b)):
                if rate != 0:
                    target = tuple(sorted((value+step, s[1-i])))
                    moves[s].append((target, rate))
    u = {s: prod(weights[x] for x in s) for s in product(counts, repeat=4)
         if gate[sum((x[1] == 2) << j for j, x in enumerate(s))]}
    for _ in range(n):
        v = {s: Q(0) for s in u}
        for s, mass in u.items():
            for i, x in enumerate(s):
                for y, rate in moves[x]:
                    t = s[:i]+(y,)+s[i+1:]
                    v[s] += mass*rate
                    if t in u:
                        v[t] -= mass*rate
        u = v
    return sum(u.values()) / (z**(2*n))


def det(a):
    return sum((-1)**sum(j > k for i, j in enumerate(perm) for k in perm[i+1:])
               * prod(row[j] for row, j in zip(a, perm))
               for perm in permutations(range(len(a))))


def hermite_rule(m, doubled, at_zero):
    # Find coefficients integrating any interpolant of the appropriate
    # degree using values and first derivatives. Gaussian elimination
    # uses rational nodes and Q(sqrt(5)) right hand sides.
    terms = ([(F(0), 0)] if at_zero else []) + [
        (F(j, 1000), order) for j in doubled for order in (0, 1)]
    n = len(terms)
    rows = []
    for j in range(n):
        row = [(x**j if order == 0 else (j*x**(j-1) if j else F(0)))
               for x, order in terms]
        rows.append(row + [m[j]])
    for i in range(n):
        pivot = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [s/rows[i][i] for s in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [a-rows[j][i]*h for a, h in zip(rows[j], rows[i])]
    result = Q(0)
    for (x, order), row in zip(terms, rows):
        weight = row[-1] * (-1)**order
        # Degree 59 is a lower bound for exp(-x), degree 60 an upper.
        even = weight.positive() == at_zero
        term = value = F(1)
        for i in range(1, 61 if even else 60):
            term *= -x/i
            value += term
        result += weight*value
    return result


def check_comparisons(m):
    lo = hermite_rule(m, [261, 1219, 3375], False)
    hi = hermite_rule(m, [440, 2449], True)
    require((lo-F(441165, 1000000)).positive() and (F(441589, 1000000)-hi).positive()
            and (hi-lo).positive(), "Hermite bounds")
    print("PASS  0.441165 < q(1) < 0.441589 by Hermite bounds")
    for j, base in enumerate((26120, 121906, 337569)):
        for side in (0, 1):
            tau = F(base+side, 100000)
            y = det([[m[i+l+1]-m[i+l]*tau for l in range(3)] for i in range(3)])
            require((y*(-1)**(j+side)).positive(), "root bracket")
    require((F(121906, 100000)*p-p*b-F(54, 100)*F(95786, 100000)).positive(),
            "smallest-node weight")
    print("PASS  three dimension-3 root brackets and first weight > 0.54")


def main():
    require(2*p*p-p**4 == p and (z*z-2).positive(), "fixed point and depth factor")
    base = [level_zero(n) for n in range(6)]
    one = []
    for n in range(5):
        t = {w: a/(z**n) for w, a in branch_terms(n, base).items()}
        require(t == direct_diamond(n), f"all level-one words, order {n}")
        one.append(t)
    print("PASS  all 62 words through order 4 vs direct 16-state chain")
    for n in range(4):
        y = branch_terms(n, one)[(1,)*(n+1)]/(z**n)
        require(y == direct_two(n), f"level two, order {n}")
    print("PASS  killed moments 0..3 vs independent 1296-state chain")
    fixed = base[:2]
    for n in range(2, 6):
        v = branch_terms(n, fixed, True)
        fixed.append({w: v[w]/(z**n-z) for w in words(n)})
    m = [v[(1,)*(n+1)] for n, v in enumerate(fixed)]
    for n, v in enumerate(fixed):
        require(all(v[w] == v[w[::-1]] for w in v), "reversal")
        require(sum(v.values()) == int(n == 0), "total signed mass")
        print(f"m[{n}] = {m[n]}")
    for h in (0, 1):
        for size in (1, 2, 3):
            require(det([[m[i+j+h] for i in range(size)] for j in range(size)]).positive(),
                    "Hankel positivity")
    print("PASS  reversal, total mass, ordinary and shifted Hankel minors through size 3")
    check_comparisons(m)
    require(one[1][1, 1] == p*b and one[1][1, 1]*z != p*b, "speed control")
    require(one[2][1, 0, 1].positive(), "endpoint control")
    require(m[2] != base[2][1, 1, 1], "single bond control")
    print("PASS  rejected missing time rescaling, endpoint substitution and single-bond law")
    # Strict inequalities used in the power-mean comparison.
    require((Q(F(495, 1000))-p+(4*p*p-2*p)*F(4, 9)).positive(), "large ratio")
    require(F(17, 32)**99 < F(3, 4)**200 and (Q(F(66, 100))-p).positive(),
            "small ratio")
    require((1-4*p**4*z).positive(), "alpha")
    print("PASS  exact scalar inequalities in the one-sided concentration bound")
    x = (sqrt(5)-1)/2
    alpha = -log(4*x**4)/log(4*x*x)
    print(f"illustration  alpha={alpha:.9f}  beta={alpha/(1+alpha):.9f}")


if __name__ == "__main__":
    main()
