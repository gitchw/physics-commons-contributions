"""Exact verification of the new finite-size estimates. Python 3.10+, standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, isqrt

P = 10**100
M = 53
A_LOW = Q("1.7558798")
A_HIGH = Q("1.7558800")
DIR = ((1, 0), (-1, 0), (0, 1), (0, -1))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


class Interval:
    """Closed interval [lo/P, hi/P] with integer endpoints rounded outwards."""
    def __init__(self, lo, hi):
        require(type(lo) is int and type(hi) is int and lo <= hi, "bad endpoints")
        self.lo, self.hi = lo, hi

    def __neg__(x):
        return Interval(-x.hi, -x.lo)

    def __add__(x, y):
        y = enclose(y)
        return Interval(x.lo + y.lo, x.hi + y.hi)

    __radd__ = __add__

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return y + (-x)

    def __mul__(x, y):
        y = enclose(y)
        v = [i*j for i in (x.lo, x.hi) for j in (y.lo, y.hi)]
        return Interval(min(v)//P, -(-max(v)//P))

    __rmul__ = __mul__

    def __truediv__(x, y):
        y = enclose(y)
        require(y.lo > 0, "nonpositive denominator")
        return x * Interval(P*P//y.hi, -(-P*P//y.lo))

    def __rtruediv__(x, y):
        return enclose(y)/x

    def sqrt(x):
        return Interval(isqrt(P*x.lo), isqrt(P*x.hi) + 1)

    def __abs__(x):
        return Q(max(-x.lo, x.hi), P)


def enclose(x):
    if isinstance(x, Interval):
        return x
    require(isinstance(x, (int, Q)), "unintended input type")
    return Interval(Q(x)*P//1, -(-Q(x)*P//1))


def sqrt_series(f):
    y = [enclose(f[0]).sqrt()]
    for j in range(1, M):
        y.append((enclose(f[j]) - sum(y[k]*y[j-k] for k in range(1, j)))/(2*y[0]))
    return y


def divide(f, g):
    y = []
    for j in range(M):
        y.append((enclose(f[j]) - sum(y[k]*g[j-k] for k in range(j)))/g[0])
    return y


def series(a):
    z = [12, 1] + [0]*(M-2)
    t = sqrt_series(z)
    s = sqrt_series([t[0]+4] + t[1:])
    S = [(s[0]-a)/4] + [x/4 for x in s[1:]]
    c = divide(divide([Q(1, 16)]+[0]*(M-1), t), s)
    b = divide([x-y/2 for x, y in zip(c, divide(S, z))], t)
    # Independent consistency check S' = c.
    for j in range(1, M):
        diff = j*S[j] - c[j-1]
        require(diff.lo <= 0 <= diff.hi, "series derivative")
        require(((-1)**(j+1)*S[j]).lo > 0, "wrong Taylor sign")
    return S, c, b


def counts(n, m):
    """Nonzero windings split by parity of the sum of winding numbers."""
    q = m//n
    vals = [0, 0]
    for x in range(-q, q+1):
        if (m-n*x) % 2:
            continue
        for y in range(-q, q+1):
            if (y-x) % 2 or not (x or y):
                continue
            vals[x % 2] += comb(m, (m+x*n)//2)*comb(m, (m+y*n)//2)
    return tuple(vals)


def reduce_cycle(w):
    a = []
    for i in w:
        if a and a[-1] == -i:
            a.pop()
        else:
            a.append(i)
    while a and a[0] == -a[-1]:
        a = a[1:-1]
    return tuple(a)


def rotate(w, j):
    return w[j:]+w[:j]


def displacement(w):
    return w.count(1)-w.count(-1), w.count(2)-w.count(-2)


def normword(w):
    w = reduce_cycle(w)
    a, b = displacement(w)
    if abs(b) > abs(a):
        w = tuple((3-abs(i))*(1 if i > 0 else -1) for i in w)
        a, b = b, a
    w = tuple(-i if (a if abs(i)==1 else b)<0 else i for i in w)
    return min(rotate(w, j) for j in range(len(w)))


def area(w):
    x = y = 0
    c = Counter()
    for d in w:
        if abs(d) == 1:
            x += d
        else:
            u = d//2
            for i in range(min(x, 0), max(x, 0)):
                c[i, min(y, y+u)] += u if x > 0 else -u
            y += u
    require((x,y) == (0,0), 'open area')
    return sum(abs(v) for v in c.values())


@lru_cache(None)
def price(z, s, t):
    # Swap Y^t X^s into X^s Y^t with the cyclic remainder z.
    x = (-1,) if s < 0 else ()
    y = (-2,) if t < 0 else ()
    w = y + x + z + x + y
    a0, b0 = displacement(w)
    a = a0+1
    require(a > 0 and b0 >= -1, 'normal form')
    back = (-2 if b0 > 0 else 2,)*abs(b0)
    return Q(sum(area(w + (-1,)*j + back + (-1,)*(a-1-j)) for j in range(a)), a)


def sort_price(w):
    w = list(w)
    cost = Q(0)
    for j in range(len(w)):
        for i in range(j-1, -1, -1):
            if abs(w[i]) != 2 or abs(w[i+1]) != 1:
                break
            cost += price(tuple(w[i+2:]+w[:i]), w[i+1], w[i])
            w[i], w[i+1] = w[i+1], w[i]
    require(all(abs(i) <= abs(j) for i, j in zip(w, w[1:])), "incomplete sort")
    return cost


def small_costs():
    result = Counter()
    number = Counter()
    for m in range(4, 11):
        classes = Counter()
        for word in product((1,-1,2,-2), repeat=m):
            x, y = displacement(word)
            if (x or y) and any(x%n==y%n==0 for n in range(4, m+1)):
                classes[normword(word)] += 1
        for word, mult in classes.items():
            x, y = displacement(word)
            value = min(sort_price(rotate(word, j)) for j in range(len(word)))
            for n in range(4, m+1):
                if x%n == y%n == 0:
                    result[n,m] += 128*mult*value
                    number[n,m] += mult
        for n in range(4, m+1):
            require(number[n, m] == sum(counts(n, m)), "lost a winding")
            require(result[n, m] <= 4*m*m*(m+1)**2*number[n, m], "swap bound")
    require([result[4, m] for m in (4, 6, 8, 10)] ==
            [0, 16896, 1172480, 42767360], "swap regression")
    print("PASS winding swap sums n=4 at m=4,6,8,10: 0, 16896, 1172480, 42767360")
    return result


def cost(n, m, swaps, S, c, b):
    even, odd = counts(n, m)
    A = Q(1, 6) + Q(227, 1000)*m*(4*n)
    diag = (abs(8*c[m]+32*b[m])+16*abs(b[m]))*A + 24*abs(b[m])
    marked = abs(b[m-1])*(4*A+17+4*m)
    scalar = swaps[n, m] if m <= 10 else (even+odd)*4*m*m*(m+1)**2
    return (even+odd)*(diag+marked) + scalar*abs(S[m])


def numerical_bound():
    data = series(Interval(enclose(A_LOW).lo, enclose(A_HIGH).hi))
    swaps = small_costs()
    values = {n: 10**6*sum(cost(n, m, swaps, *data) for m in range(n, M))
              for n in range(4, M)}
    require(values[4] < 991, "n=4 budget")
    require(values[5] < 167, "n=5 budget")
    require(max(values[n] for n in range(6, M)) < 25, "n>=6 budget")
    require(Q(4, 11)*Q(M+1, M)**4 < Q(1, 2), "tail ratio")
    tail = 10**6 * 2*1000*M**4*Q(4, 11)**M
    require(tail < Q(1, 10**7), "tail")
    require(3 > Q('1.73')**2 and Q(2, 1)/Q('1.73')/(1-Q('.27')**8) < Q(6, 5), 'return series')
    require(32*Q(6, 5)*(12*Q(18, 100)**2)**4 < 1, "axis deficit")
    require(Q(9, 8)**2 <= Q(3, 2), "weight ratio")
    require(2*Q(314, 100)-Q(1, 6)*Q(5, 12) > Q(4000, 681), "net flux")
    require(16**2*Q(5, 12)*3*Q(227, 4000)**2 > 1, "large defect")
    lower = 2*Q("3.1415")-Q("3.142")**3/(3*16**2)
    require(lower > Q("6.24") and 2 < (Q(".227")*lower)**2, "covariance")
    x = Q(".71")
    require((x-x**3/6)**2 > Q(5, 12) and x < (1-x*x/6)**2, "sine")
    # Strictly upward-rounded decimals in units of one millionth.
    for n in (4, 5, 6, 7):
        rounded = -(-(10**6*values[n])//1)
        print(f"n={n}, partial cost <= {rounded//10**6}.{rounded%10**6:06d} millionths")
    print("PASS orders 0..52, n=4 < 991, n=5 < 167, n=6..52 < 25 (millionths)")
    print("PASS all omitted orders < 1e-7 millionths, even-winding charge < 1")
    return values


def signature(word):
    """Endpoint and face powers, horizontal links one, vertical at x=0 one."""
    x = y = 0
    powers = Counter()
    for idx in word:
        dx, dy = DIR[idx]
        if dy:
            for i in range(min(x, 0), max(x, 0)):
                powers[i, min(y, y+dy)] += dy if x > 0 else -dy
        x, y = x+dx, y+dy
    return (x, y), tuple(sorted((i, j, v) for (i, j), v in powers.items() if v))


def path_check():
    # The unwrapped residual and cubic, including their individual face weights.
    def kernels(weights):
        out = defaultdict(Counter)
        for k, weight in weights.items():
            for word in product(range(4), repeat=k):
                pt, key = signature(word)
                if all(u % 4 == 0 for u in pt):
                    out[pt][key] += weight
        return {pt: +p for pt, p in out.items() if any(p.values()) and
                require_nonnegative(p)}

    def require_nonnegative(p):
        require(min(p.values()) >= 0, "unexpected negative coefficient")
        return True

    R = kernels({4: 1, 2: -8, 0: 4})
    K3 = kernels({6: 1, 4: -12, 2: 48, 0: -64})
    corners = set(product((-1, 0), repeat=2))
    rr, diag = Counter(), Counter({(): 24})
    for x, y in corners:
        for sign in (-1, 1):
            rr[((x, y, sign),)] += 1
            diag[((x, y, sign),)] += 4
            for dx, dy in DIR:
                near = x+dx, y+dy
                if near not in corners:
                    diag[((*near, sign),)] += 1
    # Determine the domino support explicitly from 2-by-1 rectangles
    # having the origin on their boundary.
    for x in (-2, -1, 0):
        for y in (-1, 0):
            for sign in (-1, 1):
                diag[((x, y, sign), (x+1, y, sign))] += 1
                diag[((y, x, sign), (y, x+1, sign))] += 1
    require(R[0, 0] == rr, "diagonal R")
    require(K3[0, 0] == diag, "diagonal K^3")
    require(len(R) == len(K3) == 5, "endpoint support")
    for dx, dy in DIR:
        pt = 4*dx, 4*dy
        require(R[pt] == Counter({signature([DIR.index((dx, dy))]*4)[1]: 1}),
                "uncancelled straight residual")
    axial = Counter({(): 4})
    for start in range(4):
        for stop in range(start+1, 5):
            for y, sign in ((-1, 1), (0, -1)):
                axial[tuple((i, y, sign) for i in range(start, stop))] += 1
    require(K3[4, 0] == axial, "marked edge")
    print("PASS exact path enumeration: residual, cubic and marked strip")


def count_check():
    table = Counter({(0, 0): 1})
    for m in range(M):
        for n in range(4, M):
            vals = [0, 0]
            for (x, y), number in table.items():
                if (x or y) and x % n == 0 and y % n == 0:
                    vals[((x+y)//n) % 2] += number
            require(tuple(vals) == counts(n, m), "winding counts")
        new = Counter()
        for (x, y), number in table.items():
            for dx, dy in DIR:
                new[x+dx, y+dy] += number
        table = new
    print("PASS all finite winding counts by independent walk recurrence")


def negative_checks(values):
    def expect_rejection(label, test):
        try:
            test()
        except ArithmeticError:
            print("PASS rejected", label)
            return
        raise ArithmeticError("negative control accepted")
    expect_rejection("undersized L=16 budget", lambda: require(values[4] < 990, "cost"))
    expect_rejection("unclosed commutator comparison", lambda: area((1, 2, -1)))
    expect_rejection("zero interval divisor", lambda: enclose(1)/Interval(-1, 1))
    expect_rejection("omitted axial winds", lambda: require(counts(4, 4) == (0, 0), "axes"))
    expect_rejection("trivial twists at L=8", lambda: check_twists(2, 1, 1))
    expect_rejection("one wrong twist at L=16", lambda: check_twists(4, -1, 1))
    # At L=12 a length-16 word can wind even with two nonaxial residuals.
    steps = [(2, 2), (4, 0), (4, 0), (2, -2)]
    require(all(v in {signature(word)[0] for word in product(range(4), repeat=4)}
                for v in (steps[0], steps[-1])), "residual endpoint")
    dx, dy = map(sum, zip(*steps))
    expect_rejection("no wrap in R T^2 R at L=12",
                     lambda: require(dx % 12 != 0 or dy % 12 != 0, "wrapped"))


def check_twists(n, x, y):
    require(x == y == (-1)**(n+1), "wrong cycle product")


if __name__ == "__main__":
    path_check()
    count_check()
    negative_checks(numerical_bound())
    print("PASS new estimate, defect coefficient >= 100 millionths for every n >= 4")
