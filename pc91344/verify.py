"""Integer certificate for PC-91344. Python 3.9+, standard library only."""
from fractions import Fraction as Q

S = 10**12
N = 2048
K = 4


def ceildiv(a, b):
    return -((-a) // b)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def tail(a, b):
    """Enclose S*T(a/b), with b=0 representing positive infinity."""
    require(a >= 0 and b >= 0 and a + b > 0, "bad slope")
    # T(x) = 4 atanh(1/(3+2x)) - 1/(1+x).
    n, d = b, 3*b + 2*a
    start = sum(4*S*n**j // (j*d**j) for j in range(1, 22, 2))
    rem = ceildiv(4*S*n**23 * d**2, 23*d**23 * (d*d - n*n))
    lo = start - ceildiv(S*b, a+b)
    hi = start + 11 + rem - S*b // (a+b)
    return max(0, lo), hi


def blocks():
    """Lower Darboux sums on t=x/(1+x). Each contribution is rounded down."""
    h, h_hi = tail(0, 1)
    require(h >= 386*S//1000 and h_hi <= 387*S//1000, "pair interval")
    bounds = [0]*K
    for i in range(N):
        j = i+1
        T = tail(2*j, 3*(N-j))[0]
        for k in range(1, K+1):
            # d_k(t) = 2*t*(1-t)/((2k+1+t)*(2k-1+t)).
            d = 2*S*i*(N-j) // (((2*k+1)*N+j)*((2*k-1)*N+j))
            c = S*i // ((2*k+2)*(N-i)+i)
            bounds[k-1] += (d+c)*T**k // S**k
    return [h] + [m//N for m in bounds]


def envelope():
    """Each triple gives the bin cap (numerator and denominator) and cost."""
    out = []
    for i in range(N):
        upper = tail(i, 2*(N-i))[1]
        g = min(S, 614*S//1000 + upper)
        b = S*(1000*N*N + 113*i*(2*N-i)) // (519*N*N)
        out.append((g, N*S, b))
    return out


def greedy(rows):
    # Upper bound the residual budget AND the sum spent in survival units.
    budget = S
    total = previous = 0
    for num, den, b in rows:
        require(0 < b and previous <= b, "cost order")
        require(0 <= num and den > 0 and b*num <= den*S, "invalid cap")
        total += ceildiv(budget*num, den)
        budget = ceildiv(budget*(S*den-b*num), S*den)
        previous = b
    return total


def verify(r, upper, target):
    require(r >= 481*S//1000, "insufficient return bound")
    require(Q(upper, S) < target, "insufficient survival bound")


def reject(message, fn, *args):
    try:
        fn(*args)
    except ValueError as error:
        require(str(error) == message, "wrong negative test failure")
        return
    raise ValueError("false input accepted")


def tests(r, upper):
    require(tail(1, 0)[0] == 0, "endpoint")
    require(greedy([(1, 2, S), (1, 2, 2*S)]) == 3*S//4, "toy check")
    reject("bad slope", tail, -1, 2)
    reject("cost order", greedy, [(1, 4, 2*S), (1, 4, S)])
    reject("invalid cap", greedy, [(1, 1, 2*S)])
    reject("insufficient return bound", verify, 480*S//1000, upper, Q(42, 100))
    reject("insufficient survival bound", verify, r, upper, Q(41, 100))


def alive(slopes, limit):
    # Exact finite diagnostic, processing all free intersections by distance.
    events = []
    for j, q in enumerate(slopes):
        for i, p in enumerate(slopes[:j]):
            if p > q:
                x = Q(j-i, p-q)
                if limit is None or x <= limit:
                    events.append((x, i, j))
    live = set(range(len(slopes)))
    when = {}
    for x, i, j in sorted(events):
        for label in (i, j):
            require(when.get(label) != x, "triple intersection")
            when[label] = x
        if i in live and j in live:
            live.remove(i)
            live.remove(j)
    return live


def factorization_test():
    # Equation (2) alone works with discrete interior slopes if there are no ties.
    # This finite test makes no claim about Poisson marks for an atomic law.
    from itertools import product
    values = (1, 19, 257)
    a, b = 7, 53
    for cutoff in (Q(1, 50), Q(1, 8), Q(2, 5), None):
        R, L = [], []
        previous = 0
        for n in range(5):
            r = l = h = 0
            for word in product(values, repeat=n):
                r += 0 in alive((a,) + word, cutoff)
                l += n in alive(word + (b,), cutoff)
                h += {0, n+1} <= alive((a,) + word + (b,), cutoff)
            R.append(Q(r, 3**n))
            L.append(Q(l, 3**n))
            current = sum(R[i]*L[n-i] for i in range(n+1))
            require(Q(h, 3**n) == current-previous, "boundary identity")
            previous = current


def main():
    factorization_test()
    parts = blocks()
    r = sum(parts)
    upper = greedy(envelope())
    tests(r, upper)
    verify(r, upper, Q(42, 100))
    print("mesh", N, "max k", K, "denominator", S)
    print("return contributions (lower numerators)", *parts)
    print("return lower numerator", r)
    print("survival upper numerator", upper)
    print("PASS: 20 exact boundary coefficient checks")
    print("PASS: endpoint, toy check and five rejection tests")
    print("PASS: random-speed survival < 21/50")


if __name__ == "__main__":
    main()
