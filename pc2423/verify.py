"""Finite checks for PC-2423. Only standard-library exact arithmetic is used."""

from fractions import Fraction as F
from itertools import product


def require(test, label):
    if not test:
        raise AssertionError(label)


def last_crossing():
    # These sequences continue with strictly decreasing terms below delta.
    count = 0
    for exps in product(range(1, 6), repeat=5):
        widths = [F(1, 2**k) for k in (1, *exps, 7, 9, 11)]
        for n in range(2, 6):
            delta = F(1, 2**n)
            i = max(j for j, x in enumerate(widths) if x >= delta)
            a = widths[i + 1]
            tail = max(widths[i + 2:])
            require(a < delta and tail < delta, "last crossing")
            require(a * tail <= a * delta and a**2 <= a * delta, "height budget")
            count += 1
    widths = [F(1, 2), F(1, 16), F(1, 3), F(1, 32), F(1, 64)]
    delta = F(1, 4)
    require(widths[1] < delta < max(widths[2:]), "negative crossing control")
    print(f"PASS {count} nonmonotone-allowed last-crossing cases")
    print("NEGATIVE PASS first downward crossing misses a later larger width")


def count_cost():
    # Two branches. For length j, B=8^(-j), multiplicity 2^j.
    # d=2/3, sum_{j>=1} multiplicity * B^d = 1.
    # Choose delta = 2 * 8^(-n), so B_w >= delta/2 iff j <= n.
    for n in range(1, 41):
        delta = F(2, 8**n)
        nw = sum(2**j for j in range(1, n + 1))
        sv = sum(2**j * min(delta, F(2, 8**j)) for j in range(1, n + 1))
        sv += 2 * F(1, 4)**(n + 1) / (1 - F(1, 4))
        total = delta * nw * sv
        # Equation (16), constants from the two counting bounds, cubed.
        require(total**3 <= 2**4 * delta**2, "sublevel sum")
        # Equation (17), alpha=5/6. Use an exact rational upper bound on
        # the tail ratio 2 * 8^(-5/6) < 1/2, after factoring out delta^alpha.
        upper_units = nw + 2**n
        # nw < 2*2^n and upper_units < 3*2^n, so their product is
        # below 6*4^n. Its sixth power times delta^4 is at most 6^6*16.
        require(nw * upper_units < 6 * 4**n, "cell count")
        require((nw * upper_units)**6 * delta**5 <= 6**6 * 16 * delta, "dimension sum")
    require(2 * F(1, 2) == 1, "no-gap count")
    # For B=2^(-j), each level already contributes 1 at exponent 1.
    require(sum(2**j * F(1, 2**j) for j in range(1, 41)) == 40, "full strips")
    print("PASS 40 exact two-branch cover bounds including infinite tails")
    print("NEGATIVE PASS no-gap model fails summability even at exponent 1")


def multiply(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def pull(A, s):
    a, b, c, d = A
    return (d*s-b)/(a-c*s)


def field_test():
    # Non-diagonal words. Compare direct and recursive pullbacks.
    matrices = [
        (F(8), F(1, 8), F(1, 16), F(1, 512)),
        (F(-8), F(1, 16), F(-1, 8), F(-1, 1024)),
    ]
    count = 0
    for length in range(1, 9):
        for word in product(matrices, repeat=length):
            A = (1, 0, 0, 1)
            for step in word:
                A = multiply(step, A)
            s, t = F(1, 3), F(-1, 3)
            u, v = s, t
            for step in reversed(word):
                u, v = pull(step, u), pull(step, v)
            a, b, c, d = A
            require(u == pull(A, s) and v == pull(A, t), "projective order")
            require((u-v)*(a-c*s)*(a-c*t) == (s-t)*(a*d-b*c), "slope identity")
            require(0 < abs(u-v)*abs(a) <= 1, "width-scale slope bound")
            count += 1
    print(f"PASS {count} non-diagonal matrix words, projective order and bound")


def critical_test():
    # Local fold (x,y) -> (x^2+y+t, x/2), inverse strip X(b,y)=a*b+u*y.
    # Input graph moves to y=h+l*x, terminal abscissa from b to b+e.
    count = 0
    for n in range(1, 17):
        delta = F(1, 2**(2*n))
        for m in (n+1, 2*n, 4*n):
            a = F(1, 2**(2*m))
            root_h = F(1, 2**(m+n))
            for signs in product((-1, 1), repeat=4):
                h, slope, u, e = (s*x for s, x in zip(signs, (a*delta, root_h, a, delta)))
                b = F(1, 4)
                t = a*b
                x = (u/2-slope)/2
                gap = x*x + h + slope*x + t - (a*(b+e) + u*x/2)
                require(gap == h - x*x - a*e, "quadratic identity")
                require(abs(gap) <= 3*a*delta, "two-word scale")
                count += 1
    require(root_h > 100*a*delta, "linear shift control")
    print(f"PASS {count} sheared fold tests at the quadratic error scale")
    print("NEGATIVE PASS a first-order displacement can exceed the gap budget by >100x")


def sublevel_test():
    # On [-1,1] exact lengths at eta=2^(-2n) for t and t^2.
    ratios = []
    for n in range(1, 21):
        eta = F(1, 4**n)
        radius = F(1, 2**n)
        require(radius**2 == eta, "quadratic sublevel endpoint")
        ratios.append((2*radius)/(2*eta))
    require(ratios[-1] == 2**20, "loss of transversality")
    print("NEGATIVE PASS t^2 sublevel length / linear length reaches 1048576")


def finite_graph_test():
    # 0 is a source, 1 supports a loop, and 2 is a terminal vertex.
    graph = {(0, 1), (1, 1), (1, 2)}
    checked = 0
    for n in range(1, 129):
        vertices = [0] + [1]*(2*n+1) + [2]
        require(all(e in graph for e in zip(vertices, vertices[1:])), "admissibility")
        require(not any(a == vertices[-1] for a, b in graph), "terminal vertex")
        require(not any(b == vertices[0] for a, b in graph), "source vertex")
        require(vertices[:n+1] == [0]+[1]*n, "initial window")
        require(vertices[1:-1] == [1]*(2*n+1), "centered window")
        checked += 1
    print(f"PASS {checked} increasing prefix and two-sided middle windows")
    print("NEGATIVE PASS each full path has neither a past nor a future extension")


if __name__ == "__main__":
    finite_graph_test()
    last_crossing()
    count_cost()
    field_test()
    critical_test()
    sublevel_test()
    print("Finite checks only. No official checker or formal proof verification.")
