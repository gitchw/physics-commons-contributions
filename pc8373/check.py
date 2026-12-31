"""Exact finite diagnostics for proof.md. Run with python -B check.py."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt


def require(test, why):
    if not test:
        raise AssertionError(why)


def reject(test, why):
    try:
        test()
    except AssertionError as exc:
        require(str(exc) == why, "unexpected rejection")
        print("REJECT", why)
        return
    raise AssertionError("negative control passed")


def partitions(Q):
    # Generate fractions directly, independently of the recursive proof.
    base = sorted({F(p, q) for q in range(1, Q + 1) for p in range(q + 1)})
    leaves = []
    for a, c in zip(base, base[1:]):
        u, v = sorted((a, c), key=lambda x: x.denominator)
        b = u.denominator
        j = 0
        if 2*b < Q:
            j = isqrt((Q**3 - 1) // b**3) + 1
            require((j-1)**2*b**3 < Q**3 <= j**2*b**3, "rounding")
        ends = [u] + [F(v.numerator + i*u.numerator, v.denominator + i*b)
                      for i in range(j+1)]
        ends.sort()
        leaves.extend(zip(ends, ends[1:]))
    return leaves


def audit(Q, leaves):
    require(len(leaves) <= 9*Q**2, "too many anchors")
    edge, cost, finite, period = F(0), F(0), F(0), 0
    for a, c in leaves:
        require(a == edge and c > a, "partition gap or overlap")
        q, r = a.denominator, c.denominator
        require((c-a)*q*r == 1, "nonadjacent fractions")
        period = max(period, q)
        # Integrate the actual affine bound in (9) on each interval.
        cost += (c-a)*(F(3, q) + F(3, r))
        # Conservative separate mass cap from (5), L = Q^2.
        finite += 3*(c-a + F(1, Q**2))*(F(3, q) + F(6, r) + F(7*q, Q**2))
        edge = c
    require(edge == 1, "missing end")
    require(period**2 <= 9*Q**3, "excess period")
    require(cost*Q <= 54, "limiting estimate")
    require(finite*Q <= 800, "finite estimate")
    # Display upper bounds rounded up in thousandths.
    def up(x):
        z = -(-x*1000 // 1)
        return f"{z//1000}.{z%1000:03d}"
    return len(leaves), period, up(cost*Q), up(finite*Q)


def crossings():
    # At fixed rational velocities average over a complete phase grid.
    # Offset by half a mesh so that no crossing is at an endpoint.
    tests = 0
    for n in (3, 7, 11):
        for d in range(-3*n, 3*n+1):
            for length in (1, 5, 17):
                total = 0
                for h in range(n):
                    f = [(2*h+1+2*d*i)//(2*n) for i in range(length+1)]
                    count = sum(abs(x-y) for x, y in zip(f, f[1:]))
                    require(count == abs(f[-1]-f[0]), "repeated crossing")
                    total += count
                require(total == length*abs(d), "phase integral")
                tests += 1
    print("PASS phase-averaged crossing identities", tests)
    reject(lambda: require(min(1, abs(3-0)) == 3, "capping crossings at one"),
           "capping crossings at one")


def coupling():
    # Unequal rational gaps. The array need only be ordered for (8).
    count = 0
    for q in range(1, 7):
        def u(j):
            n, r = divmod(j, q)
            return n + F(r*r, q*q)
        for p in range(q):
            if gcd(p, q) != 1:
                continue
            for steps in product((-1, 0, 1), repeat=q):
                J = [0]
                for h in steps:
                    J.append(J[-1] + p + h)
                points = [u(j) + F(1 + i % 2, 3)*(u(j+1)-u(j))
                          for i, j in enumerate(J)]
                target = [u(i*p) for i in range(q+1)]
                errors = [x-y for x, y in zip(points, target)]
                # The lifted l1 cost dominates the quotient Euclidean cost.
                cost = sum(abs(y) + abs(y-x) for x, y in zip(errors, errors[1:]))
                variation = sum(map(abs, steps))
                require(cost <= 3+6*variation, "block bound")
                if min(steps) >= 0 or max(steps) <= 0:
                    drift = points[-1] - points[0] - p
                    require(variation <= q*abs(drift)+q, "endpoint bound")
                count += 1
    print("PASS exact ordered-array block couplings", count)


def disk_constants():
    # Rational upper bounds, using pi < 22/7, sqrt(1+h^2) <= 1+h^2/2.
    p = F(22, 7)
    require((2*p/10)**2/6 < F(1, 15), "sine remainder")
    require(1 - (2*p/10)**2/2 > F(4, 5), "cosine curvature")
    require(F(3, 20)+F(1, 15) < F(1, 4), "one-step disk growth")
    # Bound the exponential series at 41/40 through degree 5 and
    # dominate the remaining terms by a geometric series.
    x = F(41, 40)
    term = partial = F(1)
    for i in range(1, 6):
        term *= x/i
        partial += term
    require(partial + term*x/6/(1-x/7) < 3, "disk bootstrap")
    require(p*p/16 < F(4, 5), "sine test")
    print("PASS complement disk constants")


def negative_paths():
    # A trial path with integer positions, all states (0,0) modulo one.
    # It is not an orbit of the lifted recurrence. The mean increment
    # alone cannot imply (9). The k=0 anchor has momentum p/q.
    q, p = 101, 50
    L = 20*q
    increments = ([1]*p + [0]*(q-p))*20
    require(sum(increments)*q == L*p, "trial slope")
    displacement = F(p, q)
    false_bound = F(3, q)+F(7*q, L)
    reject(lambda: require(displacement <= false_bound, "dropping order in (9)"),
           "dropping order in (9)")
    # A genuine k=1 lifted orbit with sin(2*pi*X)=1 at every site.
    X = [F(1, 4) + i*(i+1)//2 for i in range(6)]
    v = [b-a for a, b in zip(X, X[1:])]
    require(all(x % 1 == F(1, 4) for x in X) and
            all(b-a == 1 for a, b in zip(v, v[1:])), "accelerating orbit")
    reject(lambda: require(max(v)-min(v) <= 1, "accelerating segment as minimizing"),
           "accelerating segment as minimizing")


if __name__ == "__main__":
    print("Q anchors largest_period scaled_limit_cap scaled_window_cap")
    for Q in (2, 3, 5, 8, 16, 32, 64, 100):
        print(Q, *audit(Q, partitions(Q)))
    reject(lambda: audit(8, partitions(8)[1:]), "partition gap or overlap")
    reject(lambda: audit(8, [(F(0), F(2, 3)), (F(2, 3), F(1))]),
           "nonadjacent fractions")
    crossings()
    coupling()
    disk_constants()
    negative_paths()
    print("PASS finite diagnostics only")
