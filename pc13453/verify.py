"""Exact checks of examples and proof identities. No numerical inference."""

from fractions import Fraction as F


def require(ok):
    if not ok:
        raise AssertionError("check failed")


def rotate(u, v):
    return (u[0]*v[0] - u[1]*v[1], u[0]*v[1] + u[1]*v[0])


def unit(t):
    return ((1-t*t)/(1+t*t), 2*t/(1+t*t))


def image(u):
    a, b = u
    return (7 + 2*a + b, -4 + a + 3*b)


def normal(u):
    a, b = u
    return (3*a - b, 2*b - a)


def sub(x, y):
    return (x[0]-y[0], x[1]-y[1])


def dot(x, y):
    return x[0]*y[0] + x[1]*y[1]


def det(x, y):
    return x[0]*y[1] - x[1]*y[0]


def momentum(u, y):
    return dot(normal(u), sub(y, (7, -4))) / 5


def ellipses():
    u = unit(F(-3, 7))
    x = image(u)
    for t in [F(1, 101), F(1, 2), F(1), F(2), F(101)]:
        step = unit(t)
        v = rotate(u, step)
        w = rotate(v, step)
        y, z = image(v), image(w)
        require(det(normal(u), normal(v)) > 0)
        require(det(normal(v), normal(w)) > 0)
        require(det(normal(v), normal(u)) < 0)
        require(dot(normal(v), sub(z, x)) == 0 and x != z)
        require(dot(normal(v), sub((z[0]+normal(v)[0],
                                    z[1]+normal(v)[1]), x)) != 0)
        p = momentum(u, y)
        require(p == step[0] == momentum(v, x) == momentum(v, z))
        # A rational invariant with poles at both excluded ends.
        require(1/(1-p*p) == 1/(step[1]*step[1]))
    for v in (u, (-u[0], -u[1])):
        require(det(normal(u), normal(v)) == 0)
        require(momentum(u, image(v))**2 == 1)
    print("PASS  ellipse, orientation, chord, two excluded ends and perturbed chord")


# Sparse polynomials with integer exponents and exact rational coefficients.
def mul(a, b):
    result = {}
    for i, x in a.items():
        for j, y in b.items():
            result[i+j] = result.get(i+j, F(0)) + x*y
    return {i: v for i, v in result.items() if v}


def power(a, n):
    result = {0: F(1)}
    for _ in range(n):
        result = mul(result, a)
    return result


def reciprocal(a):
    shift = min(a) + max(a)
    return {shift-i: x for i, x in a.items()} == a


def diagonal():
    # Graph f(v) = v^2 + v^3 at v = 0.
    f = {2: F(1), 3: F(1)}
    reverse = {i: (i-1)*x for i, x in f.items()}
    for m in (1, 2, 5):
        forward = power(f, m)
        for slope in (-m, m):
            back = mul({0: F(1), 1: F(slope)}, power(reverse, m))
            agrees = all(forward.get(i, 0) == back.get(i, 0)
                         for i in range(2*m + 2))
            require(agrees == (slope == -m))
    print("PASS  diagonal coefficient and deliberately reversed sign")


def finite_branches():
    for a, b in [(2, 3), (3, 4), (3, 5), (5, 9)]:
        beta, d = F(b, a), b-a
        w = {b: F(1), a: -beta, 0: beta-1}
        shifted = {b: F(1), a: -beta}
        for n in (1, 2, 4):
            for r in range(n+1):
                g = mul(power(shifted, r), power(w, n-r))
                lo, hi = min(g), max(g)
                require((lo, hi) == (a*r, b*n))
                require(g[hi-d]/g[hi] == -n*beta)
                require(g.get(lo+d, F(0))/g[lo] == -r/beta)
                require(not reciprocal(g))
    # At b = 2a the two gaps can coincide. The contradiction must stop.
    for a in (1, 2, 3):
        require(reciprocal(power({2*a: F(1), a: F(-2), 0: F(1)}, 3)))
    print("PASS  subquadratic obstruction and quadratic contact control")


def infinity():
    for p, q in [(1, 1), (2, 2), (2, 1), (1, 3), (3, 2)]:
        for n in (1, 2, 5):
            g = power({p: F(q), -q: F(p), 0: F(-1)}, n)
            require(g[max(g)] == q**n and g[min(g)] == p**n)
            require(reciprocal(g) == (p == q))
    print("PASS  Laurent symmetry with equal and unequal exponents")


if __name__ == "__main__":
    ellipses()
    diagonal()
    finite_branches()
    infinity()
    print("These finite checks supplement the proof. No official checker applies.")
