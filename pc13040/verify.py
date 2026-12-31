"""Exact checks of finite identities in the proof, using only the standard library."""
from fractions import Fraction as F
from itertools import permutations


def require(test, label):
    if not test:
        raise ValueError(label)


def reject(label, fn):
    try:
        fn()
    except ValueError as err:
        require(str(err) == label, "wrong rejection")
        print("PASS negative:", label)
    else:
        raise ValueError("accepted " + label)


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def determinant(rows):
    n = len(rows)
    total = F(0)
    for p in permutations(range(n)):
        value = F(1)
        for i, j in enumerate(p):
            value *= rows[i][j]
            if sum(j > k for k in p[i+1:]) % 2:
                value = -value
        total += value
    return total


def check_returns(h, curvature, multiplier, corrupt=False):
    # S = (phi(X)-phi(x)-1/q)^2/2 + V(phi(x)) at grid points.
    q = len(h)
    b = [v*h[(i+1) % q] for i, v in enumerate(h)]
    require(min(b) > 0, "nonpositive twist coefficient")
    a = [v*v*(2+k) for v, k in zip(h, curvature)]
    H = [[a[i] if i == j else -b[i] if (i+1) % q == j else
          -b[j] if (j+1) % q == i else F(0) for j in range(q)] for i in range(q)]
    # Differentiate the map in the straightened coordinates and change back.
    steps = []
    for i, (v, k) in enumerate(zip(h, curvature)):
        w = h[(i+1) % q]
        steps.append(((1+k)*v/w, 1/(v*w), w*k*v, w/v))
    product = F(1)
    for t in b:
        product *= t
    monodromies = []
    for i in range(q):
        mat = (F(1), F(0), F(0), F(1))
        for step in steps[i:] + steps[:i]:
            mat = multiply(step, mat)
        A, B, C, D = mat
        require(A*D-B*C == 1, "determinant")
        require(A+D >= 2, "trace below two")
        require(A+D == multiplier+1/multiplier, "multiplier")
        minor = [[H[j][k] for k in range(q) if k != i] for j in range(q) if j != i]
        if corrupt and i == 1:
            B += 1
        require(B > 0 and B*product == determinant(minor), "incorrect return entry")
        require((A+D-2)*product == determinant(H), "cyclic determinant")
        monodromies.append(mat)
    B = [m[1] for m in monodromies]
    fields = []
    for mu in [multiplier, 1/multiplier]:
        a0, b0, _, _ = monodromies[0]
        x, r = F(1), (mu-a0)/b0
        u = [x]
        for A, beta, C, D in steps:
            x, r = A*x+beta*r, C*x+D*r
            u.append(x)
        require(u[-1] == mu and min(u) > 0, "Floquet positivity")
        for i in range(q):
            prev = u[i-1] if i else u[q-1]/mu
            require(a[i]*u[i] == b[i-1]*prev+b[i]*u[i+1], "Jacobi recurrence")
        fields.append(u)
    u, v = fields
    for i in range(q):
        require(B[i] == B[0]*u[i]*v[i], "phase ratio")
        if multiplier == 1:
            require(B[i] == u[i]**2*sum(1/(b[j]*u[j]*u[j+1])
                                         for j in range(q)), "parabolic sum")
        else:
            W = b[i]*(v[i]*u[i+1]-u[i]*v[i+1])
            require(W == (multiplier-1/multiplier)/B[0], "Wronskian")
    R = (2-multiplier-1/multiplier)/4
    print("PASS q =", q, "multiplier =", multiplier, "R =", R, "K =", max(B)/min(B))


def variation_check(corrupt=False):
    # A separate polynomial model on 11 edges with fixed endpoints.
    # A(v) = sum c_i (v_{i+1} - v_i)^2 / 2 + sum l_i(v)^4
    #        + sum (v_{i+1} - v_i)^2 * (2*l_i(v) + l_i(v)^2) * c_i / 2.
    # Thus the quadratic energy uses c_i and the cubic includes mixed terms.
    n = 11
    u = [F(3+(i*i+2*i) % 7, 9) for i in range(n+1)]
    b = [F(i+2, i+1) for i in range(n)]
    c = [b[i]*u[i]*u[i+1] for i in range(n)]
    v = [F((i*5+3) % 11 + 1, 13) for i in range(n+1)]
    z = [F(i*(n-i), 25) for i in range(n+1)]
    def diff(t, i):
        return t[i+1]-t[i]
    def ell(t, i):
        return t[i]+2*t[i+1]
    def pair(t, s):
        return sum(c[i]*diff(t, i)*diff(s, i) for i in range(n))
    def cube(t):
        return 6*sum(c[i]*diff(t, i)**2*ell(t, i) for i in range(n))
    delta = [x*y for x, y in zip(u, v)]
    test = [x*y for x, y in zip(u, z)]
    direct = sum(test[i]*((b[i-1]*u[i-1]+b[i]*u[i+1])*delta[i]/u[i]
                         -b[i-1]*delta[i-1]-b[i]*delta[i+1]) for i in range(1, n))
    require(direct == pair(v, z), "mixed Hessian")
    mixed = 2*sum(c[i]*(diff(v, i)**2*ell(z, i)
                        +2*diff(v, i)*diff(z, i)*ell(v, i)) for i in range(n))
    plus = [x+y for x, y in zip(v, z)]
    minus = [x-y for x, y in zip(v, z)]
    factor = 1 if corrupt else 2
    require(cube(plus)-cube(minus)-factor*cube(z) == 6*mixed, "polarization factor")
    P = [F(0)]
    for weight in c:
        P.append(P[-1]+1/weight)
    h = [v[0]+(v[-1]-v[0])*x/P[-1] for x in P]
    e = [x-y for x, y in zip(v, h)]
    require(pair(h, z) == 0 and pair(v, e) == pair(e, e), "harmonic subtraction")
    require(max(x*x for x in e) <= P[-1]*pair(e, e), "weighted embedding")
    print("PASS mixed Hessian, cubic polarization, harmonic subtraction, weighted embedding")


def main():
    h = list(map(F, ["5/4", "1", "3/4", "1"]))
    zero = [F(0)]*4
    check_returns(h, zero, F(1))
    ratios = list(map(F, [2, 3, 4, 3]))
    k = [v+1/ratios[i-1]-2 for i, v in enumerate(ratios)]
    check_returns(h, k, F(72))
    variation_check()
    reject("nonpositive twist coefficient",
           lambda: check_returns([-h[0]]+h[1:], k, F(72)))
    reject("trace below two", lambda: check_returns(h, [F(-1, 4)]*4, F(1)))
    reject("incorrect return entry", lambda: check_returns(h, k, F(72), True))
    reject("polarization factor", lambda: variation_check(True))
    print("Finite identity checks only. No official checker or asymptotic verdict.")


if __name__ == "__main__":
    main()
