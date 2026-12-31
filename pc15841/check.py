"""Finite cross-checks for PC-15841. Python standard library, no input or files."""
from fractions import Fraction as F
from math import comb, cos, factorial, sin, sqrt, tau


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def reject(wrong, name):
    require(not wrong, "negative control escaped: " + name)
    print("REJECT", name)


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


# A finite-order kernel analogue, on [-1/2,1/2]. Its tensor square fits
# inside the 2D unit ball. Integrate against (1-4z^2)^8 exactly.
def base(j):
    if j % 2:
        return F(0)
    return sum(F((-1)**i * comb(8, i), 2**j * (j + 2*i + 1))
               for i in range(9))


den = base(0) * base(4) - base(2)**2


def moment(j):
    return (base(4) * base(j) - base(2) * base(j+2)) / den


def weights():
    # Recover an exact quadrature from the seven Lagrange polynomials.
    nodes = [F(i, 6) for i in range(-3, 4)]
    result = []
    for a in nodes:
        poly = [F(1)]
        for c in nodes:
            if c == a:
                continue
            out = [F(0)] * (len(poly)+1)
            for i, t in enumerate(poly):
                out[i] -= c*t/(a-c)
                out[i+1] += t/(a-c)
            poly = out
        result.append((a, sum(v*moment(j) for j, v in enumerate(poly))))
    return result


def exact_checks():
    require([moment(k) for k in range(4)] == [1, 0, 0, 0], "moments")
    require(moment(4) != 0, "fourth moment should survive")
    nodes = weights()
    for i in range(7):
        require(sum(w*z**i for z, w in nodes) == moment(i), "quadrature")
    print("PASS rational signed kernel, R=4, moment(4) =", moment(4))
    reject(base(2) / base(0) == 0, "positive bump reproduces quadratics")

    # Local polynomial test, not a periodic data set. Two nonlinear shears.
    a, c = F(2, 7), F(-5, 11)
    alpha = (F(1, 5), F(-2, 9))

    def q(z):
        x, y = z
        t = x + a*y**3
        return t, y + c*t*t

    def inv(z):
        t, u = z
        y = u - c*t*t
        return t - a*y**3, y

    def f(z):
        return q(plus(inv(z), alpha))

    def v(z):
        return minus(f(z), plus(z, alpha))

    def smooth(g, z, s):
        vals = [(wx*wy, g((z[0]-s*x, z[1]-s*y)))
                for x, wx in nodes for y, wy in nodes]
        return tuple(sum(w*t[i] for w, t in vals) for i in range(2))

    # Independently expanded convolution of q. z[1]^6 gives two terms.
    def p(z, s):
        t, u = q(z)
        return t, u + c*a*a*(15*z[1]**2*s**4*moment(4)+s**6*moment(6))

    rows = []
    for z in [(F(0), F(0)), (F(1, 4), F(-1, 3)), (F(-2), F(3, 7))]:
        for s in (F(1, 2), F(1, 4), F(1, 8)):
            x = p(z, s)
            require(smooth(q, z, s) == x, "P by quadrature")
            lhs = minus(f(x), p(plus(z, alpha), s))
            averaged = smooth(lambda w: v(q(w)), z, s)
            rhs = minus(v(x), averaged)
            require(lhs == rhs, "exact defect")
            require(lhs != (0, 0), "degenerate polynomial test")
            rows.append((lhs, plus(v(x), averaged)))
    print("PASS exact two-shear defects via quadrature and direct conjugation:",
          len(rows), "nonzero cases")
    reject(all(x == y for x, y in rows), "wrong sign in the smoothed defect")

    # Check the order R and all derivatives through R on a monomial.
    for j in range(5):
        factor = F(factorial(4), factorial(4-j))
        # A nonzero quartic defect survives at order zero.
        x = F(2 if j else 0)
        errs = []
        for s in (F(1, 3), F(1, 6)):
            val = sum(w*factor*(x-s*z)**(4-j) for z, w in nodes)
            errs.append(s**j * (factor*x**(4-j) - val))
        require(errs[0] == 16*errs[1], "fourth-order scaling")
        if j == 0:
            reject(errs[0] == 32*errs[1], "fifth-order decay for a fourth-order kernel")
    print("PASS scaled derivatives of quartic smoothing error, j=0..4")


# Full torus maps. The inverse uses bisection, the forward derivative is
# analytic, and Jacobian comparisons use centered differences of iterates.
alpha = (sqrt(2)-1, sqrt(3)-1)


def qmap(z):
    x, y = z
    t = y + 0.24 * sin(tau*x)
    return x + 0.4*sin(tau*x)/tau + 0.17*sin(tau*t), t


def hmap(z):
    u, t = z
    c = u - 0.17*sin(tau*t)
    lo, hi = c - 0.1, c + 0.1
    for _ in range(60):
        x = (lo+hi)/2
        if x + 0.4*sin(tau*x)/tau < c:
            lo = x
        else:
            hi = x
    x = (lo+hi)/2
    return x, t - 0.24*sin(tau*x)


def step(z):
    return qmap(plus(hmap(z), alpha))


def iterate(z, n):
    for _ in range(n):
        z = step(z)
    return z


def jac_q(z):
    x, y = z
    a = 1 + 0.4*cos(tau*x)
    b = 0.24*tau*cos(tau*x)
    c = 0.17*tau*cos(tau*(y+0.24*sin(tau*x)))
    return (a+b*c, c, b, 1)


def det(a):
    return a[0]*a[3] - a[1]*a[2]


def invert(a):
    return tuple(x/det(a) for x in (a[3], -a[1], -a[2], a[0]))


def mul(a, b):
    return tuple(sum(a[2*i+k]*b[2*k+j] for k in range(2))
                 for i in range(2) for j in range(2))


def derivative(g, z, eps=0.000002):
    dx, dy = [minus(g(plus(z, e)), g(minus(z, e)))
              for e in ((eps, 0), (0, eps))]
    return tuple(x/(2*eps) for x in (dx[0], dy[0], dx[1], dy[1]))


def norm(z):
    return max(map(abs, z))


def transpose(a):
    return a[0], a[2], a[1], a[3]


def metric(j):
    a = invert(j)
    return tuple(v*det(j) for v in mul(transpose(a), a))


def torus_checks():
    points = [(0., 0.), (0.125, -0.375), (0.5, 0.25), (0.91, 0.61)]
    count = 0
    wrong = []
    for x in points:
        y = qmap(x)
        j = jac_q(x)
        require(norm(minus(hmap(y), x)) < 1e-12, "inverse")
        for n in (0, 1, 3, 13, 37):
            z = plus(x, tuple(n*w for w in alpha))
            jn = jac_q(z)
            require(norm(minus(iterate(y, n), qmap(z))) < 1e-10, "lift")
            direct = derivative(lambda p: iterate(p, n), y)
            factored = mul(jn, invert(j))
            require(norm(minus(direct, factored)) < 2e-6, "endpoint derivative")
            require(det(direct) > 0, "positive determinant")
            pull = mul(transpose(direct), mul(metric(jn), direct))
            expected = tuple(det(direct)*a for a in metric(j))
            require(norm(minus(pull, expected)) < 2e-5, "conformal metric")
            wrong.append(norm(minus(pull, metric(j))) < 2e-5)
            count += 1
    print("PASS variable-Jacobian torus, direct iterates vs endpoint derivatives",
          "and normalized metric:", count, "cases including n=0")
    reject(all(wrong), "dropping the scalar from the metric equation")


def relative_coordinates():
    # Exact second derivatives from samples of a quartic, offset-by-offset.
    # P(x,y)=(x+c*y^2,y), K(x,y)=A(x,y+d*x^2), including a highly
    # eccentric A and a reflection. Compare the normalized second jet of
    # K P with the chain rule in section 3. No derivatives of K P are reused.
    c, d = F(1, 10), F(-2, 7)
    def shear(z):
        x, y = z
        return x+c*y*y, y

    def mv(a, v):
        return a[0]*v[0]+a[1]*v[1], a[2]*v[0]+a[3]*v[1]

    def jets(g, z, w):
        pts = [g(plus(z, (i*w[0], i*w[1]))) for i in (-2, -1, 0, 1, 2)]
        return [tuple(sum(a*v[k] for a, v in zip(row, pts))/F(12)
                      for k in (0, 1)) for row in ((1,-8,0,8,-1), (-1,16,-30,16,-1))]

    cases = 0
    wrong = []
    for a in ((1,0,0,1), (10**9,0,0,F(1,10**9)), (0,1,1,0)):
        def composite(z):
            t, u = shear(z)
            return mv(a, (t, u+d*t*t))
        for z in ((F(0),F(0)), (F(1,2),F(-3,4))):
            v1 = jets(composite,z,(1,0))[0]
            v2 = jets(composite,z,(0,1))[0]
            inv = invert((v1[0],v2[0],v1[1],v2[1]))
            dp = F(1), 2*c*z[1], F(0), F(1)
            for w in ((1,0),(0,1),(2,-3)):
                lhs = mv(inv,jets(composite,z,w)[1])
                terms = (2*c*w[1]**2, 2*d*mv(dp,w)[0]**2)
                require(lhs == mv(invert(dp),terms), "relative Hessian")
                wrong.append(lhs == terms)
                cases += 1
    print("PASS exact relative Hessian via sampled quartic jets:", cases,
          "cases including condition number 10^18 and reflection")
    reject(all(wrong), "omitting the inverse derivative in the relative Hessian")


def boundaries():
    # Rational resonance in the second coordinate uses exact arithmetic.
    def kink(z):
        x, y = z
        return x + abs(y-round(y)), y

    for y in (F(0), F(1, 3), F(-2, 5), F(1, 2)):
        # Check that the horizontal shift commutes with the kink.
        z, shift = (F(1, 8), y), (F(9, 13), F(0))
        require(kink(plus(z, shift)) == plus(kink(z), shift), "resonance")
    e = F(1, 1000)
    reject(kink((0, e))[0]/e == kink((0, -e))[0]/(-e),
           "the resonant commuting kink has matching one-sided slopes")
    # Truncate the Liouville number beyond the tested exponents.
    beta = sum(F(1, 10**factorial(j)) for j in range(1, 8))
    for j in range(2, 7):
        m = 10**factorial(j)
        delta = abs(m*beta - round(m*beta))
        require(0 < delta <= F(2, m**j), "Liouville truncation")
    print("PASS finite Liouville truncation j=2..6 and resonant kink")
    reject(delta >= F(1, m**3), "unit-constant exponent-three lower bound on truncation")


if __name__ == "__main__":
    exact_checks()
    torus_checks()
    relative_coordinates()
    boundaries()
    print("PASS finite checks only. No machine verdict on the theorem.")
