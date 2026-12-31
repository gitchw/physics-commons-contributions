"""Finite checks of PC-91645 calculations. Python standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, pi, gcd, prod


def require(ok, case):
    if not ok:
        raise ArithmeticError(case)


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def trace(a):
    return a[0][0] + a[1][1]


def det(a):
    a = [row[:] for row in a]
    value = 1
    for j in range(len(a)):
        k = max(range(j, len(a)), key=lambda i: abs(a[i][j]))
        if not a[k][j]:
            return 0
        if k != j:
            a[k], a[j] = a[j], a[k]
            value = -value
        value *= a[j][j]
        for i in range(j+1, len(a)):
            scale = a[i][j]/a[j][j]
            for r in range(j+1, len(a)):
                a[i][r] -= scale*a[j][r]
    return value


def cartesian(normals, radii, lengths):
    # From x = X - s*tau, da = n.dx/s. Thus dT = 2*rho*tau da - dx.
    a = [[1, 0], [0, 1]]
    for (x, y), rho, s in zip(normals, radii, lengths):
        k = 2*rho/s
        a = matmul([[-1-k*y*x, -k*y*y], [k*x*x, -1+k*x*y]], a)
    return a


def hessian(diag, b, sign):
    n = len(b)
    h = [[0*b[0] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        h[i][i] = diag[i]
        j = (i+1) % n
        h[i][j] = h[j][i] = -b[i]*(sign if j == 0 else 1)
    return h


def square():
    normals = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    ones = [Q(1)]*4

    def check(rho):
        a = cartesian(normals, rho, ones)
        require(det(a) == 1, "area")
        for sign in (1, -1):
            h = hessian([2*x for x in rho], ones, sign)
            require(det(h) == trace(a)-2*sign, "Hill identity")
        return a

    def mul(p, q):
        # Ascending powers of x = cos(a). All coefficients are rational.
        r = [Q(0)]*(len(p)+len(q)-1)
        for i, x in enumerate(p):
            for j, y in enumerate(q):
                r[i+j] += x*y
        return r

    def deriv(p):
        return [i*x for i, x in enumerate(p) if i]

    def val(p, x):
        return sum(c*x**i for i, c in enumerate(p))

    def radii(bump, t):
        # h(a) = 1 + t*bump(cos(a)). Differentiate before evaluation.
        first = deriv(bump)
        second = deriv(first)
        rho = []
        for x, y in normals:
            h = 1 + t*val(bump, x)
            hp = -t*y*val(first, x)
            hpp = t*(y*y*val(second, x)-x*val(first, x))
            require((h, hp) == (1, 0), "square contact and midpoint")
            rho.append(h+hpp)
        return rho

    # F = (1-cos(4a))*g/16, g = cos(a)*(1+cos(a))/2.
    # 1-cos(4a) = 8*x^2 - 8*x^4.
    factor = [0, 0, Q(1, 2), 0, Q(-1, 2)]
    g = [0, Q(1, 2), Q(1, 2)]
    bump = mul(factor, g)
    require([val(g, x) for x, y in normals] == [1, 0, 0, 0], "axis values")
    margin = 1-(Q(1, 8)+1+Q(1, 2)+Q(3, 16))/2
    require(margin == Q(3, 32), "global curvature margin")
    for t, want in [(Q(0), 2), (Q(1, 2), 6), (Q(-1, 4), 0), (Q(-1, 2), -2)]:
        rho = radii(bump, t)
        require(rho == [1+t, 1, 1, 1], "derived radii")
        a = check(rho)
        require(trace(a) == want and trace(a) == 2+8*t, "one varying curvature")
        if want == -2:
            require(trace(matmul(a, a)) == 2, "iterate versus least period")

    # Regression: ((1+cos(a))/2)^2 leaves both side axes active.
    old = mul([Q(1, 2), Q(1, 2)], [Q(1, 2), Q(1, 2)])
    require([val(old, x) for x, y in normals] == [1, Q(1, 4), 0, Q(1, 4)],
            "reject old axis values")
    bad = radii(mul(factor, old), Q(-1, 2))
    require(bad == [Q(1, 2), Q(7, 8), 1, Q(7, 8)], "old side radii")
    require(trace(check(bad)) == Q(-19, 8) != -2, "reject old trace")
    # h = 1 + (1-cos(4a))^2/256.
    flat = radii(mul(factor, factor), Q(1))
    require(Q(96, 256) < 1 and flat == ones and trace(check(flat)) == 2,
            "flat noncircle square")
    for rho in product([Q(3, 4), Q(1), Q(9, 8)], repeat=4):
        check(rho)
    print("PASS support to curvature: axes (1,0,0,0), global radius >= 3/32")
    print("PASS rejected bump at t=-1/2: radii (1/2,7/8,1,7/8), trace -19/8")
    print("PASS exact square: traces 2, 6, 0, -2 and 81 jet tuples")
    print("PASS negative controls: disk and flat noncircle square have +1")
    print("PASS trace -2: no +1 at period 4, +1 at period 8")


def unequal_gaps():
    # Rational triangle line data. Use the vertices first, independent of
    # the Hessian formulas. This is a test of finite jets only.
    vertices = [(1, -2), (1, 2), (Q(-5, 3), 0)]
    xy = [(Q(x), Q(y)) for x, y in vertices]
    normals, s = [], []
    for i, (x, y) in enumerate(xy):
        u, v = xy[(i+1) % 3]
        # These supporting lines have height one, with the table on the left.
        length = x*v-y*u
        normals.append(((v-y)/length, (x-u)/length))
        s.append(length/2)
    require(s == [Q(2), Q(5, 3), Q(5, 3)], "triangle lengths")
    sine, cot = [], []
    for i, (x, y) in enumerate(normals):
        u, v = normals[(i+1) % 3]
        sine.append(x*v-y*u)
        cot.append((x*u+y*v)/sine[-1])
    b = [s[i]*s[(i+1) % 3]/sine[i] for i in range(3)]
    for rho in product([Q(2, 3), Q(1), Q(3, 2)], repeat=3):
        tr = trace(cartesian(normals, rho, s))
        c = [2*s[i]*rho[i]-s[i]**2*(cot[i-1]+cot[i]) for i in range(3)]
        for sign in (1, -1):
            require(det(hessian(c, b, sign)) == (tr-2*sign)*prod(b),
                    "unequal angular gaps")
    print("PASS rational triangle with unequal gaps: 27 jet tuples")


def jets():
    # Cayley chart z = (1+it)/(1-it), rational sin and cos.
    def rows(t, m):
        x, y = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        c, s = Q(1), Q(0)
        r = [[Q(1)], [Q(0)], [Q(0)]]
        for k in range(1, m+1):
            c, s = c*x-s*y, s*x+c*y
            r[0].extend([c, s])
            r[1].extend([-k*s, k*c])
            r[2].extend([-k*k*c, -k*k*s])
        return r

    for l in (3, 5, 7):
        m = (3*l-1)//2
        a = [row for i in range(l) for row in rows(Q(i-2, 4), m)]
        require(det(a) != 0, "distinct contact jets")
        a[-3:] = a[:3]
        require(det(a) == 0, "duplicate contact should lose rank")
    print("PASS exact jet interpolation: 3, 5, 7 contacts; duplicates fail rank")


def winding(q):
    return (q-1)//2 if q % 2 else q//2-(1 if q % 4 == 0 else 2)


def resonance():
    for q in range(3, 10001):
        p = winding(q)
        require(gcd(p, q) == 1 and q-2*p in (1, 2, 4) and 6*p >= q,
                "winding rule")
    # Elementary rational margins for the two simple critical points.
    require(Q(1, 4)+Q(1, 20) < Q(1, 2), "derivative margin")
    require((Q(3, 4)+Q(1, 20))**2 < Q(3, 4), "curvature margin")
    print("PASS winding choices q=3..10000 and exact Fourier margins")


def solve(a, b):
    a = [row + [x] for row, x in zip(a, b)]
    n = len(b)
    for j in range(n):
        k = max(range(j, n), key=lambda i: abs(a[i][j]))
        a[k], a[j] = a[j], a[k]
        require(abs(a[j][j]) > 1e-11, "small pivot")
        a[j] = [x/a[j][j] for x in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    return [row[-1] for row in a]


def floating(q, branch):
    # Mixed harmonics, no imposed rotational symmetry. Solve the unprojected
    # midpoint equations by central-difference Newton steps. The tolerances
    # are diagnostics, not a validated root enclosure or an estimate of c.
    p = winding(q)
    terms = [(q, 0.012/q**2, 0.0), (q+1, 0.002/(q+1)**2, 0.73),
             (2*q, 0.0003/(2*q)**2, 0.47), (2*q+3, 0.0006/(2*q+3)**2, 1.17)]
    require(sum(abs(c)*(k*k-1) for k, c, _ in terms) < 1, "curvature")

    def data(a):
        h = [1+sum(c*cos(k*x+z) for k, c, z in terms) for x in a]
        hp = [-sum(k*c*sin(k*x+z) for k, c, z in terms) for x in a]
        rho = [1+sum((1-k*k)*c*cos(k*x+z) for k, c, z in terms) for x in a]
        d = [y-x for x, y in zip(a, a[1:]+[a[0]+2*pi*p])]
        require(all(0 < v < pi for v in d), "inadmissible angular gap")
        r = [(h[(i+1) % q]-h[i]*cos(v))/sin(v) for i, v in enumerate(d)]
        b = [(h[i-1]-h[i]*cos(d[i-1]))/sin(d[i-1]) for i in range(q)]
        s = [(x+y)/2 for x, y in zip(r, b)]
        return [r[i]-b[i]-2*hp[i] for i in range(q)], s, d, rho

    a = [(branch*pi+2*pi*p*i)/q for i in range(q)]
    for _ in range(9):
        err = data(a)[0]
        if max(map(abs, err)) < 1e-11:
            break
        col = []
        eps = 1e-6
        for j in range(q):
            ap, am = a[:], a[:]
            ap[j] += eps
            am[j] -= eps
            col.append([(x-y)/(2*eps) for x, y in zip(data(ap)[0], data(am)[0])])
        shift = solve([list(row) for row in zip(*col)], err)
        a = [x-y for x, y in zip(a, shift)]

    err, s, d, rho = data(a)
    require(max(map(abs, err)) < 1e-10 and min(s) > 0, "midpoints")
    c = [2*s[i]*rho[i]-s[i]**2*(cos(d[i-1])/sin(d[i-1])+cos(d[i])/sin(d[i]))
         for i in range(q)]
    b = [s[i]*s[(i+1) % q]/sin(d[i]) for i in range(q)]
    axy = cartesian([(cos(x), sin(x)) for x in a], rho, s)
    tr = trace(axy)
    require(abs(det(axy)-1) < 1e-9, "Cartesian determinant")
    for sign in (1, -1):
        ht = det(hessian(c, b, sign))/prod(b)
        require(abs(ht+2*sign-tr) < 1e-8, "independent linearizations")
    require((-2+1e-5 < tr < 2-1e-5) if branch == 0 else tr > 2+1e-5,
            "stability type")
    return tr


if __name__ == "__main__":
    square()
    unequal_gaps()
    jets()
    resonance()
    for period in (3, 4, 5, 6, 7, 8, 10, 13, 18, 25):
        lo, hi = [floating(period, b) for b in (0, 1)]
        print(f"PASS floating p/q={winding(period)}/{period}, traces {lo:.6f}, {hi:.6f}")
    print("Finite consistency checks only. The proofs are in proof.md.")
