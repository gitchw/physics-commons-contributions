"""Finite diagnostics for PC-8374. Python 3.10+ standard library, no data files."""
from fractions import Fraction as F
from math import asin, cos, isclose, pi, sin, sqrt
from bisect import bisect_left


def require(ok, what):
    if not ok:
        raise AssertionError(what)


def g(q):
    return q*q-1


def step(q, p, h):
    mid = p + h*g(q)/2
    Q = q + h*mid
    return Q, mid + h*g(Q)/2


def original(q, p, h, factor=1):
    return h*h*q, h*h*(q-h*p+factor*h*h*g(q)/2)


def planar(x, y, h):
    return 2*x+x*x-h**4-y, x


def test_step():
    hits = 0
    for q in [F(-2), F(-4, 5), F(0), F(3, 4), F(1)]:
        for p in [F(-1), F(0), F(3, 7)]:
            for h in [F(1, 5), F(1, 19)]:
                Q, P = step(q, p, h)
                require(original(Q, P, h) == planar(*original(q, p, h), h),
                        'conjugacy')
                require(step(Q, P, -h) == (q, p), 'reversibility')
                # Differentiate drift and kicks independently.
                a, b = 1+h*h*q, h
                c, d = h*q+h*Q*a, 1+h*Q*b
                require(a*d-b*c == 1, 'symplectic determinant')
                hits += 1
    q, p, h = F(0), F(1), F(1, 5)
    require(original(*step(q, p, h), h, 0) != planar(*original(q, p, h, 0), h),
            'missing half kick should fail')
    print(f'PASS exact conjugacy, inverse and determinant at {hits} rational triples')
    print('PASS negative control: dropping the coordinate half kick detected')


# Polynomials in one variable, constant first.
def add(*args):
    return [sum(v[i] for v in args if i < len(v))
            for i in range(max(map(len, args)))]


def mul(a, b):
    c = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def scale(a, x):
    return [x*y for y in a]


def deriv(a):
    return [i*a[i] for i in range(1, len(a))]


def integral(a):
    return sum(F(v)/(i+1) for i, v in enumerate(a))


def flow(q, p, sign=1):
    # Expand over unit time tau, with physical time h*tau.
    # Q[j], P[j] are polynomials in tau multiplying h^j.
    # H2 = -q*p^2/6 - sign*(q^2-1)^2/24.
    Q, P = [[q]], [[p]]

    def product(a, b, k):
        return add(*(mul(a[i], b[k-i]) for i in range(k+1)))

    def primitive(a):
        return [F(0)]+[F(x)/(i+1) for i, x in enumerate(a)]

    G = []
    for j in range(4):
        G.append(add(product(Q, Q, j), [-int(j == 0)]))
        dq, dp = P[j], G[j]
        if j >= 2:
            k = j-2
            dq = add(dq, scale(product(Q, P, k), F(-1, 3)))
            dp = add(dp, scale(product(P, P, k), F(1, 6)),
                     scale(product(Q, G, k), F(sign, 6)))
        Q.append(primitive(dq))
        P.append(primitive(dp))
    return list(map(sum, Q)), list(map(sum, P))


def test_expansion():
    count = 0
    for i in range(-5, 6):
        for j in range(-4, 5):
            q, p = F(i, 3), F(j, 4)
            Q = [q, p, g(q)/2, F(0), F(0)]
            P = [p]+scale(add([g(q)-1], mul(Q, Q)), F(1, 2))[:4]
            require((Q, P) == flow(q, p), 'order four Hamiltonian jet')
            count += 1
    require(flow(F(1, 2), F(1), -1) != flow(F(1, 2), F(1)), 'wrong sign')
    print(f'PASS exact flow coefficients through h^4 at {count} rational states')
    print('PASS negative control: reversing the sign of the squared force detected')


def test_integrals():
    # Directly integrate -2 H2/p0 * dq after q = 3t^2-2.
    # In units sqrt(2), p0/sqrt(2) = 3t(1-t^2) and
    # (q^2-1)^2 = 9(1-t^2)^2 (q+1)^2.
    q, one, t2 = [-2, 0, 3], [1, 0, -1], [0, 0, 1]
    area = 36*integral(mul(t2, one))
    kinetic = 6*integral(mul(q, mul(t2, one)))
    force = F(3, 4)*integral(mul(one, mul(add(q, [1]), add(q, [1]))))
    require(area == F(24, 5) and kinetic+force == F(-2, 7), 'area coefficients')
    print(f'PASS exact lobe coefficients divided by sqrt(2): {area}, {kinetic+force}')

    # Test the mean obstruction on a graph y=v(x) under drift
    # followed by a zero-mean kick u(x)=x(1-x)(x-1/2), on one period.
    v = [0, F(1, 2), F(-1, 2)]
    X = add([0, 1], v)
    E2 = mul(mul(X, add([1], scale(X, -1))), add(X, [F(-1, 2)]))
    eta = integral(add(E2, scale(mul(deriv(v), v), -1)))
    require(eta == -integral(mul(E2, deriv(v))) != 0, 'mean obstruction')
    require(integral(mul(add(E2, [1]), deriv(X))) == 1, 'nonexact kick')
    print(f'PASS moving-frame mean identity on polynomial graph: {eta}')
    print('PASS negative control: area-preserving kick with nonzero flux detected')


R = sqrt(4/3)


def inverse(u):
    a = asin(u/R)
    phi = 2*a/3-pi/6
    return 2*sin(phi), (4/(3*R))*cos(phi)/cos(a)


def period_agm(r):
    # Factor the cubic, then use the complete elliptic integral.
    lo, hi = inverse(-r)[0], inverse(r)[0]
    outer = -lo-hi
    a, b = 1.0, sqrt((outer-hi)/(outer-lo))
    for _ in range(10):
        a, b = (a+b)/2, sqrt(a*b)
    return 2*pi*sqrt(1.5/(outer-lo))/a


def profile(r, size):
    # Composite trapezoid in the potential angle on the upper branch.
    x, density = [], []
    for j in range(size+1):
        q, dq = inverse(r*sin(pi*(j/size-0.5)))
        x.append(q)
        density.append(dq/sqrt(2))
    cdf = [0.0]
    for a, b in zip(density, density[1:]):
        cdf.append(cdf[-1]+(a+b)*pi/(2*size))
    return 2*cdf[-1], x, [val/cdf[-1] for val in cdf]


def interpolate(x, y, s):
    i = max(1, min(len(x)-1, bisect_left(x, s)))
    return y[i-1]+(y[i]-y[i-1])*(s-x[i-1])/(x[i]-x[i-1])


# Diagnostic quadrature of (15), with the angular density and its
# r derivative. Endpoints are avoided by midpoint grids.
def speed_period(r, m):
    data = []
    total = change = 0.0
    for j in range(m):
        z = (j+0.5)/m
        theta = -pi*cos(pi*z)/2
        weight = pi*pi*sin(pi*z)/(2*m)
        a = asin(r*sin(theta)/R)
        phi = 2*a/3-pi/6
        dq = (4/(3*R))*cos(phi)/cos(a)
        ddq = dq*(sin(a)/cos(a)-(2/3)*sin(phi)/cos(phi))/(R*cos(a))
        mass = weight*dq
        dm = weight*ddq*sin(theta)
        data.append((mass, total+mass/2, change+dm/2,
                     dq*sin(theta), weight*dq*r*cos(theta)))
        total += mass
        change += dm
    # Integral of |q_r J_theta - q_theta J_r| dtheta, times sqrt(2).
    value = sum(abs(qr*mass-qt*(dprev-prev*change/total))
                for mass, prev, dprev, qr, qt in data)
    return sqrt(2)*value/total, sqrt(2)*total


def coefficient(n):
    total = area = 0.0
    for i in range(n):
        angle = pi*(i+0.5)/n
        r = R*(1-cos(angle))/2
        dr = R*pi*sin(angle)/(2*n)
        speed, period = speed_period(r, 4*n)
        density = 2*r*period/(24*sqrt(2)/5)
        total += dr*sqrt(density*speed)
        area += dr*density
    return total**2/4, area


def test_numerics():
    periods = []
    for f in [0.01, 0.25, 0.5, 0.85, 0.99, 0.9999]:
        r = f*R
        t, x, z = profile(r, 4096)
        require(isclose(t, period_agm(r), rel_tol=1e-10), 'elliptic integral')
        require(not periods or t > periods[-1], 'sample twist')
        periods.append(t)
        for q in (x[0], x[-1]):
            require(abs(q-q**3/3+2/3-r*r) < 1e-12, 'inverse')
    require(abs(z[len(z)//2]-0.5) > 0.1, 'uniform angle false positive')
    print('PASS sampled periods vs elliptic AGM:', ' '.join(f'{t:.6f}' for t in periods))
    print('PASS negative control: uniform angle differs from uniform time')

    # Compare integrated quantile displacement with the independent
    # one-dimensional CDF-area formula for W1 on a finite radial step.
    a, b = 0.55*R, 0.59*R
    _, x, z = profile(a, 4096)
    _, y, w = profile(b, 4096)
    size = 16384
    quantile = cumulative = 0.0
    for i in range(size):
        v = (i+0.5)/size
        coord = y[0]+v*(y[-1]-y[0])
        quantile += abs(interpolate(z, x, v)-interpolate(w, y, v))
        u = 0.0 if coord < x[0] else 1.0 if coord > x[-1] else interpolate(x, z, coord)
        cumulative += abs(u-interpolate(y, w, coord))
    quantile *= sqrt(2)/size
    cumulative *= sqrt(2)*(y[-1]-y[0])/size
    require(abs(quantile-cumulative) < 1e-6, 'diagonal W1')
    require(abs(quantile/sqrt(2)-cumulative) > 1e-3, 'wrong geometry')
    print(f'PASS diagonal W1 by quantiles and CDF: {quantile:.7f}, {cumulative:.7f}')
    print('PASS negative control: using only the first coordinate loses sqrt(2)')

    r, dr = 0.72*R, 0.0001
    _, x, z = profile(r-dr, 4096)
    _, y, w = profile(r+dr, 4096)
    slope = sqrt(2)*sum(abs(interpolate(z, x, (i+0.5)/size)
                           - interpolate(w, y, (i+0.5)/size))
                        for i in range(size))/(2*dr*size)
    speed = speed_period(r, 2048)[0]
    require(abs(speed-slope) < 0.0001, 'conditional angular derivative')
    print(f'PASS speed at 0.72 R by derivative and finite difference: {speed:.6f}, {slope:.6f}')


if __name__ == '__main__':
    test_step()
    test_expansion()
    test_integrals()
    test_numerics()
    previous = None
    for n in (96, 192, 384):
        value, mass = coefficient(n)
        require(abs(mass-1) < 0.0002, 'normalization of area')
        if previous is not None:
            require(abs(value-previous) < 0.0003, 'grid comparison')
        previous = value
        print(f'DIAGNOSTIC radial={n} angular={4*n} mass={mass:.7f} L~{value:.7f}')
    print('Finite diagnostics only. The estimates and limits require the written proof.')
