"""Finite consistency checks only. Run with python -B check.py."""
import cmath as cm
import math as m

pi, tau = m.pi, m.tau
exp, log = cm.exp, cm.log


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def close(x, y, tol=2e-9):
    return abs(x-y) <= tol * max(1.0, abs(x), abs(y))


def orbit(c, z, n):
    a = [z]
    for _ in range(n):
        a.append(exp(a[-1])+c)
    return a


def solve_linear(rows):
    # Complex Gauss-Jordan elimination with partial pivoting.
    a = [row[:] for row in rows]
    n = len(a)
    for i in range(n):
        p = max(range(i, n), key=lambda j: abs(a[j][i]))
        a[i], a[p] = a[p], a[i]
        d = a[i][i]
        require(abs(d) > 1e-13, 'singular linearization')
        a[i] = [x/d for x in a[i]]
        for j in range(n):
            if j != i:
                f = a[j][i]
                a[j] = [x-f*y for x, y in zip(a[j], a[i])]
    return [row[-1] for row in a]


def newton5(k, s, start=None):
    # Solve five ORIGINAL cyclic equations and one complex sum equation.
    # Only rough initial guesses are used. No inverse iteration in this solve.
    v = [0j, 1, m.e, 3+1j*(tau*k-pi/2), -7-1j*tau*k, 0j] if start is None else start[:]
    for _ in range(25):
        z, c = v[:-1], v[-1]
        rows = []
        for j in range(5):
            e = exp(z[j])
            r = [0j]*7
            r[j], r[(j+1)%5], r[5] = e, -1, 1
            r[6] = z[(j+1)%5] - c - e
            rows.append(r)
        rows.append([1]*5+[0, s-sum(z)])
        if max(abs(r[-1]) for r in rows) < 1e-10:
            return v
        v = [x+d for x, d in zip(v, solve_linear(rows))]
    raise ArithmeticError('Newton did not converge')

def exact_attracting(c, z):
    ok = all(close(exp(x)+c, y) for x, y in zip(z, z[1:]+z[:1]))
    # Avoid classifying a roundoff-sized displacement from neutrality.
    return (ok and sum(x.real for x in z) < -1e-9 and
            all(abs(x-z[0]) > 1e-6 for x in z[1:]))


def chart(z, k):
    v = m.tan((z.imag-pi*k)/2)
    r = 1/(1+v*v)
    return (complex(z.real, pi*k+2*m.atan(v)),
            (-1)**k * m.exp(z.real) * complex(1-v*v, 2*v) * r)


def inspect(v, k, s):
    z, c = v[:-1], v[-1]
    require(exact_attracting(c, z), 'cycle or period')
    require(close(sum(z), s), 'sum')
    f = orbit(c, z[0], 5)
    require(max(abs(x-y) for x, y in zip(f, z+z[:1])) < 2e-8, 'forward orbit')
    # The variational equation in the original dynamical plane.
    der = 1
    for x in f[:-1]:
        der *= exp(x)
    require(close(der, exp(s)), 'derivative versus sum')
    require(close(m.prod(x-c for x in z), der), 'cyclic product')
    require(abs(der) < 1, 'attraction')
    for x in z:
        u, e = chart(x, round(x.imag/pi))
        require(close(u, x) and close(e, exp(x)), 'real chart')
    d = s-1j*tau*k
    eta = z[3]-1j*tau*k-log(d)
    require(abs(eta) < 0.5 and abs(z[0]-c) < 0.5, 'wrong branch')
    require(close(eta, log(1-(log(d)+eta+sum(z[:3])+c)/d)), 'closing log')
    require(close(z[0]-c, exp(s-sum(z[:4]))), 'closing exponential')
    # Construct an independent backwards orbit to the matching point m=1.
    u = log(log(z[3]-c)-c)
    require(close(u, exp(z[0])+c), 'matching')
    return c


def tower_tests():
    for a in (0., 0.2, 1.3):
        f = a
        for j in range(4):
            y = f
            for _ in range(j):
                y = m.log1p(y)
            require(close(y, a), 'inverse iterates')
            if j < 3:
                f = m.expm1(f)
    for c in (-1, 0, -0.31+0.4j):
        a = orbit(c, c, 4)
        b = abs(c)+3
        prev = m.inf
        for j, z in enumerate(a):
            x, y, d = abs(z), abs(z)+b, b
            for _ in range(j):
                x, y, d = map(m.log1p, (x, y, d))
            require(x <= y <= prev + 1e-12 and y-x <= d+1e-12, 'shifted growth')
            prev = y
            if j < 4:
                require(abs(a[j+1])+b <= m.expm1(abs(z)+b), 'majorant')
                t = a[j+1]-c
                require(close(t, exp(c)*exp(z-c)), 'translation')
        if c == -1:
            require(all(-1 <= x.real < 0 for x in a), 'parabolic example')
        if c == 0:
            require(x >= m.log(2)-1e-12, 'escape example')
    # A far-right target and a perturbed logarithmic inverse at the edge.
    for delta, e in ((0j, 0j), (0.2+0.1j, 0.25j), (1., -12.)):
        a, z = 0.3j, 5.5+8j
        nxt = exp(z)+a
        u = z+log(1+(e-delta)/(nxt-a))
        require(abs(u-z) < 1 and close(exp(u)+a+delta, nxt+e), 'moving log')
        x = m.expm1(7)
        h = log(x+e/12-(a+delta))
        require(abs(h-7) < 1 and close(exp(h)+a+delta, x+e/12), 'target')
    # Finite tail matching at the reference parameter and off it.
    a = orbit(0, 0, 4)
    for c in (0, 1e-6+1e-6j):
        h3 = log(a[4]-c)
        residual = orbit(c, c, 3)[3] - h3
        require(close(exp(h3)+c, a[4]), 'finite pullback')
        require((abs(residual) < 1e-10) == (c == 0), 'finite matching')
    for c, x in ((0j, 20+0j), (0.3+0.2j, 25+25j)):
        y = exp(x)+c
        require(abs(m.log1p(abs(y))-x.real) <= 2*(1+abs(c))*m.exp(-x.real),
                'log modulus comparison')
    print('PASS growth, shifts, translation, moving inverses and targets')
    print('PASS finite tail matching and log modulus comparison')


def disk_tests():
    # (18) on the tangent disk, a crossing disk and a translated disk.
    for x, r, k in ((-2., 1., 0), (-1.5, 0.9, 0), (-0.4, 0.5, 2)):
        b = x+r
        base = orbit(b, b, 4)
        for p in range(16):
            c = x+1j*tau*k + r*exp(1j*tau*p/16)
            a = orbit(c, c, 4)
            for z, u in zip(a, base):
                require(z.real <= u.real+1e-8, 'horizontal comparison')
                require(abs(z) <= abs(u)+abs(c)+abs(b)+1e-8, 'absolute bound')
        t = orbit(b+1j*tau*k, b+1j*tau*k, 4)
        require(all(close(z+1j*tau*k, u) for z, u in zip(base, t)), 'periodicity')
    for y in (-1., -0.99, -0.5, 0.1):
        # Start at the parabolic fixed point for y=-1. For the other
        # parameters take a nonnegative segment of the singular orbit.
        z = 0 if y == -1. else y
        for _ in range(100):
            if z >= 0:
                break
            z = m.exp(z)+y
        require(z >= 0, 'real segment')
        a = orbit(y, z, 3)
        for z, u in zip(a, a[1:]):
            delta = m.log1p(u.real)-z.real
            require(close(delta, m.log1p((1+y)*m.exp(-z.real))), 'real increment')
            require(-1e-9 <= delta <= (1+y)*m.exp(-z.real)+1e-9, 'increment bound')
    # The analogous nonnegative increment below -1 would be false.
    require(m.log1p(m.exp(1)-1.2)-1 < 0, 'bad real extension')
    print('PASS fixed disks, tangent and translated boundaries, real increments')
    print('REJECT extension of nonnegative increment below -1')


def boundary_tests():
    for z in (0j, -1+0.2j, 0.1+1j*pi, 0.5-2j*pi, 0.1+0.5j*pi):
        u, e = chart(z, round(z.imag/pi))
        require(close(u, z) and close(e, exp(z)), 'chart boundary')
    require(exact_attracting(-1-m.exp(-1), [-1]), 'attracting fixed point')
    require(not exact_attracting(-1, [0]), 'accepted neutral')
    require(not exact_attracting(1-m.e, [1]), 'accepted repeller')
    require(not exact_attracting(-1-m.exp(-1), [-1, -1]), 'accepted repetition')
    require(not exact_attracting(-1.1, [-1]), 'accepted broken cycle')
    require(not close(chart(1j*pi, -1)[0], 1j*pi), 'accepted wrong strip')
    print('PASS chart boundaries and fixed point')
    print('REJECT neutral, repelling, repeated, broken and wrong-strip examples')


def grid_tests():
    for D in (1000, 12345., 1e6):
        for real in (-3*D, -1e-11, -1.321*D):
            for imag in (-pi, 0, 2.41*D):
                j = max(1, m.ceil(-100*real/D))
                require(1 <= j <= 301, 'level')
                x = -j*D/100
                p0 = m.ceil((imag-D/100)/tau)
                p1 = m.floor((imag+D/100)/tau)
                require(p1-p0+1 >= D/1000, 'count')
                for p in range(p0, p1+1):
                    require(abs(complex(x-real, tau*p-imag)) < D/16, 'grid')
        require(not (abs(complex(-D/5, 0)) <= D/16), 'bad displacement')
    print('PASS lift grid including near-neutral and extreme real parts')
    print('REJECT oversized displacement')


def path_tests():
    for k in (3, 4):
        v = newton5(k, -1)
        first = inspect(v, k, -1)
        for j in range(1, 17):
            s = -1-1j*tau*j/16
            v = newton5(k, s, v)
            last = inspect(v, k, s)
        require(abs(first-last) > 1e-5 and close(exp(s), exp(-1)), 'lift spacing')
        start = newton5(k, -1)
        for cyc in (start, v):
            require(abs(orbit(cyc[-1], cyc[-1], 150)[-1]-cyc[0]) < 1e-9,
                    'singular orbit sample')
        for s in (0., 0.01):
            wrong = newton5(k, s)
            require(not exact_attracting(wrong[-1], wrong[:-1]), 'neutral edge')
        for delta in (1j, -1j, -0.5+0.5j, 0.99999+0.41j):
            s = -1+delta
            require(abs(delta) <= abs(start[4])/16, 'continuation displacement')
            v = newton5(k, s, start)
            inspect(v, k, s)
            require(abs(v[4]-start[4]) < abs(start[4])/4, 'last entry')
            require(max(abs(x-y) for x,y in zip(start[:4], v[:4])) < 1, 'tail')
        # Follow the same label over much larger changes by short steps.
        for end in (-4-1000j, -1-10000j):
            v = start
            for j in range(8, -1, -1):
                s = -1+(end+1)*2**(-j)
                v = newton5(k, s, v)
                inspect(v, k, s)
        require(abs(start[3]-1j*tau*(k+1)-log(-1-1j*tau*(k+1))) > 0.5,
                'wrong integer survived')
        print(f'PASS n=5 k={k} c(s=-1)={first.real:.7f}{first.imag:+.7f}i '
              f'c(s=-1-2pi*i)={last.real:.7f}{last.imag:+.7f}i')
    print('PASS period-five forward cycles, derivatives, matching and sampled lifts')
    print('PASS singular orbit samples after 150 steps for both lifts')
    print('REJECT neutral and repelling five-cycles, shifted logarithm labels')


if __name__ == '__main__':
    tower_tests()
    disk_tests()
    boundary_tests()
    grid_tests()
    path_tests()
    print('Finite floating-point examples only. No certification of the theorem.')
