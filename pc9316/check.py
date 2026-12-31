"""Independent consistency checks for PC-9316. Python 3, standard library only."""
import cmath
from decimal import Decimal as D, getcontext
from math import cos, exp, hypot, pi, sin, sqrt

getcontext().prec = 68


def require(test, name):
    if not test:
        raise AssertionError(name)


def direct_euler(m):
    # Positions 0,1,1+s. Solve for accelerations proportional to displacements.
    def residual(s):
        q = (D(0), D(1), 1+s)
        g = [sum(m[j]*(q[j]-x)/abs(q[j]-x)**3 for j in range(3) if i != j)
             for i, x in enumerate(q)]
        return g[2]-g[1]-s*(g[1]-g[0])

    lo, hi = D('1e-15'), D('1e15')
    require(residual(lo) < 0 < residual(hi), 'bracket')
    for _ in range(215):
        s = (lo+hi)/2
        if residual(s) > 0:
            hi = s
        else:
            lo = s
    q = (D(0), D(1), 1+s)
    delta = sum(m)-1
    com = sum(x*p for x, p in zip(q, m))/sum(m)
    r = (sum(p*(x-com)**2 for x, p in zip(q, m))/delta).sqrt()
    q = [(x-com)/r for x in q]
    potential = sum(m[i]*m[j]/abs(q[i]-q[j]) for i in range(3)
                    for j in range(i))/delta
    # Vertical field orthogonal to translations and common rotation.
    z = [(q[(i+1)%3]-q[(i+2)%3])/m[i] for i in range(3)]
    # Raw transverse force derivative in Cartesian body coordinates.
    dg = [sum(m[j]*(z[j]-z[i])/abs(q[i]-q[j])**3 for j in range(3) if j != i)
          for i in range(3)]
    rayleigh = sum(p*x*y for p, x, y in zip(m, z, dg))/sum(p*x*x for p, x in zip(m, z))
    return potential, (rayleigh+potential)/potential


def spectra():
    for power in (3, 9, 21):
        delta = D(10)**(-power)
        costs, angular, heavy = [], [], []
        for a in (D('0.5'), D('0.01'), D('1e-18'), 1-D('1e-18')):
            c = 1-a
            m = (D(1), delta*a, delta*c)
            potential, ratio = direct_euler(m)
            costs.append((potential-1/(1+delta).sqrt())/(a*c*(delta**(D(2)/3))))
            angular.append(ratio)
            heavy.append(direct_euler((m[1], m[0], m[2]))[1])
        require(max(costs) < D('2.25'), 'Euler height')
        require(max(angular) < -D('0.125') < min(heavy), 'spiral vs node')
        print(f'delta=1e-{power} max light cost={max(costs):.7f} '
              f'light H/U=[{min(angular):.7f},{max(angular):.7f}] '
              f'heavy H/U={min(heavy):.3E}..{max(heavy):.3E}')
    # Negative control for extending the planetary heavy-middle conclusion.
    _, ratio = direct_euler((D(1), D(1), D(1)))
    require(ratio < -D('0.125'), 'equal-mass spiral')
    print(f'equal masses H/U={ratio:.4f} (heavy-middle node test fails as expected)')


def cost_check():
    # Direct quadrature with u=x^2 to remove the left endpoint singularity.
    def estimate(k):
        n = 20000
        step = 1/(sqrt(k)*n)
        return step*sum(sqrt(2*(1-k*((i+0.5)*step)**2)) for i in range(n))

    out, inc = estimate(2.25), estimate(1.25)
    budget = 2.25/1.4
    require(2*out < budget < out+inc and 2.25-1.4*out < 1.25, 'budget')
    print(f'costs naive={2*out:.5f} < budget={budget:.5f} < two-stage={out+inc:.5f}')


def winding(values):
    require(all(abs(v) > 0 for v in values), 'zero on path')
    steps = [cmath.phase(y/x) for x, y in zip(values, values[1:])]
    require(max(map(abs, steps)) < pi/2, 'undersampling')
    return round(sum(steps)/(2*pi))


def topology():
    # Ratio of inner to outer Jacobi vectors. Close each small parabolic
    # passage along the positive side, and check the puncture index.
    indices = []
    for height in (-0.1, 0.1, -0.003, 0.003):
        curve = [(complex(i/1000, height))**2 for i in range(-400, 401)]
        curve.append(curve[0])
        indices.append(winding(curve))
        require(winding([z-1 for z in curve]) == 0, 'other puncture')
    require(indices == [1, -1, 1, -1], 'binary orientation')
    try:
        winding([1+0j, 0j, 1+0j])
    except AssertionError:
        pass
    else:
        raise AssertionError('collision accepted')
    print('squared passages:', indices, 'zero impact rejected')

    # Degree from the actual two-variable residual around a square.
    # shear=decay makes the two tangent lines at the match coincide.
    corners = [-1-1j, 1-1j, 1+1j, -1+1j, -1-1j]
    box = [0.17*(x+(y-x)*j/2048) for x, y in zip(corners, corners[1:])
           for j in range(2048)]
    box.append(box[0])
    degrees = []
    for shear in (0.0, 0.5, 1.5):
        def spiral(t):
            return exp(-0.5*t)*complex(cos(t)+shear*sin(t), sin(t))
        degree = winding([spiral(z.real)-spiral(z.imag).conjugate() for z in box])
        require(abs(degree) == 1, 'spiral degree')
        degrees.append(degree)
    print('reflected spiral local degrees (middle one tangent):', degrees)


def spin(d, n):
    # Numerical transport of a decaying 2-plane from f near -pi to zero.
    # Use (X,t X_t) with t=f+pi, stepping in log(t). Test against the
    # other plane by reflection at f=0. This is not interval integration.
    span = 18.0
    step = span/n
    basis = [[1., 0., (1+sqrt(1+8*d))/2, 0.],
             [0., 1., 0., (1+sqrt(1+8*(3-d)))/2]]

    def rhs(y, v):
        t = pi*exp(y)
        k = 0.5*(t/sin(t/2))**2
        x, z, p, q = v
        return [p, q, p+2*t*q+d*k*x, q-2*t*p+(3-d)*k*z]

    def inc(v, a, h):
        return [x+h*y for x, y in zip(v, a)]

    for i in range(n):
        y = -span + i*step
        for j, v in enumerate(basis):
            a = rhs(y, v)
            b = rhs(y+step/2, inc(v, a, step/2))
            c = rhs(y+step/2, inc(v, b, step/2))
            e = rhs(y+step, inc(v, c, step))
            v = inc(v, [x+2*z+2*p+q for x, z, p, q in zip(a, b, c, e)], step/6)
            if j:
                v = inc(v, basis[0], -sum(x*z for x, z in zip(v, basis[0])))
            norm = hypot(*v)
            basis[j] = [x/norm for x in v]
    v, w = basis
    return abs(4*(v[0]*w[3]-v[3]*w[0])*(v[1]*w[2]-v[2]*w[1]))


def spin_check():
    for d in (0., 0.0001, 0.01, 0.45, 1.5):
        coarse, fine = spin(d, 1800), spin(d, 3600)
        require(abs(coarse-fine) < 1e-15 + 2e-5*fine, 'mesh discrepancy')
        if d == 0:
            # X=(-cos(f/2)^4, cos(f/2)^3 sin(f/2)) is a decaying solution.
            require(fine < 1e-7, 'zero-mass degeneracy missed')
            print('spin d=0: determinant < 1e-7 (degenerate control)')
        else:
            require(fine > 1e-9, 'sampled spin near-singular')
            print(f'spin d={d:g}: absolute frame determinant {fine:.5e}')


if __name__ == '__main__':
    import collinear
    collinear.test()
    spectra()
    cost_check()
    topology()
    spin_check()
    print('PASS: auxiliary checks only. No official checker or orbit certificate.')
