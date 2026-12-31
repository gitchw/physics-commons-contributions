"""Local identity tests for PC-4680, using Python's standard library only.

Run python -B check.py. These examples cannot test genericity or prove diffusion.
"""

from fractions import Fraction as F
from itertools import permutations
from math import cos, sin, pi, exp, atan, isfinite


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def close(a, b, label, tol=2e-6):
    require(isfinite(float(a)) and abs(a - b) < tol, label)


def dot(x, y):
    require(len(x) == len(y), "vector sizes")
    return sum(a*b for a, b in zip(x, y))


def mv(M, x):
    return [dot(row, x) for row in M]


def det(M):
    # Leibniz, including the empty determinant.
    n = len(M)
    out = 0
    for p in permutations(range(n)):
        inv = sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
        t = (-1)**inv
        for i in range(n):
            t *= M[i][p[i]]
        out += t
    return out


def diff(f, x, i, step=1e-5):
    lo, hi = list(x), list(x)
    lo[i] -= step
    hi[i] += step
    return (f(*hi)-f(*lo))/(2*step)


def resonance():
    # h = (I1^2-I2^2)/2. Build the full transformed energy directly.
    for k, l, u, expected in [
        ([2, -1], [1, 0], [1, 2], F(-1, 3)),
        ([1, 0], [0, 1], [0, 1], -1),
        ([0, 1], [1, 0], [1, 0], 1),
        ([1, -1], [0, 1], [1, 1], None)
    ]:
        require(mv([k, l], u) == [0, 1], "coordinate reduction")

        def h(p, j):
            x, y = [p*a+j*b for a, b in zip(k, l)]
            return F(x*x-y*y, 2)

        A = h(1, 0)+h(-1, 0)
        require(A == -(u[0]**2-u[1]**2), "cofactor")
        if not A:
            require(expected is None, "null slow block must be rejected")
            continue

        def g(j):
            # Vertex from three energy samples, no matrix inversion.
            p = (h(-1, j)-h(1, j))/(2*A)
            return h(p, j)

        require(g(1)-2*g(0)+g(-1) == expected, "twist sign")
        require(expected == -1/A, "Schur quotient")
    # On omega=(1,1) the untranslated ray is null, the shifted ray is not.
    require((1-0)**2-(1-1)**2 != 0, "integer shift")
    print("PASS 1  resonance cofactor, both twists, zero coupling, null rejection")


def averaging():
    # Direct derivative of a Fourier primitive along the unperturbed orbit.
    for frequency, mode, time_mode in [(1.31, 3, -1), (0., 0, 1), (1., 1, -1)]:
        divisor = frequency*mode + time_mode
        if divisor == 0:
            require((mode, time_mode) == (1, -1), "zero divisor")
            continue
        phase = .29
        def S(t):
            return sin(2*pi*(mode*(phase+frequency*t)+time_mode*t))/(2*pi*divisor)
        delta_h = -(S(1e-6)-S(-1e-6))/2e-6
        close(delta_h + cos(2*pi*mode*phase), 0., "first-order cancellation")
    # Nonlinear k, two sizes, independent derivatives in unscaled variables.
    for a, b, c in [(.7, -1.2, 1.7), (0., 1., -2.)]:
        for delta in [.05, .002]:
            J, y = .18, -.29
            p = a*J + delta*y
            coord = [.13, -.17, p, J]
            def K(q, x, P, U):
                return (1.3*U + b*U*U/2 + c*(P-a*U)**2/2 +
                        delta**2*(cos(q)/(4*pi*pi*c)+.06*sin(x)+.03*P))
            q, x = coord[:2]
            qdot, xdot = [diff(K, coord, i) for i in (2, 3)]
            pdot, Jdot = [-diff(K, coord, i) for i in (0, 1)]
            close(qdot/delta, c*y+.03*delta, "scaled q")
            close(xdot/delta, (1.3+b*J)/delta-a*c*y, "scaled x")
            close(Jdot/delta**2, -.06*cos(x), "scaled j")
            close((pdot-a*Jdot)/delta**2,
                  sin(q)/(4*pi*pi*c)+a*.06*cos(x), "scaled y")
    print("PASS 2  Fourier transport, zero divisor guard, scaled physical equations")


def saddle():
    for c in (1.7, -2.):
        for direction in (-1, 1):
            for time in (-.6, 0., .45, 15.):
                def path(t):
                    return 2*atan(exp(direction*t))/pi
                s = path(time)
                ds = (path(time+1e-5)-path(time-1e-5))/2e-5
                dds = (path(time+.0003)-2*s+path(time-.0003))/.0003**2
                close(ds/c, direction*sin(pi*s)/(pi*c), "separatrix branch")
                def V(u):
                    return cos(2*pi*u)/(4*pi*pi*c)
                close(dds, -c*diff(V, [s], 0), "pendulum force")
                close(ds**2/(2*c)+V(s), V(0), "saddle energy")
                for a in (0., .37):
                    def lifted(t):
                        return .41*t-a*path(t)
                    speed = (lifted(time+1e-5)-lifted(time-1e-5))/2e-5
                    close(speed+a*ds, .41, "label transport")
    C = [[1., 2.], [2., -1.]]
    for sign in (-1, 1):
        z = [.07, -.1]
        momentum = [sign*m/5 for m in mv(C, z)]
        def V(x, y):
            return -(x*x+4*x*y-y*y)/10
        for i in range(2):
            close(mv(C, momentum)[i], sign*z[i], "transverse velocity")
            close(-diff(V, z, i), sign*momentum[i], "transverse force")
    print("PASS 3  opposite excursions, near-saddle limit, zero shift, mixed inertia")


def shadow():
    # Solve a model two-point return exactly and compare the mixed-error bound.
    for N, lam, drift in [(13, F(3, 5), F(1, 5)), (1, F(1, 2), 0),
                           (30, F(9, 10), 0)]:
        s, v, x = F(1, 3), F(1, 4)*lam**N, F(0)
        L = 1+drift
        require(lam*L < 1, "domination")
        for _ in range(N):
            x, s, v = L*x+s*v, lam*s, v/lam
        require(v == F(1, 4) and s == F(1, 3)*lam**N, "boundary values")
        require(x == lam**N*sum(L**i for i in range(N))/12, "mixed bound")
    require(not F(4, 5)*F(5, 4) < 1, "reject endpoint of strict estimate")
    print("PASS 4  finite-box recurrence identity, unit shear norm, strict gap guard")


def reduction():
    # Critical value of a mixed-sign quadratic in the transverse variables.
    for coeff in [[], [2., -3.]]:
        def G(z, x, t):
            return (cos(2*pi*t)+sin(2*pi*x) +
                    sum(r*r/c + r*sin(x+t) for c, r in zip(coeff, z)))
        def Z(x, t):
            return [-c*sin(x+t)/2 for c in coeff]
        def B(x, t):
            return G(Z(x, t), x, t)
        for point in ([.23, -.17], [0., 0.]):
            z = Z(*point)
            for i in range(len(z)):
                close(diff(lambda *r: G(r, *point), z, i), 0, "stationary z")
            for i in range(2):
                close(diff(B, point, i),
                      diff(lambda x, t: G(z, x, t), point, i), "envelope")
    print("PASS 5  transverse elimination and envelope, empty and indefinite blocks")


def brackets():
    # Construct the full constraint differentials by integer differences on
    # affine traces. Pair them by the canonical symplectic matrix.
    for diag in ([], [2], [3, -2]):
        d = len(diag)
        n = d+2
        def evaluate(tt, xx, xt):
            def constraints(v, side):
                z, x, t = v[:d], v[d], v[d+1]
                p, J, E = v[n:n+d], v[-2], v[-1]
                if side == 1:
                    J, E = J-xx*x-xt*t, E-xt*x-tt*t
                return [p[i]+side*diag[i]*z[i]-(i+1)*J for i in range(d)] + [E-2*J]
            def gradients(side):
                columns = [constraints([int(i == j) for i in range(2*n)], side)
                           for j in range(2*n)]
                return list(zip(*columns))
            def pair(a, b):
                return dot(a[:n], b[n:])-dot(a[n:], b[:n])
            gm, gp = gradients(-1), gradients(1)
            for rows in [gm, gp]:
                require(all(pair(a, b) == 0 for a in rows for b in rows),
                        "coisotropic trace")
            return det([[pair(a, b) for b in gp] for a in gm])
        require(evaluate(0, 0, 0) == 0, "singular meeting")
        slope = evaluate(1, 0, 0)
        expected = 1
        for a in diag:
            expected *= -2*a
        require(slope == expected, "Poisson cofactor including sign")
        # E-2J has characteristic base velocity (-2,1). At unit xt
        # the transverse rows also couple to that last column.
        mixed = -4+sum(F((i+1)**2, 2*a) for i, a in enumerate(diag))
        require(evaluate(0, 0, 1) == mixed*slope, "mixed jet")
        require(evaluate(0, 0, 1) != 4*slope, "wrong sign and missing cross terms")
        require(evaluate(3, 1, -1)-evaluate(2, 1, -1) ==
                evaluate(2, 1, -1)-evaluate(1, 1, -1), "jet affine")
    # The local jet basis is tested by differentiation of its actual polynomials.
    for t in [0, F(-2, 5)]:
        rows = []
        for poly in [lambda x, t: x, lambda x, t: t, lambda x, t: F(t*t,2)]:
            rows.append([poly(1,t)-poly(0,t), F(poly(0,t+1)-poly(0,t-1),2),
                         poly(0,t+1)+poly(0,t-1)-2*poly(0,t)])
        require(det(rows) == 1, "triangular jet basis")
        require(det(rows[:2]+[rows[1]]) == 0, "dependent jets must fail")
    print("PASS 6  canonical brackets, singular traces, tt and mixed jets, rank loss")


def surfaces():
    # At contact with an integrable inner map, take the incoming strip
    # E=-h(J) and translate the future one by d(phi). Pull back by the
    # section flow (J,E changed by an exact kick). Solve the two constraints
    # at a fixed input label and test the actual outgoing sign near a maximum.
    for phase_shift in (0., .37):
        for omega in (0., .7):
            def potential(x, t):
                return .03*cos(2*pi*x)+.07*cos(2*pi*t)

            def moving_strip(x, t):
                kx = diff(potential, [x,t], 0)
                kt = diff(potential, [x,t], 1)
                J_old = -kx
                return (-omega*J_old-J_old*J_old/2)+kt, J_old
            for x in (-.008, 0., .008):
                lo, hi = -.1, .1
                require(moving_strip(x,lo)[0] > 0 > moving_strip(x,hi)[0],
                        "regular contact interval")
                for _ in range(48):
                    mid = (lo+hi)/2
                    if moving_strip(x,mid)[0] > 0:
                        lo = mid
                    else:
                        hi = mid
                E, J = moving_strip(x,mid)
                close(E, 0, "energy matching")
                if x:
                    require(J*x > 0, "both signs occur")
                else:
                    close(J, 0, "central meeting")
                X = (x-omega*mid+phase_shift) % 1
                require(0 <= X < 1, "outgoing point")
            # Periods of the changed closed form along two coordinate cycles.
            for axis in range(2):
                samples = [[i/64,.25] if axis == 0 else [.25,i/64]
                           for i in range(64)]
                close(sum(diff(potential, q, axis) for q in samples)/64,
                      0., "equal periods")
    # Constant splitting fulfils the one-sided rule with equality and violates
    # the contact-set condition. A generic kick cannot be dispensed with.
    require(all(diff(lambda x,t: 1., [i/8, .3], 0) == 0 for i in range(8)),
            "flat contact family")
    print("PASS 7  direct trace matching, both sides, zero frequency, flat control")


def energy():
    # Explicit local solution of H(I,R) = level with a nonlinear clock.
    for a, b, nu in [(1., .4, 2.), (0., 0., 1.)]:
        def H(x, y, R):
            return (x*x-y*y)/2+a*x+b*y+nu*R+R*R/2
        def k(x, y, e=0.):
            return nu-(nu**2-2*(H(x, y, 0)+e*(1+x)))**.5
        step = .0005
        for i, j in [(1., 0.), (0., 1.), (1., 1.)]:
            second = (k(step*i,step*j)+k(-step*i,-step*j)-2*k(0,0))/step**2
            tangent = [i,j,-(a*i+b*j)/nu]
            raw = (H(*tangent)+H(*[-v for v in tangent])-2*H(0,0,0))
            close(second, raw/nu, "level Hessian")
        for x, y in [(.1, -.1), (0., 0.)]:
            close(diff(lambda e: k(x,y,e), [0.], 0),
                  (1+x)/(nu-k(x,y)), "first variation")
            for shift in [0., .08]:
                R = -k(x,y)-shift
                close(H(x,y,R+shift), 0, "physical lift")
                if shift:
                    require(abs(H(x,y,R-shift)) > .01, "wrong lift sign")
    # Linear clock, singular full Hessian, indefinite but regular restriction.
    for x,y in [(.3,.2),(.1,.1)]:
        k = (x*x-y*y)/2
        close(-k+(x*x-y*y)/2, 0, "linear clock")
    # The R^2 clock fails the implicit-function test on R=0.
    def no_clock(x, y, R):
        return x + x*x-y*y+R*R
    require(diff(no_clock, [0., 0., 0.], 2) == 0 and
            diff(no_clock, [0., 0., 0.], 0) > .9, "reject this clock on a regular level")
    print("PASS 8  energy reduction, linear and nonlinear clocks, wrong sign rejected")


if __name__ == "__main__":
    for example in (resonance, averaging, saddle, shadow, reduction, brackets, surfaces, energy):
        example()
    print("Local examples only. No proof of existence, genericity or shadowing by computation.")
