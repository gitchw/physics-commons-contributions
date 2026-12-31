"""Local falsification tests. Python standard library only. No trajectory solver."""
from cmath import phase, exp
from fractions import Fraction as F
from itertools import permutations
from math import pi, log, sqrt, atan, cos, sin, isfinite


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def norm(v):
    return max(map(abs, v), default=0.0)


def close(a, b, tol, label):
    require(len(a) == len(b), label + " dimension")
    err = norm([x - y for x, y in zip(a, b)])
    require(isfinite(err) and err <= tol, (label, err, tol))
    return err


def rejected(a, b, margin, label):
    require(norm([x - y for x, y in zip(a, b)]) > margin, label)


def avg(m, x):
    return sum(a*b for a, b in zip(m, x))/sum(m)


def unit(theta):
    return complex(cos(theta), sin(theta))


def K(x):
    return -x/abs(x)**3


def forces(m, q, labels=None):
    # Evaluate once per unordered pair and distribute equal opposite forces.
    force = [0j]*len(q)
    for i in range(len(q)):
        for j in range(i):
            if labels is not None and labels[i] == labels[j]:
                continue
            force_ij = m[i]*m[j]*K(q[i]-q[j])
            force[i] += force_ij
            force[j] -= force_ij
    return [f/a for f, a in zip(force, m)]


def DK(x, v):
    return (3*x*(x.conjugate()*v).real/abs(x)**2-v)/abs(x)**3


def quad(f, a, b, n=800):
    h = (b-a)/n
    return (h/3)*(f(a)+f(b)+sum((2+2*(j % 2))*f(a+j*h) for j in range(1, n)))


def impulse():
    # A single forced center attains the impulse bound.
    close([quad(lambda t: 2*t, 0, 1)], [1], 1e-12, "one center")
    # Circular equal pair, separation R, speed sqrt(1/(2R)), over half a turn.
    for R in (0.25, 1, 81):
        w = sqrt(2/R**3)
        dv = 2*abs(quad(lambda t: forces([1, 1], [R*unit(w*t)/2,
                            -R*unit(w*t)/2])[0], 0, pi/(2*w)).imag)
        close([dv], [sqrt(2/R)], 1e-10, "circular impulse")
        require(dv <= 2/sqrt(R), "low diameter")
    # Integrate the scalar magnitude on a fast straight pass, D >> sqrt(A/R).
    # Projection bound uses monotonicity and separation, independently of dynamics.
    D, R, A = 1e4, 2.5, 4
    val = quad(lambda t: A*abs(K(D*t+1j*R)), -20*R/D, 20*R/D, 4000)
    close([val], [2*A*atan(20)/(D*R)], 1e-13, "straight pass")
    cap = 2*A/(D*R) + 2*quad(lambda z: A/(D*R), 0, 1)
    require(val < cap and val > 2*A/(D*R), "dropping projection tails")
    print("PASS  (4) singleton, circular scaling, fast pass. Reject dropped tails")


def solve(a, b):
    rows = [list(r)+[x] for r, x in zip(a, b)]
    for j in range(len(b)):
        k = max(range(j, len(b)), key=lambda i: abs(rows[i][j]))
        rows[k], rows[j] = rows[j], rows[k]
        pivot = rows[j][j]
        rows[j] = [x/pivot for x in rows[j]]
        for i in range(len(b)):
            if i != j:
                rows[i] = [x-rows[i][j]*y for x, y in zip(rows[i], rows[j])]
    return [r[-1] for r in rows]


def lap(m, s, v):
    return [sum(m[j]*(v[i]-v[j])/abs(s[i]-s[j])**3
                for j in range(len(m)) if j != i) for i in range(len(m))]


def ordered(m, k):
    n = len(m)
    s = [float(i) for i in range(n)]
    for _ in range(30):
        f = [k*x+a.real for x, a in zip(s, forces(m, s))]
        if norm(f) < 3e-14:
            break
        cols = []
        for j in range(n):
            v = [int(i == j) for i in range(n)]
            cols.append([k*x+2*y for x, y in zip(v, lap(m, s, v))])
        ds = solve(zip(*cols), f)
        damp = 1.0
        for _ in range(50):
            trial = [x-damp*y for x, y in zip(s, ds)]
            if all(a < b for a, b in zip(trial, trial[1:])):
                break
            damp /= 2
        s = trial
    close(forces(m, s), [-k*x for x in s], 1e-11, "raw ordered forces")
    close([avg(m, s)], [0], 1e-12, "ordered center")
    return s


def gap_test():
    for m in ([1], [2, 3], [1, 1, 1], [2, .5, 3, 1, 4]):
        k = 1.4
        s = ordered(m, k)
        h = 2e-5
        for j in range(len(s)-1):
            # Estimate gap matrix by differentiating the transverse Newtonian force.
            g = forces(m, [x+1j*h*(i > j) for i, x in enumerate(s)])
            col = [-(b-a).imag/h for a, b in zip(g, g[1:])]
            v = lap(m, s, [int(i > j) for i in range(len(s))])
            close(col, [b-a for a, b in zip(v, v[1:])], 5e-8, "gap operator")
            require(all(x < 0 for i, x in enumerate(col) if i != j), "gap sign")
        if len(s) > 1:
            rejected(forces(m, s), [k*x for x in s], .1, "repulsion")
    print("PASS  ordered blocks of sizes 1, 2, 3, 5 and gap signs. Reject repulsion")


def rotation():
    # Check (3) by Cartesian chords and by the raw force. No assumption that
    # separated rotating blocks can simply be superposed at finite distance.
    for m, omega in (([1], 1.), ([2, 5], -1.), ([1, 4, 2, 3], 1.3)):
        s = ordered(m, omega**2)
        def orbit(t):
            return [r*unit(.38+omega*t) for r in s]
        t, h = .65, 2e-4
        q, plus, minus = orbit(t), orbit(t+h), orbit(t-h)
        chord = [(x-y)/(2*h) for x, y in zip(plus, minus)]
        second = [(x-2*z+y)/h**2 for x, z, y in zip(plus, q, minus)]
        close(chord, [1j*omega*z for z in q], 1e-7, "velocity")
        close(second, forces(m, q), 1e-7, "internal acceleration")
        if len(m) > 1:
            rejected(chord, [-1j*omega*z for z in q], .1, "rotation direction")
            require(min(abs(x-y) for i, x in enumerate(q) for y in q[:i]) > .1,
                    "rotating gaps")
    # A zero center speed limit does not imply zero relative particle speed.
    # Sample the leading two-binary profile at two sequences of times.
    # Four unit masses, frequencies 1 and 2, equal initial phases.
    r1 = ordered([1, 1], 1)[1]
    r2 = ordered([1, 1], 4)[1]
    vel = []
    for t in (2*pi*10**6, 2*pi*10**6+pi):
        speed = (2/3)*(9*4/2)**(1/3)*t**(-1/3)
        vel.append(abs(speed+1j*(r1*unit(t)-2*r2*unit(2*t))))
    require(abs(vel[0]-vel[1]) > .9, "particle versus center")
    print("PASS  (3) singleton, binary and four-body chords. Reject flipped spin")
    print("PASS  distinguish center and particle speeds in a leading profile")


def profile(kind, scale):
    # Each block supplied as masses, scalar offsets, angle, group and A.
    t = scale**3
    if kind == "single":
        data = [([1, 1], [-1, 1], .4, 0, 0)]
        V, D = [0j], [0j]
    elif kind == "two":
        a = ordered([3, 4], 2/9)
        data = [([1, 2], [-2, 1], .37, 0, a[0]),
                ([3, 1], [-.25, .75], -.7, 0, a[1])]
        V, D = [0j], [0j]
    else:
        tri = [0j, 1+0j, unit(pi/3)]
        cen = avg([3, 1, 4], tri)
        a = [(x-cen)*(9*8/2)**(1/3) for x in tri]
        c = ordered([2, 3], 2/9)
        data = [([1, 2], [-2, 1], .51, 0, a[0]),
                ([1], [0], 0, 0, a[1]),
                ([3, 1], [-.25, .75], -.8, 0, a[2]),
                ([2], [0], 0, 1, c[0]*1j),
                ([1, 1, 1], [-.7, 0, .7], 1.2, 1, c[1]*1j),
                ([3], [0], 0, 2, 0)]
        V, D = [1j, 1, -(5+8j)/3], [1, -.5j, -(8-2.5j)/3]
    M = [sum(r[0]) for r in data]
    group = [r[3] for r in data]
    pos = [r[4] for r in data]
    W = [sum(x for x, g in zip(M, group) if g == h) for h in range(len(V))]
    B = [-a for a in forces(W, V)]
    close([avg(W, y) for y in (V, B, D)], [0]*3, 2e-14, "frame")
    y = [.2*unit(i) for i in range(len(M))]
    y = [x-avg(M, y) for x in y]
    same = [[j for j, h in enumerate(group) if h == g and j != i]
            for i, g in enumerate(group)]
    for g in range(len(V)):
        ids = [i for i, h in enumerate(group) if h == g]
        close(forces([M[i] for i in ids], [pos[i] for i in ids]),
              [-2*pos[i]/9 for i in ids], 3e-13, "parabolic balance")
    def base(i, t):
        g = group[i]
        return t*V[g]+B[g]*log(t)+D[g]+pos[i]*t**(2/3)
    C = [base(i, t)+y[i] for i in range(len(M))]
    m, q, labels, x = [], [], [], []
    for i, (mass, offsets, angle, _, _) in enumerate(data):
        for a, b in zip(mass, offsets):
            m.append(a)
            labels.append(i)
            x.append(unit(angle)*b)
            q.append(C[i]+x[-1])
    ext = forces(m, q, labels)
    def block(i, v):
        return avg(data[i][0], [z for j, z in zip(labels, v) if j == i])
    close([block(i, q) for i in range(len(M))], C, 2e-8, "particle centers")
    close([avg(m, ext)], [0], 1e-20, "action reaction")
    center = [block(i, ext) for i in range(len(M))]
    errs, tide, wrong_log, wrong_tide = [], [], [], []
    for i, g in enumerate(group):
        lin = sum(M[j]*DK(pos[i]-pos[j], y[i]-y[j]) for j in same[i])
        acc = -2*pos[i]/(9*scale**4) - B[g]/t**2
        h = .002*t
        diff = sum(w*base(i, t+j*h) for j, w in
                   [(-2,-1),(-1,16),(0,-30),(1,16),(2,-1)])/(12*h*h)
        close([diff], [acc], 3e-8/scale**4, "base second derivative")
        err = center[i]-acc-lin/t**2
        errs.append(err*scale**7)
        wrong_log.append(err*t**2-2*B[g])
    for j, i in enumerate(labels):
        lead = sum(M[k]*DK(pos[i]-pos[k], x[j]) for k in same[i])
        measured = (ext[j]-center[i])*t**2
        tide.append((measured-lead)*scale**2)
        wrong_tide.append(measured+lead)
    if kind == "mixed":
        rejected(wrong_log, [0]*len(M), .3, "log sign")
    if kind != "single":
        rejected(wrong_tide, [0]*len(m), .15, "tide sign")
    return norm(errs), norm(tide)


def centers():
    for kind in ("single", "two", "mixed"):
        rows = [profile(kind, u) for u in (16, 32, 64, 128)]
        largest = [max(col) for col in zip(*rows)]
        require(largest[0] < 12 and largest[1] < 12, (kind, rows))
        if kind == "single":
            close(largest, [0, 0], 0, "absent interactions")
        else:
            require(rows[-1][1] < 1.3*rows[-2][1], "tide error growth")
            require(rows[-1][0] < 1.3*rows[-2][0], "center error growth")
        print("PASS  (1),(2),(5),(6) %-6s max scaled remainders %.5g %.5g" %
              (kind, *largest))
    print("PASS  reject reversed log and tide signs")


def encode(s, theta, r, p, h, w, u):
    return ([unit(theta)*(a*r+b) for a, b in zip(s, w)],
            [unit(theta)*(a*(p+1j*h/r)+b) for a, b in zip(s, u)])


def coeff(m, s, x):
    return avg(m, [a*b for a, b in zip(s, x)])/avg(m, [a*a for a in s])


def decode(m, s, q, v):
    z, zd = coeff(m, s, q), coeff(m, s, v)
    n = z/abs(z)
    w = [(x-a*z)/n for x, a in zip(q, s)]
    u = [(x-a*zd)/n for x, a in zip(v, s)]
    return [phase(z), abs(z), (zd/n).real, (z.conjugate()*zd).imag, *w, *u]


def chart_rate(m, s, q, v, acc):
    # Directional derivative of inverse coordinates along (velocity, acceleration).
    h = 1e-5
    def step(t):
        return decode(m, s, [a+t*b for a, b in zip(q, v)],
                      [a+t*b for a, b in zip(v, acc)])
    return [(a-b)/(2*h) for a, b in zip(step(h), step(-h))]


def chart(m, omega, perturbed):
    s = ordered(m, omega**2)
    theta = -.43
    r, p, h = (1.12, -.13, omega+.1) if perturbed else (1, 0, omega)
    def transverse(k):
        v = [k*unit(j) for j in range(len(s))]
        return [x-avg(m, v)-a*coeff(m, s, v) for x, a in zip(v, s)]
    w = transverse(.07 if perturbed else 0)
    u = transverse(-.04j if perturbed else 0)
    q, v = encode(s, theta, r, p, h, w, u)
    close(decode(m, s, q, v), [theta, r, p, h, *w, *u], 2e-13, "chart inverse")
    acc = forces(m+[2], q+[3+4j])[:-1] if perturbed else forces(m, q)
    acc = [z-avg(m, acc) for z in acc]
    dz = chart_rate(m, s, q, v, acc)
    z = [a/unit(theta) for a in acc]
    z0 = coeff(m, s, z)
    nu = h/r**2
    dw = [b-1j*nu*a for a, b in zip(w, u)]
    du = [x-a*z0-1j*nu*b for x, a, b in zip(z, s, u)]
    target = [nu, p, h*h/r**3+z0.real, r*z0.imag, *dw, *du]
    close(dz, target, 2e-8, "rotating vector field")
    if perturbed:
        rejected([dz[2]], [-h*h/r**3+z0.real], .1, "radial sign")


def det(a):
    out = 0
    for p in permutations(range(len(a))):
        inv = sum(x > y for i, x in enumerate(p) for y in p[i+1:])
        term = (-1)**inv
        for i, j in enumerate(p):
            term *= a[i][j]
        out += term
    return out


def spectrum():
    chart([2, 1], 1.25, False)
    chart([1, 2, .5, 3], -.85, True)
    # Equal triple. Reconstruct a 4 by 4 Jacobian from raw accelerations.
    m, s = [1]*3, [-1, 0, 1]
    omega = -sqrt(1.25)
    for vec in (s, [1, -2, 1]):
        lam = coeff(m, vec, lap(m, s, vec))
        def field(w, u):
            q = [a+b*w for a, b in zip(s, vec)]
            v = [1j*omega*a+b*u for a, b in zip(s, vec)]
            acc = forces(m, q)
            a = coeff(m, vec, [b-1j*omega*c for b, c in zip(v, q)])
            b = coeff(m, vec, [c-1j*omega*d for c, d in zip(acc, v)])
            return (a.real, a.imag, b.real, b.imag)
        eps = 2e-6
        columns = []
        for w, u in ((1,0), (1j,0), (0,1), (0,1j)):
            columns.append([(x-y)/(2*eps) for x, y in
                            zip(field(eps*w, eps*u), field(-eps*w, -eps*u))])
        J = list(zip(*columns))
        k = omega**2
        for sigma in (0, 1.2, -2j, .7+1.2j):
            poly = det([[sigma*(i == j)-x for j, x in enumerate(row)]
                        for i, row in enumerate(J)])
            target = sigma**4+(2*k-lam)*sigma**2+(k+2*lam)*(k-lam)
            close([poly], [target], 2e-8, "determinant")
            if sigma == 1.2:
                rejected([poly], [target-4*k*sigma**2], 1, "missing rotation")
        if vec == s:
            close([lam], [k], 1e-14, "unreduced neutral boundary")
        else:
            require(lam > k and det(J) < 0, "transverse signs")
    print("PASS  (7)-(10) chart, raw Jacobian, neutral and saddle modes")
    print("PASS  reject radial sign and omitted rotation term")


def tidal_response():
    # Express the proposed correction using entries of an arbitrary symmetric S.
    for xx, xy, yy, omega in [(0,0,0,1), (1,0,1,-2), (2,.35,-1,1.1),
                              (-.8,.6,2,-.9)]:
        m = [1, 3]
        s = ordered(m, omega**2)
        def tide(z):
            return complex(xx*z.real+xy*z.imag, xy*z.real+yy*z.imag)
        def corr(theta):
            a = (xx+yy)/2
            l = (xx-yy)*cos(2*theta)/2+xy*sin(2*theta)
            v = xy*cos(2*theta)-(xx-yy)*sin(2*theta)/2
            return ((a-2*l/3)/omega**2, -4*v/(3*omega), l/(2*omega))
        for theta in (0, .23, -1.03):
            eps = 1e-5
            # Differentiate a forced Cartesian vector field at zero amplitude.
            def rhs(amp):
                dr, dp, dh = corr(theta)
                r, p, h = 1+amp*dr, amp*dp, omega+amp*dh
                q, v = encode(s, theta, r, p, h, [0]*2, [0]*2)
                f = [x+amp*tide(z) for x, z in zip(forces(m, q), q)]
                proj = coeff(m, s, f)/unit(theta)
                return (p, h*h/r**3+proj.real, r*proj.imag)
            rate = [(a-b)/(2*eps) for a, b in zip(rhs(eps), rhs(-eps))]
            pred = [(a-b)*omega/(2*eps) for a, b in
                    zip(corr(theta+eps), corr(theta-eps))]
            close(rate, pred, 3e-8, "forced response")
            if xy != 0 and theta == 0:
                rejected(rate, [pred[0], pred[1], -pred[2]], .05, "torque")
            # Reconstruct (13) with the unexpanded Cartesian force from a distant
            # particle, and finite-difference the time-dependent correction.
            t = 23.
            r, p, h = 1.02, -.02, omega+.013
            q, v = encode(s, theta, r, p, h, [0]*2, [0]*2)
            f = forces(m+[1], q+[8-4j])[:-1]
            f = [z-avg(m, f) for z in f]
            def transformed(dt):
                value = decode(m, s, [x+dt*y for x, y in zip(q, v)],
                               [x+dt*y for x, y in zip(v, f)])
                return [x-c/(t+dt)**2 for x, c in zip(value[1:4], corr(value[0]))]
            observed = [(x-y)/(2*eps) for x, y in
                        zip(transformed(eps), transformed(-eps))]
            z0 = coeff(m, s, f)/unit(theta)
            rate = (p, h*h/r**3+z0.real, r*z0.imag)
            b = tide(unit(theta))/unit(theta)
            c = corr(theta)
            linear = (c[1], -omega**2*c[0]+2*omega*c[2], 0.)
            expected = [x-(l+u)/t**2+2*j/t**3-vv*(h/r**2-omega)/(omega*t**2)
                        for x, l, u, j, vv in zip(rate, linear, (0,b.real,b.imag), c, pred)]
            close(observed, expected, 3e-8, "transformed derivative")
    print("PASS  (11)-(13) zero, isotropic, anisotropic, both spins. Reject torque sign")


def inverse_checks():
    # (14)-(15). Manufacture y in log time with y(0) = y'(0) = 0.
    # Check radial (H=4/9), translational (H=0) and repeated (H=-1/4) modes.
    for H in (4/9, 0., -.25):
        tau = 1.7
        def force(s):
            return (2-6*s+(2-H)*s*s)*exp(-s)
        def kernel(r, derivative):
            if H == -.25:
                # The repeated eigenvalue +1/2 belongs only to the terminal subspace.
                if r >= 0:
                    return 0
                return r*exp(.5*r) if not derivative else (1+.5*r)*exp(.5*r)
            d = sqrt(1+4*H)
            a, b = (1+d)/2, (1-d)/2
            if r >= 0:
                return -b**derivative*exp(b*r)/d if b < -1/6 else 0
            z = a**derivative*exp(a*r)
            if b >= -1/6:
                z -= b**derivative*exp(b*r)
            return z/d
        vals = []
        for k in (0, 1):
            def integrand(u):
                return kernel(-u, k)*force(tau+u)
            # One-sided kernels have different traces at zero.
            left = quad(lambda u: integrand(min(u, -1e-14)), -tau, 0)
            right = quad(lambda u: integrand(max(u, 1e-14)), 0, 52, 8000)
            vals.append(left-right)
            if k == 0:
                rejected([left+right], [tau*tau*exp(-tau)], .01, "backward sign")
        if H == -.25:
            extra = quad(lambda s: (tau-s)*exp(.5*(tau-s))*force(s), 0, tau)
            rejected([vals[0]+extra], [tau*tau*exp(-tau)], .1, "duplicate Jordan mode")
        close(vals, [tau*tau*exp(-tau), (2*tau-tau*tau)*exp(-tau)], 1e-8,
              "Euler Green inverse")
    # (16). Integrate the derivative of manufactured modes on the selected side.
    for lam in (-1., 0., 1., 2j):
        t = 3.
        def kernel(s):
            return exp(lam*(t-s))*(1-(1+lam)*(s-1))*exp(1-s)
        value = quad(kernel, 1, t) if lam == -1 else -quad(kernel, t, 45, 8000)
        close([value], [(t-1)*exp(1-t)], 1e-8, "stable or terminal inverse")
    # Exact exponent arithmetic. A bare t^(-2) forcing fails the z weight.
    for delta in (F(1,100), F(1,6), F(33,100)):
        margins = (F(7,3)-2-delta, F(8,3)-1-F(3,2), F(3,2)-1-F(1,3))
        require(min(margins) > 0 and margins[1:] == (F(1,6), F(1,6)), "margin")
    require(F(7,3)-2-F(1,3) == 0 and 2-1-F(3,2) < 0, "negative margins")
    print("PASS  (14)-(17) manufactured inverses, Jordan case, exact exponent margins")
    print("PASS  reject backward sign, duplicate Jordan mode, endpoint weight and uncorrected forcing")


if __name__ == "__main__":
    impulse()
    gap_test()
    rotation()
    centers()
    spectrum()
    tidal_response()
    inverse_checks()
    print("Local checks passed. Finite tests only. The existence proof is analytic.")
