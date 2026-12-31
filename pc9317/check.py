"""PC-9317. Finite falsification tests, Python 3.10+, standard library."""
from itertools import combinations
from math import asinh, cos, cosh, gcd, log, pi, sinh, sqrt, tan


def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def bits(n):
    while n:
        low = n & -n
        yield low
        n ^= low


def binary_rank(columns):
    basis = {}
    for v in columns:
        while v:
            lead = v.bit_length()
            if lead not in basis:
                basis[lead] = v
                break
            v ^= basis[lead]
    return len(basis)


def boundary(mask):
    return sum(1 << (mask ^ t) for t in bits(mask))


def canonical(rows):
    # Exact integer row space, using primitive rows with positive pivots.
    reduced = {}
    for raw in rows:
        row = list(raw)
        for j in sorted(reduced):
            if row[j]:
                old = reduced[j]
                row = [old[j]*x - row[j]*y for x, y in zip(row, old)]
        if not any(row):
            continue
        j = next(k for k, x in enumerate(row) if x)
        reduced[j] = row
        for k in list(reduced):
            prev = reduced[k]
            if j != k and prev[j]:
                reduced[k] = [row[j]*x - prev[j]*y for x, y in zip(prev, row)]
        for k, prev in reduced.items():
            div = gcd(*prev) * (1 if prev[k] > 0 else -1)
            reduced[k] = [x // div for x in prev]
    return tuple(tuple(reduced[j]) for j in sorted(reduced))


def check_slot_order():
    # Enumerate all decreasing class-size partitions for 2 through 20 leaves.
    def parts(size, ceiling):
        if size == 0:
            yield []
        for j in range(min(size, ceiling), 0, -1):
            for rest in parts(size-j, j):
                yield [j]+rest
    count = 0
    for n in range(2, 21):
        for sizes in parts(n, (n+1)//2):
            v = [i for i, size in enumerate(sizes) for _ in range(size)]
            order = [None]*n
            order[::2], order[1::2] = v[:(n+1)//2], v[(n+1)//2:]
            require(all(x != y for x, y in zip(order, order[1:])), "slot order")
            count += 1
    print("ordered class-size partitions checked", count)


def arrangement(name, a, collinear=False):
    # All minors of (a_i-a_j, b_i-b_j), using full coordinates.
    n, d = len(a), len(a[0])
    D = (n-1)*d - 1
    edges = list(combinations(range(n), 2))
    rows = {}
    for k, (i, j) in enumerate(edges):
        diff = sub(a[i], a[j])
        require(any(diff), "repeated velocity")
        rows[1 << k] = []
        for r, s in combinations(range(d), 2):
            row = [0]*(n*d)
            row[i*d+s], row[j*d+s] = diff[r], -diff[r]
            row[i*d+r], row[j*d+r] = -diff[s], diff[s]
            rows[1 << k].append(row)
    total = (1 << len(edges)) - 1
    spaces = {0: ()}
    depth = {0: 0}
    for mask in range(1, total+1):
        low = mask & -mask
        spaces[mask] = canonical([*spaces[mask ^ low], *rows[low]])
        depth[mask] = max(depth[mask ^ t] + (spaces[mask ^ t] != spaces[mask])
                          for t in bits(mask))
    nerve = {i for i, s in spaces.items() if len(s) < D}
    size = 2*n - 4
    top = [m for m in nerve if m.bit_count() == size]
    nxt = [boundary(m) for m in nerve if m.bit_count() == size+1]
    betti = len(top) - binary_rank(map(boundary, top)) - binary_rank(nxt)
    if collinear:
        require(D - len(spaces[total]) == n-2 and betti == 0, "line degeneration")
        print(name, "common kernel dimension", n-2, "Betti", betti)
        return
    require(len(spaces[total]) == D and depth[total] == 2*n-3, "flag length")
    require(betti > 0, "homology")
    # Independent GF(2) test of nonbounding in the edge complex itself.
    sides = sum(1 << k for k, (i, j) in enumerate(edges) if j-i in (1, n-1))

    def allowed(mask):
        if (mask & sides) == sides:
            return False
        e = [edges[t.bit_length()-1] for t in bits(mask)]
        return not any(i < r < j < s or r < i < s < j
                       for (i, j), (r, s) in combinations(e, 2))

    polygon = {i for i in spaces if allowed(i)}
    require(polygon <= nerve, "polygon containment")
    facets = [m for m in polygon if m.bit_count() == size]
    chain = sum(1 << m for m in facets)
    bd = 0
    for m in facets:
        bd ^= boundary(m)
    require(bd == 0 and binary_rank(nxt+[chain]) > binary_rank(nxt),
            "polygon cycle was a boundary")
    target = [(0, j) for j in range(1, n)] + [(j, j+1) for j in range(1, n-2)]
    prefixes, ref = {0: 1}, 0
    for edge in target:
        ref |= 1 << edges.index(edge)
        new = {}
        for m, count in prefixes.items():
            for t in bits(total ^ m):
                if (m | t) in polygon and spaces[m | t] == spaces[ref]:
                    new[m | t] = new.get(m | t, 0) + count
        prefixes = new
    require(sum(prefixes.values()) == 1, "flag multiplicity")
    # An exact generic slice and an exceptional slice. Each test covector
    # is a row combination, so it kills translations and time shift.
    full = spaces[total]
    for base in range(3, 101):
        cov = tuple(sum(base**k * v for k, v in enumerate(c)) for c in zip(*full))
        if all(len(canonical([*s, cov])) > len(s)
               for s in set(spaces.values()) if len(s) < D):
            break
    else:
        raise RuntimeError("generic slice missed a flat")
    special = spaces[1][0]
    require(canonical([*spaces[1], special]) == spaces[1], "bad slice accepted")
    print(name, "Betti", betti, "facets", len(facets), "flag count", sum(prefixes.values()))


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def sub(x, y):
    return [i-j for i, j in zip(x, y)]


def scale(x, v):
    return [v*i for i in x]


def plus(x, v, y):
    return [i+v*j for i, j in zip(x, y)]


def norm(x):
    return sqrt(dot(x, x))


def centered(m, x):
    mid = [dot(m, col)/sum(m) for col in zip(*x)]
    return [sub(row, mid) for row in x]


def inner(m, x, y):
    return sum(w*dot(u, v) for w, u, v in zip(m, x, y))


def move(b, t, a):
    return [plus(x, t, y) for x, y in zip(b, a)]


def force(m, q, variation=None):
    # Direct Newtonian RHS, or its spatial derivative in one direction.
    out = [[0.0]*len(q[0]) for _ in m]
    for i, j in combinations(range(len(m)), 2):
        x = sub(q[i], q[j])
        r = norm(x)
        z = x
        if variation is not None:
            dx = sub(variation[i], variation[j])
            z = plus(dx, -3*dot(x, dx)/r**2, x)
        out[i] = plus(out[i], -m[j]/r**3, z)
        out[j] = plus(out[j], m[i]/r**3, z)
    return out


def gauss(count):
    for i in range(1, count+1):
        x = cos(pi*(i-0.25)/(count+0.5))
        for _ in range(15):
            u, v = 1.0, x
            for k in range(2, count+1):
                u, v = v, ((2*k-1)*x*v - (k-1)*u)/k
            deriv = count*(u-x*v)/(1-x*x)
            step = v/deriv
            x -= step
            if abs(step) < 2e-15:
                break
        t = tan(x*pi/2)
        yield t, pi*(1+t*t)/((1-x*x)*deriv**2)


QUAD = list(gauss(160))


def impulse(m, a, b):
    out = [scale(x, 0.0) for x in b]
    for t, weight in QUAD:
        out = move(out, weight, force(m, move(b, t, a)))
    return out


def master(m, a, b):
    g, mass = 0.0, 0.0
    for i, j in combinations(range(len(m)), 2):
        x, v = sub(b[i], b[j]), sub(a[i], a[j])
        if norm(v) < 1e-12:
            raise ValueError("equal velocities")
        p = plus(x, -dot(x, v)/dot(v, v), v)
        if norm(p) < 1e-11:
            raise ValueError("straight line collision")
        w = 2*m[i]*m[j]/norm(v)
        g, mass = g + w*log(norm(p)), mass+w
    return g, mass


def check_impulse(label, m, raw_a, raw_b):
    a, b = centered(m, raw_a), centered(m, raw_b)
    b = move(b, -inner(m, a, b)/inner(m, a, a), a)
    z = centered(m, [[(i+2)**(j+1) % 7 for j in range(len(a[0]))] for i in range(len(a))])
    z = move(z, -inner(m, a, z)/inner(m, a, a), a)
    g, mass = master(m, a, b)
    I = impulse(m, a, b)
    eps = 1e-5
    diff = (master(m, a, move(b, eps, z))[0] -
            master(m, a, move(b, -eps, z))[0])/(2*eps)
    require(abs(inner(m, a, I)) < 1e-7, "energy tangency")
    require(abs(diff+inner(m, z, I)) < 1e-6, "force vs log derivative")
    require(abs(inner(m, b, I)+mass) < 1e-7, "radial impulse")
    for rho in [0.002, 1.0, 3.0]:
        scaled = [scale(row, rho) for row in b]
        require(abs(master(m, a, scaled)[0]-g-mass*log(rho)) < 1e-10,
                "radial rescaling")
    # Check chart and scaling of the acceleration at a physical time.
    h2 = inner(m, a, a)
    for lam in (0.0, 0.001, 0.025):
        v = move([scale(x, sqrt(1-lam**2*inner(m, I, I)/h2)) for x in a], lam, I)
        require(abs(inner(m, v, v)-h2) < 1e-10, "wrong energy in chart")
        sep = min(norm(sub(x, y)) for x, y in combinations(v, 2))
        require(sep > 1e-4, "future speed coincidence")
        if lam:
            X = move(b, 0.36, a)
            lhs = force(m, [scale(x, 1/lam) for x in X])
            rhs = [scale(x, lam*lam) for x in force(m, X)]
            require(max(norm(sub(x, y)) for x, y in zip(lhs, rhs)) < 1e-11, "scaling")
    print(label, "impulse, radial identity, chart and scaling PASS")


def second(m, u, x):
    # Independent primitive for arbitrary longitudinal offsets x and
    # transverse offsets u, with a_i = (u_i,0). For each pair, integrate
    # its free force twice, fixing the past logarithmic constant.
    a, b = [[v, 0] for v in u], [[z, v] for z, v in zip(x, u)]
    out = [[0., 0.] for _ in m]
    for t, weight in QUAD:
        Q = [[0., 0.] for _ in m]
        for i, j in combinations(range(len(m)), 2):
            du = u[i]-u[j]
            tau = t+(x[i]-x[j])/du
            h = sqrt(1+tau*tau)
            primitive = [(asinh(tau)+log(2)), -(h+tau)]
            Q[i] = plus(Q[i], m[j]*du/abs(du)**3, primitive)
            Q[j] = plus(Q[j], -m[i]*du/abs(du)**3, primitive)
        out = move(out, weight, force(m, move(b, t, a), Q))
    return out


def collinear_case(name, m, speeds, variation):
    u = [v-dot(m, speeds)/sum(m) for v in speeds]
    x = [z-dot(m, variation)/sum(m) for z in variation]
    x = plus(x, -dot(m, [v*z for v, z in zip(u, x)])/dot(m, [v*v for v in u]), u)
    a = [[v, 0, 0] for v in u]
    b = [[0, v, 0] for v in u]
    # The same force integral along f, normal to f, and longitudinally.
    eps = 1e-5
    for axis in (0, 1, 2):
        direction = [[v if k == axis else 0 for k in range(3)] for v in x]
        pos = impulse(m, a, move(b, eps, direction))
        neg = impulse(m, a, move(b, -eps, direction))
        val = inner(m, direction, move(pos, -1, neg))/(2*eps)
        expected = [0, 1, -1][axis] * sum(
            2*m[i]*m[j]*(x[i]-x[j])**2/abs(u[i]-u[j])**3
            for i, j in combinations(range(len(u)), 2))
        require(abs(val-expected) < 1e-6*(1+abs(expected)), "transverse Hessian")
    # Test the order-two energy identity using the original force integral.
    z = [0.]*len(u)
    J = second(m, u, z)
    I = impulse(m, [r[:2] for r in a], [r[:2] for r in b])
    require(abs(2*inner(m, [r[:2] for r in a], J)+inner(m, I, I)) < 2e-6,
            "order two energy balance")
    for test, degenerate in [(x, False), (u, True)]:
        plus_J = second(m, u, scale(test, eps))
        minus_J = second(m, u, scale(test, -eps))
        raw = sum(w*y*(r[0]-s[0]) for w, y, r, s in
                  zip(m, test, plus_J, minus_J))/(2*eps)
        triple = 0.
        for i, j, k in combinations(sorted(range(len(u)), key=u.__getitem__), 3):
            p, r = u[j]-u[i], u[k]-u[j]
            gap = (test[j]-test[i])/p - (test[k]-test[j])/r
            triple += (pi/2*m[i]*m[j]*m[k]*gap**2 *
                       (p**4+r**4-(p+r)**4)/(p*p*r*r*(p+r)**4))
        require(abs(raw-triple) < 1e-6*(1+abs(triple)), "independent second variation")
        if degenerate:
            require(triple == 0 and abs(raw) < 1e-6, "time translation not null")
        else:
            require(raw < -1e-3 and abs(raw-2*triple) > 1e-3, "wrong factor accepted")
            print(name, "quadrature %.6f triple %.6f" % (raw, triple))
    print(name, "null time shift, transverse signs and order-two energy PASS")


def flat_limit():
    # Equal-mass 3-body beam. u is in two kernels and perpendicular to b.
    a = [[0, 0], [1, 0], [0, 1]]
    m = [1, 1, 1]
    a = centered(m, a)
    b = [[-v[1], v[0]] for v in a]
    u = centered(m, [[0, 0], [1, 0], [0, -1]])
    b = move(b, -inner(m, u, b)/inner(m, u, u), u)
    # Two incident edge kernels contain u. The remaining weight is sqrt(2).
    require(abs(inner(m, u, a))+abs(inner(m, u, b)) < 1e-12, "slice direction")
    R = 1e5
    for delta, expected in [(0., sqrt(2)), (0.125, 4+sqrt(2))]:
        w = move(u, delta, b)
        o = move(b, -inner(m, w, b)/inner(m, w, w), w)
        M = master(m, a, b)[1]
        o = [scale(v, M/sqrt(inner(m, o, o))) for v in o]
        w = [scale(v, 1/sqrt(inner(m, w, w))) for v in w]
        slope = (master(m, a, move(o, R+1, w))[0] -
                 master(m, a, move(o, R-1, w))[0])/2
        require(abs(R*slope - expected) < 0.005, "large radius directional derivative")
    print("flat and generic directions at large radius PASS")


def kepler(name, shape, kappa):
    # Two independent exact motions. Complex multiplication acts on every
    # particle. The hyperbolic anomaly parameter H is not physical time.
    m = [1., 1., 1.]
    def embed(z):
        return [[(z*w).real, (z*w).imag] for w in shape]

    def mismatch(x, y):
        return max(norm(sub(p, q)) for p, q in zip(x, y))

    radius = 1.4
    a = embed(1)
    b = embed(-1j*radius)
    base_force = force(m, a)
    require(mismatch(base_force, embed(-kappa)) < 1e-12, "central configuration")
    I = impulse(m, a, b)
    J = embed(-2*kappa*kappa/radius**2)
    for lam in [0., 0.001, 0.08]:
        mu = lam*kappa
        g = sqrt(mu*mu+radius*radius)
        rot = (mu-1j*radius)/g
        shift = mu*(1-log(2/g))
        v = rot*(-mu+1j*radius)/g
        c = rot*g + (mu*log(2/g)-shift)*v
        reduced = c-v*c.real/v.real
        require(abs(reduced+1j*radius/v.real) < 1e-12, "outgoing offset")
        require(abs(abs(v)-1) < 1e-12, "endpoint energy")
        if lam <= 0.001:
            estimate = move(move(a, lam, I), lam**2, J)
            require(mismatch(embed(v), estimate) < 4e-9, "second order expansion")
        for H in [-15., -0.4, 0., 0.9, 15.]:
            sh, ch = sinh(H), cosh(H)
            t = g*sh - mu*H + shift
            dt = g*ch - mu
            z = rot*(g-mu*ch+1j*radius*sh)
            dz = rot*(-mu*sh+1j*radius*ch)
            ddz = rot*(-mu*ch+1j*radius*sh)
            accel = ddz/dt**2 - dz*g*sh/dt**3
            require(mismatch(embed(accel), [scale(x, lam) for x in force(m, embed(z))])
                    < 2e-12, "exact orbit failed Newton equation")
            require(abs(z) >= g-mu-1e-12, "distance minimum")
            if abs(H) == 15:
                velocity, offset, sign = ((1, -1j*radius, 1) if H < 0 else (v, c, -1))
                asymptote = velocity*t + offset - sign*mu*velocity*log(abs(t))
                require(abs(z-asymptote) < 5e-6, "logarithmic displacement")
                require(abs(dz/dt-velocity+sign*mu*velocity/t) < 2e-11, "velocity tail")
                if lam == 0.08:
                    require(abs(z-velocity*t-offset) > 0.1, "absent log accepted")
    print(name, "exact hyperbola, both logarithmic tails, zero coupling PASS")


def one_form():
    # Test the nonconstant differential term in the asymptotic period
    # calculation using a tangential variation of the velocity.
    m = [1, 2, 3]
    for raw, rotation in [([(1, 0), (0, 1), (0, 0)], False),
                        ([(0, 0), (1, 0), (2, 0)], True)]:
        v = centered(m, raw)
        z = centered(m, [[0, 1], [0, -2], [1, 0]])
        z = move(z, -inner(m, v, z)/inner(m, v, v), v)
        if rotation:
            z = [[-x[1], x[0]] for x in v]
        delta = 1e-5
        df = move(force(m, move(v, delta, z)), -1, force(m, move(v, -delta, z)))
        dU = inner(m, force(m, v), z)
        require((abs(dU) < 1e-10) == rotation, "test variation")
        require(abs(inner(m, v, df)/(2*delta)+2*dU) < 1e-7, "homogeneity sign")
        t, lam = 1300., 0.031
        g = force(m, v)
        vel = move(v, -lam/t, g)
        dx = move([scale(row, t) for row in z], -lam*log(t)/(2*delta), df)
        # Keep the finite-t product of the two subleading terms.
        pred = lam*(2*log(t)-1)*dU + lam**2*log(t)*inner(m, g, df)/(2*delta*t)
        require(abs(inner(m, vel, dx)-pred) < 1e-7, "asymptotic one-form")
    print("one-form coefficient, ordinary and zero differential PASS")


def run():
    kepler("Euler", [-1, 0, 1], 1.25)
    kepler("Lagrange", [1, (-1+1j*sqrt(3))/2, (-1-1j*sqrt(3))/2], 1/sqrt(3))
    one_form()
    check_slot_order()
    arrangement("triangle", [(0, 0), (2, 1), (0, 2)])
    arrangement("spatial simplex", [(0, 0, 0), (2, 0, 0), (0, 1, 0), (0, 0, 1)])
    arrangement("mixed five", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (3, 0, 0), (0, 0, 1)])
    arrangement("coplanar with triples", [(0, 0, 0), (2, 0, 0), (0, 2, 0), (1, 0, 0), (0, 1, 0)])
    arrangement("four on a line", [(0, 1), (0, 0), (1, 0), (2, 0), (3, 0)])
    arrangement("4D simplex", [(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0),
                               (0, 0, 1, 0), (0, 0, 0, 1)])
    arrangement("line", [(0, 0), (1, 0), (3, 0), (6, 0)], True)
    flat_limit()
    check_impulse("spatial", [1, 2, 1, 3],
                  [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
                  [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 2)])
    check_impulse("line", [1, 2, 1], [(-2, 0), (0, 0), (1, 0)],
                  [(0, -2), (0, 0), (0, 1)])
    collinear_case("three", [1, 1, 1], [-1, 0, 1], [1, -2, 1])
    collinear_case("four", [1, 2, 1, 3], [2, -3, -1, 4], [2, -1, 1, 3])
    for bad_a, expected in [([(0, 0), (0, 0), (0, 2)], "equal velocities"),
                            ([(0, 0), (1, 0), (0, 2)], "straight line collision")]:
        try:
            master([1, 1, 1], bad_a, [(0, 0), (1, 0), (2, 1)])
        except ValueError as exc:
            require(str(exc) == expected, "wrong rejection")
        else:
            raise RuntimeError("invalid data accepted")
    print("NEGATIVE: coinciding velocities and zero pair impact rejected")
    print("NEGATIVE: exceptional slice and doubled triple coefficient detected")
    print("PASS finite checks only")


if __name__ == "__main__":
    run()
