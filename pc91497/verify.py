"""Independent finite checks for PC-91497. Python standard library only."""
from fractions import Fraction as Q
from math import comb, cos, pi, sqrt


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def reject(condition, label):
    check(not condition, "unexpected acceptance of " + label)
    print("REJECT", label)


def moments(t):
    w = (1-t)/(3-t)
    a = 1-t*t
    mu = Q(4, 3)*(1-(1-t)*w)
    b = w*a/2
    var = w*(1-w)*(1-t)**2
    d = w*((3+t*t)/4-4*t*(Q(1, 4)+a/20-a*a/180))
    f = (2*var+b-2*d)/mu**2
    n = (4*b+2*d)/mu**2
    return mu, b, d, f, n


def phi(f, n):
    v = Q(1, 8)+f
    return v*v/(v+Q(8, 49)*n)-Q(1, 8)


def single():
    # With common denominator (2-t)^4 (1+t)^4, both sides of
    # (10) have degree at most 14 after clearing denominators.
    # Distinct rational evaluations therefore test identities exactly.
    p = [36225, -27180, -101784, 169824, -74633, -18596,
         37220, -22112, 7448, -1568, 196]
    for i in range(-8, 9):
        t = Q(i, 9)
        mu, b, d, f, n = moments(t)
        check(mu == Q(4, 3)*(1+t)*(2-t)/(3-t), "mean")
        base = (1-t)**2
        check(80*(2-t)**2*(1+t)*f == base*(45+3*t-16*t*t+6*t**3-2*t**4),
              "lower f identity")
        g = f+8*f*f-Q(8, 49)*n
        check(39200*(2-t)**4*(1+t)**2*g == base*sum(v*t**j for j, v in enumerate(p)),
              "normalized polynomial identity")
        w = (1-t)/(3-t)
        tan = w*((3+t*t)/4-t-t*(1-t*t)/4)
        ft = (2*w*(1-w)*(1-t)**2+b-2*tan)/mu**2
        check(ft == 9*base/(32*(2-t)), "tangent identity")
    coeff = [sum(Q(comb(i, j), comb(10, j))*p[j] for j in range(i+1))
             for i in range(11)]
    check(min(coeff) == 4722, "positive Bernstein coefficients")
    check(1+8*Q(9, 64)+Q(64, 49)*Q(7, 6)*Q(9, 8)**2 < 5, "denominator")
    check(Q(min(coeff), 39200*16*5) > Q(1, 1000), "uniform single-cut result")
    check(Q(9, 64) > Q(4, 49), "deep cuts")
    check((Q(1, 3)-Q(1, 4))/2+Q(1, 120) == Q(1, 20), "secant")
    check((Q(1, 3)-Q(1, 2)+Q(1, 5))/6 == Q(1, 180), "secant correction")
    check((Q(1, 2)-Q(1, 4))/4 == Q(1, 16), "tangent")
    print("single-cut identities PASS, Bernstein minimum", min(coeff))
    reject(min(coeff) >= 5000, "inflated Bernstein minimum")
    reject(Q(9, 64) >= Q(1, 6), "inflated uniform deep-cut certificate 1/6")


def panels():
    t = Q(4, 5)
    check(8*(Q(1, 10)-(1-t*t)/90) == Q(96, 125), "parallel slope")
    check(2*(1-t*t)/(4-2*(1-t)**2) == Q(9, 49), "area")
    check(57*Q(96, 125)-92/(1+t)**2 > 0, "parallel derivative")
    coef = (17+160*(1-t)/(1+t)-57*((3-t)/(1+t)-Q(96, 125)*t))/49
    check(coef == Q(106, 39375) > 0, "parallel coefficient")
    print("parallel-cut coefficient", coef)
    total = Q(0)
    t = Q(49, 50)
    a = 2*(1-t*t)/3
    check(a == Q(33, 1250), "weighted radial mean")
    for i, n in enumerate([1885, 2582, 3567, 4668, 5818, 6989, 8158, 9218]):
        l, r = Q(i, 8), Q(i+1, 8)

        def moment(j):
            return (r**(j+3)-l**(j+3))/(j+3)-(r**(j+5)-l**(j+5))/(j+5)

        m, u, v = map(moment, range(3))
        rad = a+(1-a)*v/m
        top = Q(n, 10000)
        check((top-Q(1, 10000))**2 < rad < top**2, "square-root enclosure")
        total += m/(top+u/m)
    check(total > Q(59, 500), "eight-panel bound")
    r = (3-t)/(1+t)-8*t*Q(59, 500)
    check(r < Q(1, 10), "ratio bound")
    check(1-Q(8, 49)*Q(14, 3) == Q(5, 21), "B factor")
    check(2+Q(8, 49)*14 == Q(30, 7), "D factor")
    check(Q(5, 21)-Q(30, 7)/20 == Q(1, 42), "general coefficient")
    print("eight-panel sum > 59/500, ratio bound", r, "coefficient 1/42")
    reject(total >= Q(119, 1000), "overstated eight-panel sum")
    reject((3-Q(4, 5))/(1+Q(4, 5))-8*Q(4, 5)*Q(59, 500) < Q(1, 10),
           "extend shallow ratio certificate to offset 4/5")


def transfer():
    for m, cap in [(10, 300), (4, 50)]:
        c = int(m == 10)
        check(2*(20*c+3*m)+(12*c+m)+5*(14*c+m) <= cap, "transfer error")
    t = Q(1, 2)
    mu, b, du, f0, n0 = moments(t)
    check(mu == Q(6, 5) and b == Q(3, 40) and du <= Q(1, 20), "half cut")
    d = Q(1, 10**6)
    check(4*(32+20+4*(28+64*d)) <= 668, "cross coefficient")
    nu = 4*(b+26*d)+2*(Q(1, 20)+28*d)+668*d
    check(nu == Q(2, 5)+828*d, "mirror transfer")
    check(nu/((1-d*d)**3*mu)**2 < Q(28, 100), "transferred ratio")
    check((f0+Q(9, 8))*(1-d*d)**6 > Q(39, 1000)+Q(9, 8), "lower f")
    check((Q(3, 64)+Q(9, 8))/(1-d*d)**6 < Q(1, 20)+Q(9, 8), "upper f")
    check((1-2*d*d)**2+(Q(1, 2)-2*d*d)**2 > 1, "asymmetry")
    g = phi(Q(39, 1000), Q(28, 100))
    check(g == Q(1193, 367000) > Q(3, 1000), "explicit gap")
    print("half cut Z lower", g, "f in (39/1000, 1/20)")
    reject(phi(Q(39, 1000), Q(32, 100)) > Q(3, 1000), "weakened mirror test")


def directions():
    # Independent bisection of the Cartesian unit-sphere exit.
    # Disk point (r,0,h), direction (+/-s,0,-c).
    def exit_by_test(r, h, s, c):
        lo, hi = 0.0, 3.0
        for _ in range(60):
            t = (lo+hi)/2
            if (r+t*s)**2+(h-t*c)**2 <= 1:
                lo = t
            else:
                hi = t
        return (lo+hi)/2

    count = 0
    for h in (-0.8, -0.5, 0.0, 0.5, 0.8, 0.98):
        for frac in (0.1, 0.35, 0.7, 0.98):
            r = frac*sqrt(1-h*h)
            for c in (0.01, 0.25, 0.6, 0.9, 0.999):
                s = sqrt(1-c*c)
                v = r*s
                diff = exit_by_test(r, h, s, c)-exit_by_test(r, h, -s, c)
                a = 1-r*r-h*h
                root = -4*h*c*v/(sqrt(a+(h*c+v)**2)+sqrt(a+(h*c-v)**2))
                check(abs(diff-(-2*v+root)) < 1e-12, "signed mirror identity")
                check(abs(diff) <= 4*v+1e-12, "absolute mirror bound")
                check(abs(diff-root) > 1e-5, "dropped linear term undetected")
                count += 1
    # Central disk with a rational exact reference value.
    check(exit_by_test(0.5, 0, 0.8, 0.6) > 0, "inward direction")
    diff = exit_by_test(0.5, 0, 0.8, 0.6)-exit_by_test(0.5, 0, -0.8, 0.6)
    check(abs(diff+0.8) < 1e-12, "central-disk reference")
    print("Cartesian bisection on negative, zero and positive offsets PASS", count)
    reject(abs(diff) < 1e-10, "root difference alone at h=0 (actual difference -4/5)")


def perpendicular():
    # Two disjoint caps x_1 > t and x_2 > t. Prescribe endpoints
    # inside their disks and intersect by bisection of set membership.
    t = 0.98
    count = 0

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def exit_test(x, u, clipped):
        lo, hi = 0.0, 3.0
        for _ in range(56):
            m = (lo+hi)/2
            y = tuple(a+m*b for a, b in zip(x, u))
            if dot(y, y) <= 1 and (not clipped or max(y[:2]) <= t):
                lo = m
            else:
                hi = m
        return (lo+hi)/2

    for i in range(-3, 4):
        for j in range(-3, 4):
            x, y = (t, i/25, j/25), (j/25, t, -i/25)
            delta = tuple(b-a for a, b in zip(x, y))
            length = sqrt(dot(delta, delta))
            u = tuple(v/length for v in delta)
            q = exit_test(x, tuple(-v for v in u), False)
            qp = exit_test(y, u, False)
            direct = exit_test(x, u, True)
            check(min(q, qp) > 0, "missing two-ended loss")
            check(abs(length-direct) < 1e-12, "disk-to-disk exit")
            check(abs(direct+2*dot(x, u)-q+qp) < 1e-12, "two-end sign")
            check(abs(length-exit_test(y, tuple(-v for v in u), True)) < 1e-12,
                  "reversal")
            count += 1
    print("perpendicular disks, two nonzero missing segments PASS", count)


def linear(rows, rhs):
    """Rational Gauss-Jordan solve."""
    n = len(rows)
    rows = [[Q(v) for v in line]+[Q(t)] for line, t in zip(rows, rhs)]
    for j in range(n):
        k = next(i for i in range(j, n) if rows[i][j])
        rows[k], rows[j] = rows[j], rows[k]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = [x-rows[i][j]*y for x, y in zip(rows[i], rows[j])]
    return [line[-1] for line in rows]


def chain():
    # A three-wall toy chain, not a room. States depart toward either
    # other vertex. U reverses edges, R swaps two choices at each vertex.
    u = [2, 4, 0, 5, 1, 3]
    e = [0, 1, 0, 2, 1, 2]
    f = [-2, -1, -2, 3, -1, 3]
    p = Q(1, 8)
    lam = 4*p/(1-p)**2
    check(lam == Q(32, 49), "specular probability")
    transition = [[p*(j == (i ^ 1)) + (1-p)/2*(j//2 == i//2)
                   for j in range(6)] for i in u]
    mat = [[(i == j)-transition[i][j]+Q(1, 6) for j in range(6)] for i in range(6)]
    x = linear(mat, f)
    rate = sum(a*(2*b-a) for a, b in zip(f, x))/6
    # Project the quadratic form onto the three unoriented edges.
    m = [[Q(1, 3) for _ in range(3)] for _ in range(3)]
    for i in range(6):
        a, b = e[i], e[i ^ 1]
        m[a][a] += (1+lam)/4
        m[a][b] -= (1+lam)/4
    y = linear(m, [-2, -1, 3])
    norm = sum(a*y[b] for a, b in zip(f, e))/6
    check(norm == Q(7, 9)*rate, "all-lag identity")
    first = sum(f[i]*transition[i][j]*f[j] for i in range(6) for j in range(6))/6
    short = Q(sum(a*a for a in f), 6)+2*first
    print("finite-chain all-lag rate", rate, "normalized", norm)
    reject(rate == short, "replace full rate by lag-one truncation")


def rays(lo, hi, n):
    # Direct intersections in a spherical zone. Azimuth about the
    # vertical axis is redundant. No J, D or wall bound used here.
    az = [cos((k+0.5)*pi/n) for k in range(n)]
    out = [0.0]*4
    patches = [(0, 2*(hi-lo)), (1, 1-hi*hi), (-1, 1-lo*lo)]
    area = sum(a for _, a in patches)
    for side, a in patches:
        if a == 0:
            continue
        w = a/area/(n**3)
        for i in range(n):
            s = (i+0.5)/n
            z = hi if side == 1 else lo if side == -1 else lo+(hi-lo)*s
            r = sqrt((1-z*z)*(s if side else 1))
            nx, nz = (0, side) if side else (r, z)
            for j in range(n):
                c = sqrt((j+0.5)/n)
                for co in az:
                    v = co*sqrt(1-c*c)
                    pair = []
                    for sign in (-1, 1):
                        ux = -c*nx+sign*v*nz
                        uz = -c*nz-sign*v*nx
                        beta = r*ux+z*uz
                        sphere = sqrt(max(0.0, beta*beta+1-r*r-z*z))-beta
                        plane = ((hi-z)/uz if uz > 0 else
                                 (lo-z)/uz if uz < 0 else 10.0)
                        length = min(plane, sphere)
                        pair.append(length)
                        out[0] += w*length/2
                        out[1] += w*length*length/2
                        if side and plane < sphere:
                            out[3] += w/2
                    out[2] += w*(pair[0]-pair[1])**2
    mu = 4*((hi-lo)-(hi**3-lo**3)/3)/area
    check(abs(out[0]-mu) < 0.001, "ray mean")
    f = out[1]/mu**2-9/8
    trial = f-(8/49)*out[2]/mu**2
    return f, trial, out[3], out[2]


def diagnostics():
    print("floating midpoint diagnostics, not certificates")
    print("low high    f       length-trial gap    disk-to-disk mass   mirror moment")
    for lo, hi in [(-1, 1), (-1, -0.5), (-1, 0), (-1, 0.5), (-0.8, 0.8),
                   (-0.9, 0.8)]:
        coarse = rays(lo, hi, 24)
        fine = rays(lo, hi, 48)
        check(max(abs(x-y) for x, y in zip(coarse, fine)) < 0.005, "grid comparison")
        f, trial, mass, loss = fine
        if lo == -1 and hi == 0.5:
            reject(loss <= 0.172, "discarded half-cut mirror bound (diagnostic)")
            check(loss < 0.4 and f < 0.05, "finite half-cut bounds")
        if hi == 1:
            check(abs(f)+abs(trial) < 1e-9, "ball")
            f = trial = 0.0
        elif lo == -1 and hi >= 0:
            bound = (1-hi)**2/1000
            check(trial > bound, "single-cut test")
        elif hi < 0:
            check(f > 9*(1-hi)**2/(32*(2-hi)), "deep test")
        else:
            check(mass > 0.001 and trial > 0, "two-face interactions")
        print(f"{lo:4.1f} {hi:4.1f} {f:.5f} {trial:12.5f} {mass:18.5f} {loss:15.5f}")


if __name__ == "__main__":
    single()
    panels()
    transfer()
    directions()
    perpendicular()
    chain()
    diagnostics()
    print("PASS (author checks only, no official checker)")
