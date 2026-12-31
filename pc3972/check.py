"""Auxiliary checks for PC-3972. No Euler time integration or proof certification."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import cos, pi, sin, sqrt, log, log1p, fsum


def require(ok, name):
    if not ok:
        raise ValueError(name)


def expect_failure(fun, name):
    try:
        fun()
    except ValueError as exc:
        require(str(exc) == name, "unexpected failure")
        print("negative control rejected:", name)
    else:
        raise RuntimeError("negative control passed: " + name)


def torsion():
    # Direct Poisson integral for the harmonic correction, differentiated
    # via the real part of (1+x*z)/(1-x*z) on the unit circle.
    n = 8192
    circle = [complex(cos(2*pi*(j+.5)/n), sin(2*pi*(j+.5)/n))
              for j in range(n)]
    data = [(z, z.real*abs(z.real)/2) for z in circle]
    for k in [1, 3, 5, 7, 9]:
        num = 2*fsum(h*(z**k).real for z, h in data)/n
        coeff = -4*(-1)**((k-1)//2)/(pi*k*(k*k-4))
        require(abs(num-coeff) < 1e-10, "harmonic coefficient")
    positions = [.01, .125, .4, .5, .75, .9, .98]
    for x in positions:
        curvature = fsum(h*(4*z*z/(1-x*z)**3).real for z, h in data)/n
        require(0 < curvature < 8/(5*pi), "torsion curvature")
    def slope(x):
        return -x + fsum(h*(2*z/(1-x*z)**2).real for z, h in data)/n
    require(slope(.01) > 0 > slope(.98), "root bracket")
    lo, hi = .01, .98
    for _ in range(34):
        mid = (lo+hi)/2
        if slope(mid) > 0:
            lo = mid
        else:
            hi = mid
    print("Poisson integral: 5 modes, 7 curvature samples, center x ~ %.7f" % mid)


def corner():
    # Area quadrature on a sector contained in H, directly in (X,Y).
    # Unit vorticity gives the same contribution on each dyadic annulus.
    # Vorticity X instead gives a geometric sequence.
    n = 192
    def sample(r, profile):
        total = 0.
        for i in range(n):
            for j in range(n):
                x, y = (i+.5)*r/n, (j+.5)*r/n
                rr = x*x+y*y
                if r*r/4 <= rr <= r*r and x/sqrt(3) <= y <= x*sqrt(3):
                    total += x*y/(rr*rr)*profile(x, y)
        return 4/pi*(r/n)**2*total
    r = .25
    a = [sample(r/2**i, lambda x, y: 1) for i in range(5)]
    b = [sample(r/2**i, lambda x, y: x) for i in range(5)]
    require(max(abs(v-log(2)/pi) for v in a) < .002, "annular mass")
    require(max(abs(b[i]*2**i-b[0]) for i in range(5)) < 1e-12, "linear decay")
    print("corner quadrature: unit sector mass %.5f vs %.5f, linear ratio %.2f"
          % (a[0], log(2)/pi, b[1]/b[0]))
    # A separate sign and normalization check using the exact disk Green
    # function. Pair a point source with its odd image. Take a central
    # difference on the axis at a height small compared with the source.
    def green(x, y, X, Y):
        separation = (x-X)**2 + (y-Y)**2
        return log1p((2*y-x*x-y*y)*(2*Y-X*X-Y*Y)/separation)/(4*pi)
    def ratio(X, Y):
        y = Y*1e-5
        dx = X*1e-5
        def potential(x):
            return green(x, y, X, Y)-green(x, y, -X, Y)
        speed = (potential(dx)-potential(-dx))/(2*dx)
        return speed/y/(4/pi*X*Y/(X*X+Y*Y)**2)
    for z in (1e-3, 1e-4, 1e-5):
        for shape in (.5, 1., 2.):
            require(abs(ratio(z*shape, z)-1) < .003, "corner normalization")
    print("disk Green function: 9 odd source pairs, relative tolerance 0.003")
    # Limits and traces are distinct from pointwise level-set proximity.
    for k in range(2, 14):
        w = F(1, 2**k)
        # Tent supported on [0,w], peak one at w/2. The integral tends to zero.
        def tent(x):
            return max(0, 1-abs(2*x/w-1))
        area = sum((tent(w*i/8)+tent(w*(i+1)/8))*w/16 for i in range(8))
        require(tent(0) == 0 and tent(w/2) == 1 and area == w/2, "thin tent")
    def positive_mass(area):
        require(area >= F(1, 100), "level one implies fixed positive mass")
    expect_failure(lambda: positive_mass(area), "level one implies fixed positive mass")


def path(b, eta, theta):
    # Vertices (input time, output rank), including the cases b=0 and b=1.
    z = [(0, b)]
    for end, dt in [(0, eta*b), (b, theta*(1-eta)*b), (1, theta*(1-b)),
                    (b, (1-theta)*(1-b)), (0, (1-theta)*(1-eta)*b)]:
        if dt:
            z.append((z[-1][0]+dt, end))
    return z


def check_pushforward(vertices):
    # Integrate the preimage length of [0,u] directly, including every
    # vertex height. The CDF is piecewise linear between these heights.
    require(vertices[0][0] == 0 and vertices[-1][0] == 1, "duration")
    for u in sorted({v for t, v in vertices} | {F(i, 13) for i in range(14)}):
        prob = F(0)
        for (t, x), (s, y) in zip(vertices, vertices[1:]):
            lo, hi = sorted((x, y))
            require(s > t and hi > lo, "degenerate segment")
            prob += (s-t)*F(max(0, min(u, hi)-lo), hi-lo)
        require(prob == u, "rank CDF")


def ranks():
    count = 0
    for b in [0, F(1, 200), F(2, 5), F(99, 100), 1]:
        for e in [F(1, 100), F(2, 3)]:
            for t in [F(1, 1000), F(4, 9), F(999, 1000)]:
                vertices = path(b, e, t)
                require(vertices[0][1] == b, "starting rank")
                check_pushforward(vertices)
                count += 1
    print("exact rank CDF and prescribed start:", count, "paths")
    v = path(F(1, 3), F(1, 4), F(1, 2))
    # Retiming two opposite traversals of the same interval preserves the law.
    v[1] = (v[1][0]+F(1, 100), v[1][1])
    check_pushforward(v)
    # Moving the knot between distinct target ranges changes the law.
    v[2] = (v[2][0]+F(1, 100), v[2][1])
    expect_failure(lambda: check_pushforward(v), "rank CDF")
    # Direct difference quotients by re-sorting: the tie has zero weights.
    def tied(q):
        psi = [1, 2, 2, 3, 4]
        direction = [2, 1, -1, -2, 3]
        def value(t):
            ordered = sorted(x+t*h for x, h in zip(psi, direction))
            return sum(a*b for a, b in zip(ordered, q))
        step = F(1, 100)
        require(value(step)+value(-step) == 2*value(0), "incompatible tie")
    tied([1, 0, 0, 1, 0])
    expect_failure(lambda: tied([1, 0, 1, 1, 0]), "incompatible tie")


def radial_check():
    # Separate analytic test geometry, a radial unit disk. No assertion
    # that these fields solve the KS experiment. Equal area cells from
    # center to rim. Integrate angular circulation and -psi' numerically.
    n = 4096
    def energy(vertices):
        def profile(s):
            for (t, x), (u, y) in zip(vertices, vertices[1:]):
                if s <= u:
                    rank = x+(y-x)*(s-t)/(u-t)
                    return min(1., max(0., (rank-.125)/.625))
            raise ValueError("rank overflow")
        f = [profile(1-(i+.5)/n) for i in range(n)]
        dr = [sqrt((i+1)/n)-sqrt(i/n) for i in range(n)]
        flux, speeds = 0., []
        for i, w in enumerate(f):
            r = sqrt((i+.5)/n)
            speeds.append((flux+.5*w*pi/n)/(2*pi*r))
            flux += w*pi/n
        kinetic = .5*pi*fsum(u*u for u in speeds)/n
        potential, pairing = 0., 0.
        for i in reversed(range(n)):
            change = speeds[i]*dr[i]
            pairing += f[i]*(potential+.5*change)
            potential += change
        require(abs(.5*pi*pairing/n-kinetic) < 2e-6, "energy mismatch")
        return kinetic
    low, high = energy([(0, 1), (1, 0)]), energy([(0, 0), (1, 1)])
    target = (low+high)/2
    for b in [0., .4, 1.]:
        def gap(theta):
            return energy(path(b, .01, theta))-target
        l, h = .01, .99
        require(gap(l) < 0 < gap(h), "energy bracket")
        for _ in range(18):
            mid = (l+h)/2
            if gap(mid) > 0:
                h = mid
            else:
                l = mid
        require(abs(gap(mid)) < 2e-6, "energy target")
    print("radial diagnostic: 3 starts, plateau law, target %.6f, tolerance 2e-6"
          % target)


def saddle():
    # Direct inverse map of a linear area-preserving saddle on a test box.
    # The image of the right side spans a range of heights only if the
    # expansion suffices. This checks a local step, not the disk flow.
    def span(scale):
        w = F(1, 64)
        for k in range(1, 129):
            beta = F(k, 128)
            x, y = w/scale, beta
            old_x, old_y = x*scale, y/scale
            require(0 < x <= w and old_x == w and old_y <= w, "insufficient stretch")
    span(64)
    span(128)
    expect_failure(lambda: span(32), "insufficient stretch")


def mixing():
    # Exhaust all 5-cell laws on a 1/4 grid. Test order by convex positive
    # parts, independently of the lower cumulative sums used in the proof.
    base = (0, 0, 2, 4, 4)
    def mixed(p, q):
        return sum(p) == sum(q) and all(
            sum(max(x-t, 0) for x in p) <= sum(max(x-t, 0) for x in q)
            for t in sorted(set(p+q)))
    count = 0
    for floor in (0, 1, 2):
        prim = [max(i*floor, sum(base[:i])) for i in range(6)]
        cap = tuple(prim[i+1]-prim[i] for i in range(5))
        require(cap == tuple(sorted(cap)) and cap[0] == floor and mixed(cap, base),
                "cap admissibility")
        for p in combinations_with_replacement(range(5), 5):
            if p[0] >= floor and mixed(p, base):
                require(mixed(p, cap), "floor order")
                count += 1
    print("convex-order enumeration:", count, "admissible (law, floor) pairs")
    expect_failure(lambda: require(mixed((1, 1, 2, 4, 4), base), "naive clipping"),
                   "naive clipping")


if __name__ == "__main__":
    print("PC-3972 auxiliary checks only")
    torsion()
    corner()
    ranks()
    radial_check()
    saddle()
    mixing()
    print("PASS. No orbit convergence, PDE proof or official verdict tested.")
