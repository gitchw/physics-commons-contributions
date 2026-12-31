"""Independent small checks for proof.md. Standard library only."""
import cmath
import itertools
import math
from fractions import Fraction as F


def require(ok, label):
    if not ok:
        raise ValueError(label)


def exp_bounds(x, terms=35):
    # Positive Taylor coefficients, remaining terms bounded geometrically.
    require(0 <= x < terms, "exponential argument")
    v = s = F(1)
    for i in range(1, terms + 1):
        v = v * x / i
        s += v
    return s, s + v * x / (terms + 1) / (1 - x / (terms + 2))


def constants():
    e0, e1 = exp_bounds(F(1))
    require(e1 < 3 and 8 * e1 < 22 and (8 / e0) ** 4 < 76, "counts")
    # To establish w < 1/80 it suffices to bound 1/w from below.
    a = F(26, 5) - 3 * F(1, 10**6) * exp_bounds(F(25, 2))[1]
    require(a > F(439, 100) and exp_bounds(F(439, 100))[0] > 80, "w")
    z = 3 * F(22, 80**2) / (1 - F(22, 80))
    b = F(3, 100)
    require(2*z < b and 9*b < F(3, 10), "log budget")
    d = F(1, 100) + 152 * 4 * 4 * b / 100**2
    require(d == F(17296, 10**6), "response")
    lost = (F(1, 2) - 1 / (2+d)) / F(9, 80)
    require(lost < F(1, 25) and (1-lost)/4 > F(24, 100), "window")
    # Negative control for the auxiliary radius only, no instability implied.
    require(3 * F(1, 10**5) * exp_bounds(F(25, 2))[0] > F(26, 5),
            "larger auxiliary weight must fail this budget")
    print("PASS rational bounds: w < 1/80, d <= 0.017296, excluded < 0.04")
    print("PASS negative control: auxiliary radius 1e-5 exceeds the proof budget")


def spectral_controls():
    # Direct positive spectra at p=1 from input pairs (energy, oscillator strength).
    def observed(pairs):
        weights = [(x, y / (2*x)) for x, y in pairs]
        require(sum(2*x*w for x, w in weights) == 1, "first moment")
        static = sum(2*w/x for x, w in weights)
        dynamic = sum(2*x*w/(1+x*x) for x, w in weights)
        band = sum(w for x, w in weights if F(1, 2) <= x <= 2)
        return static, dynamic, band

    cut = 1 / (2 + F(17296, 10**6))
    require(observed([(F(1), F(1))]) == (1, F(1, 2), F(1, 2)), "free mode")
    x, y = F(1, 3), F(3)
    a, b, c = observed([(x, F(1, 10)), (y, F(9, 10))])
    require(a == 1 and b < cut and c == 0, "static alone")
    a, b, c = observed([(x, F(1, 2)), (y, F(1, 2))])
    require(a > 1 and b == F(1, 2) and c == 0, "dynamic alone")
    a, b, c = observed([(F(1, 2), F(1, 500)), (F(1), F(495, 500)),
                        (F(2), F(4, 500))])
    require(a == 1 and b > cut and F(24, 100) < c <= F(1, 2), "endpoints")
    print("PASS spectra: free, both endpoints, two empty-window countertests")


# A time-discretized polynomial test, not a discretization used in the proof.
# Six insertions on a chain, at slab centers, total length nine.
# Each tuple is (slab, tail, head, phase).
EVENTS = [(0, 0, 1, 0.23), (1, 1, 2, -0.91), (2, 0, 1, -0.38),
          (3, 1, 2, 1.02), (7, 0, 1, 0.75), (8, 0, 1, -0.16)]
N = 9


def angular_kernel(rho, c, charge):
    # Circle quadrature in the angle basis. The 15-point grid represents
    # all frequencies reached by six unit factors starting at 0 or +1.
    m = 15
    angle = [2 * math.pi * j / m for j in range(m)]
    sites = list(itertools.product(range(m), repeat=3))
    initial = [cmath.exp(1j * charge * angle[i]) for i, j, k in sites]
    buf = initial[:]
    prev = 0
    for slab, tail, head, phase in EVENTS + [(N, None, None, None)]:
        instant = 2*slab + int(tail is not None)
        heat = [(1 + 2*sum(rho**((instant-prev)*n*n) * math.cos(n*a)
                           for n in range(1, 8))) / m for a in angle]
        for axis in range(3):
            jump = m**(2-axis)
            buf = [sum(heat[point[axis]-l] * buf[j+(l-point[axis])*jump]
                       for l in range(m)) for j, point in enumerate(sites)]
        if tail is not None:
            buf = [v * (1+2*c*math.cos(angle[z[head]]-angle[z[tail]]+phase))
                   for v, z in zip(buf, sites)]
        prev = instant
    return sum(v * ini.conjugate() for v, ini in zip(buf, initial)) / len(buf)


def currents(rho, c, charge):
    # Distinct representation: propagate site charges with sparse jumps.
    # Collect the vacuum connected-support weights independently of gas summation.
    total = 0j
    polys = {}
    cases = 0
    for signs in itertools.product((-1, 0, 1), repeat=len(EVENTS)):
        q = [charge, 0, 0]
        amp, active = 1+0j, set()
        jumps = {s: (a, b, sigma, phase)
                 for sigma, (s, a, b, phase) in zip(signs, EVENTS) if sigma}
        for s in range(N):
            active.update((i, s) for i, v in enumerate(q) if v)
            amp *= rho ** sum(v*v for v in q)
            if s in jumps:
                a, b, sigma, phase = jumps[s]
                q[a] -= sigma
                q[b] += sigma
                amp *= c * cmath.exp(1j*sigma*phase)
                active.update([(a, s), (b, s)])
            amp *= rho ** sum(v*v for v in q)
        if q != [charge, 0, 0]:
            continue
        if charge:
            require(len({s for i, s in active}) == N, "charged coverage")
        cases += 1
        total += amp
        if active and not charge:
            seen = {min(active)}
            while True:
                more = {x for x in active if touches([x], seen)}
                if more == seen:
                    break
                seen = more
            if seen == active:
                key = frozenset(active)
                polys[key] = polys.get(key, 0j) + amp
    return total, list(polys.items()), cases


def touches(a, b):
    return any(abs(x-u) + abs(t-s) <= 1 for x, t in a for u, s in b)


def gas(polys):
    if not polys:
        return 1
    support, weight = polys[-1]
    rest = polys[:-1]
    return gas(rest) + weight * gas([p for p in rest if not touches(support, p[0])])


def kernel_checks():
    for rho, c, q in [(0.71, 0.08, 0), (0.71, 0.16, 0),
                      (0.71, 0.08, 1), (1/32, 0.08, 0)]:
        a = angular_kernel(rho, c, q)
        z, polys, cases = currents(rho, c, q)
        require(abs(a-z) < 2e-11 * abs(z), "kernel/current mismatch")
        if not q:
            require(abs(gas(polys)-z) < 1e-12, "polymer factorization")
            if c > 0.1:
                require(abs(1+sum(w for _, w in polys)-z) > 1e-6,
                        "dropping disconnected families should fail")
        print(f"PASS angle vs currents: rho={rho}, c={c}, q={q}, histories={cases}, "
              f"vacuum supports={len(polys)}, value={z.real:.9f}{(z.imag if q else 0.0):+.9f}i")
    print("PASS negative control: omitting disconnected vacuum families changes Z")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cg(apply, rhs):
    # Positive semidefinite normal system with consistent source.
    sol = [0.] * len(rhs)
    r = rhs[:]
    p = r[:]
    rr = dot(r, r)
    for _ in range(100):
        if rr < 1e-23:
            return sol
        ap = apply(p)
        alpha = rr / dot(p, ap)
        sol = [x+alpha*y for x, y in zip(sol, p)]
        r = [x-alpha*y for x, y in zip(r, ap)]
        new = dot(r, r)
        p = [x+(new/rr)*y for x, y in zip(r, p)]
        rr = new
    raise ValueError("normal equations did not converge")


def magnetic(L, distance):
    # Explicit lattice circulation matrix, one row per oriented face.
    v = L**3
    xyz = list(itertools.product(range(L), repeat=3))

    def shift(x, a):
        y = list(x)
        y[a] = (y[a]+1) % L
        return tuple(y)

    def ix(x, a):
        return 3*((x[0]*L+x[1])*L+x[2]) + a

    rows = []
    for x in xyz:
        for i in range(3):
            j, k = (i+1) % 3, (i+2) % 3
            rows.append((ix(x, j), ix(shift(x, j), k), ix(shift(x, k), j), ix(x, k)))

    def curl(a):
        return [a[i]+a[j]-a[k]-a[l] for i, j, k, l in rows]

    def adj(b):
        a = [0.] * (3*v)
        for w, (i, j, k, l) in zip(b, rows):
            a[i] += w
            a[j] += w
            a[k] -= w
            a[l] -= w
        return a

    def div(b):
        return [sum(b[ix(shift(x, i), i)]-b[ix(x, i)] for i in range(3))
                for x in xyz]

    n = [0.] * (3*v)
    for h in range(1, distance+1):
        n[ix((h % L, 0, 0), 0)] = 1.
    cf = curl(cg(lambda a: adj(curl(a)), adj(n)))
    b = [x-y for x, y in zip(n, cf)]  # in flux quanta
    require(max(map(abs, adj(b))) < 1e-10, "orthogonality")
    require(max(abs(x-y) for x, y in zip(div(n), div(b))) < 1e-10, "Bianchi")
    energy = dot(b, b)
    # Independent Fourier solution for the two sources.
    longitudinal = 0.
    for h, j, k in xyz[1:]:
        num = 1 - math.cos(2*math.pi*h*distance/L)
        den = sum(1-math.cos(2*math.pi*t/L) for t in (h, j, k))
        longitudinal += num / den / v
    require(abs(energy-longitudinal-distance**2/v) < 1e-10, "flux projection")
    if distance:
        require(abs(energy-longitudinal) > 1e-4, "missing harmonic flux")
    if distance == L:
        require(max(map(abs, div(n))) == 0 and energy > 0, "closed winding path")
    print(f"PASS magnetic projection: L={L}, length={distance}, norm2={energy:.8f}")


def winding():
    for L in (4, 5, 64, 1001):
        # A unit loop going around the x axis is divergence-free.
        # The transverse x-polarized field varies only in the y direction.
        q = [0] * L
        for i in range(L):
            q[i] -= 1
            q[(i+1) % L] += 1
        values = [math.cos(2*math.pi*y/L) for y in range(L)]
        phase = sum(values[0] for _ in range(L))
        p = abs(cmath.exp(2j*math.pi/L)-1)
        require(not any(q) and phase == L and L*p >= 4, "winding")
        require(max(abs(values[i]-values[i-1]) for i in range(L)) <= p+1e-14,
                "plane wave")
        require(phase != 0, "invalid zero-winding subtraction")
        require(L*values[0] != 0 and abs(cmath.exp(0j)-1) == 0, "zero mode")
        require(2*(1-math.cos(2*math.pi/L)) > 0, "lattice momentum")
    print("PASS winding: closed currents need not have zero direction sum")
    print("PASS negative controls: zero momentum excluded, harmonic flux necessary")


if __name__ == "__main__":
    constants()
    spectral_controls()
    kernel_checks()
    for size, length in [(4, 0), (4, 1), (5, 2), (6, 3), (5, 5)]:
        magnetic(size, length)
    winding()
    print("Local diagnostic checks only. No official checker exists for PC-15803.")
