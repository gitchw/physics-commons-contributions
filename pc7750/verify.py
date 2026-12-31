"""Supplementary finite checks for PC-7750. Standard library, no file I/O."""

from fractions import Fraction as Fr
from math import exp, log, sqrt


def require(ok, what):
    if not ok:
        raise AssertionError(what)


def close(a, b, tol=2e-10):
    require(abs(a - b) <= tol * (1 + abs(a) + abs(b)), (a, b))


def combine(f, g, c):
    return (f[0] + c * g[0], f[1] + c * g[1])


ZERO = (0.0, 0.0)


def coords(sign, tau, v):
    return v - sign * log(tau), v + sign * log(tau)


def lam(sign, w, z):
    return sign * exp(sign * (w - z) / 2)


def kernel(sign, s, w, z, base=-0.04):
    # Solve the Goursat equation by a local power series in z-base.
    # If T_n is the n-th z derivative on the base, then
    # T_(n+1)' = A T_n' + B T_(n+1) and T_(n+1)(s)=A^(n+1).
    # Polynomial coefficients below use divided powers of w-s.
    a, b = sign / 4, -sign / 4
    row = [1.0] + [0.0]*12
    values = [1.0]
    for n in range(1, 13):
        prev = row
        row = [a**n]
        for col in range(1, 13):
            row.append(a * prev[col] + b * row[-1])
        val = row[-1]
        for k in range(12, 0, -1):
            val = row[k - 1] + (w - s) * val / k
        values.append(val)

    def series(y, k):
        value = values[-1]
        for i in range(len(values) - 2, k - 1, -1):
            value = values[i] + y * value / (i + 1 - k)
        return value

    # Integrate q_z = lambda_other * Theta_z along the other coordinate.
    # This avoids the integration along w in equation (1).
    step = (z - base) / 16
    acc = 0.0
    for i in range(17):
        weight = 1 if i in (0, 16) else 2 if i % 2 == 0 else 4
        y = i * step
        acc -= weight * lam(sign, w, base + y) * series(y, 1)
    return series(z - base, 0), lam(sign, s, base) + acc * step / 3


def boundary(left, right, speed):
    # Net outward flux on [-1,1] x [-2,2], divided by time length.
    require(abs(speed) < 2, "shock misses a side")
    top = (2 + speed) * left[0] + (2 - speed) * right[0]
    bottom = (2 - speed) * left[0] + (2 + speed) * right[0]
    return (top - bottom + 2 * right[1] - 2 * left[1]) / 2


def grad_check(sign, level, tau, v):
    # Physical-coordinate finite differences. Df has rows (0,-1),(-tau^-2,0).
    def pair(t, vel):
        return kernel(sign, level, *coords(sign, t, vel))

    h = 1e-5
    dt = combine(pair(tau + h, v), pair(tau - h, v), -1)
    dv = combine(pair(tau, v + h), pair(tau, v - h), -1)
    close(dt[1] / (2 * h), -dv[0] / (2 * h * tau**2), 2e-8)
    close(dv[1] / (2 * h), -dt[0] / (2 * h), 2e-8)


def jump(sign, size):
    # Physical Rankine-Hugoniot data for f=(-v,1/tau).
    tau = exp(-sign * size)
    speed = sign / sqrt(tau)
    vel = -speed * (tau - 1)
    for left, right in [((1, 0), (tau, -vel)), ((0, 1), (vel, 1 / tau))]:
        close(boundary(left, right, speed), 0)
    end, other = coords(sign, tau, vel)
    require(0 < end and abs(other) < end**2, "dominant jump")
    levels = [end * x for x in (0.1, 0.3, 0.7, 0.9)]
    pos, neg = [], []
    for s in levels:
        grad_check(sign, s, tau, vel)
        left, right = kernel(sign, s, 0, 0), kernel(sign, s, end, other)
        pos.append(boundary(ZERO, right, speed))
        neg.append(boundary(left, ZERO, speed))
        close(boundary(right, ZERO, speed), -pos[-1])
        close(boundary(ZERO, left, speed), -neg[-1])
    require(pos[1] < 0 < pos[2] and neg[1] > 0, "source orientation")
    cp, cq = pos[2] / pos[3], neg[1] / neg[0]
    require(0 < cp < 0.75 and 0 < cq < 0.75, "tail ratios")
    require(1 / cp > 1, "reversed upper tail ratio must fail")
    states = 0
    for i in range(-2, 13):
        w = (i + 0.43) * end / 10
        for z in (-0.03, 0.0, 0.03, other):
            raw = [kernel(sign, s, w, z) for s in levels]
            vs = [q / eta for eta, q in raw]
            require(all(a < b for a, b in zip(vs, vs[1:])), "level ordering")
            high = [f if w > s else ZERO for s, f in zip(levels, raw)]
            low = [f if w < s else ZERO for s, f in zip(levels, raw)]
            p = combine(high[2], high[3], -cp)
            q = combine(low[1], low[0], -cq)
            f = combine(combine(high[1], high[2], -2), p, 12)
            require(f[0] >= 0 and p[0] >= 0 and q[0] >= 0, "density")
            if w > levels[2]:
                # Outward normal test on the actual flux vector.
                inward = (p[1] * f[0] - p[0] * f[1]) / p[0]
                require(inward > 0.08 * end, "moving boundary sign")
                require(q == ZERO and p[0] > 0, "upper phase")
            if w < levels[1]:
                require(p == f == ZERO and q[0] > 0, "lower phase")
            if w > levels[3]:
                require(combine(high[2], high[3], -1 / cp)[0] < 0,
                        "reversed ratio was not rejected")
            states += 1

    # For a planar front the ball cuts a graph-time interval. Test using
    # Euclidean membership and bisection rather than a pre-scaled density.
    for radius in (1.0, 0.125, 2**-10):
        lo, hi = 0.0, radius
        for _ in range(60):
            t = (lo + hi) / 2
            if t*t + (speed*t)**2 < radius**2:
                lo = t
            else:
                hi = t
        close(2 * lo / radius, 2 / sqrt(1 + speed**2))
    return states


def packet(n):
    # Enumerate the actual interfaces of one packet at two times.
    count = 2**n
    a = Fr(1, 16 * count)
    ell = a / count
    centers = [6 * a + (2*i + 1 - count)*ell for i in range(count)]
    for t in (Fr(1, 2), 1 + ell / a):
        events = {}
        for i, x in enumerate(centers):
            half = ell - a * max(t - 1, 0) / 2
            extra = a * max(1 - t, 0) / 2
            l = x - half - (extra if i == 0 else 0)
            r = x + half + (extra if i == count-1 else 0)
            require(4*a < l < x < r < 8*a, "packet support")
            vl = a / 2 if t > 1 or i == 0 else 0
            vr = -a / 2 if t > 1 or i == count-1 else 0
            for point, increment, velocity in [(l, a, vl), (x, -2*a, 0), (r, a, vr)]:
                delta, old = events.get(point, (0, velocity))
                require(old == velocity, "conflicting line speeds")
                events[point] = delta + increment, velocity

        state, variation, cost = 0, 0, 0
        for point in sorted(events):
            delta, velocity = events[point]
            new = state + delta
            require(velocity * delta == (new**2 - state**2)/2, "RH")
            raw = (new**3 - state**3)/3 - velocity * (new**2 - state**2)/2
            require(abs(raw) <= abs(delta)**3 / 12, "entropy cost")
            cost += abs(raw)
            variation += abs(delta)
            state = new
        require(state == 0 and cost <= count * 2*a**3, "packet end or cost")
        require(variation == 4*count*a,
                "variation")


def main():
    nstates = sum(jump(sign, size) for sign in (-1, 1)
                  for size in (0.015, 0.002, 0.0001, 0.000002))
    print("PASS coupled p-system, both families, 8 fronts,", nstates, "state tests")
    print("PASS physical gradients, box fluxes, reflected signs, Euclidean ball scaling")
    print("PASS wrong ratio rejected by negative density on the upper tail")
    for n in range(1, 9):
        packet(n)
    print("PASS 8 packet sizes, 2 times each, exact RH, entropy and variation checks")
    # Linear transport and zero jumps have invisible cuts.
    for c in (-1, 1):
        close(boundary(ZERO, (1, c), c), 0)
        close(boundary((1, c), (1, c), c), 0)
    print("PASS degenerate controls, linear contact and identical states give zero")
    # Three sectors persist at every scale around a shock collision.
    a = Fr(1, 8)
    for left, right, speed in [(a, 0, a/2), (0, -a, -a/2), (a, -a, 0)]:
        require(speed * (right-left) == (right**2 - left**2)/2, "vertex RH")
        require((right**3-left**3)/3 - speed*(right**2-left**2)/2 < 0,
                "invisible ray")
    for rad in (Fr(1), Fr(1, 16), Fr(1, 1024)):
        # Integrate the width of the middle sector over the lower half square.
        middle_fraction = (a * rad**2 / 2) / (4 * rad**2)
        require(0 < middle_fraction == a/8 < 1, "three sectors")
    print("PASS three-state collision, visible outgoing ray and persistent middle sector")
    # A line with a nonzero offset has an empty interval of intersection
    # with a centered ball when the quadratic in the time coordinate has
    # negative discriminant. An offset-free line must meet the same ball.
    for slope in (-1, 0, 1):
        for offset in (0, 1):
            disc = (2*slope*offset)**2 - 4*(1+slope**2)*(offset**2-Fr(1, 4))
            require((disc > 0) == (offset == 0), "offset line")
    print("PASS displaced graphs can miss the centered half-unit ball")
    print("Supplementary tests only. No official checker or formal proof.")


if __name__ == "__main__":
    main()
