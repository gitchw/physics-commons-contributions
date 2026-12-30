"""Finite tests from sections 4-6 of proof.md, for rational inputs.

Use integers or fractions.Fraction. An inconclusive test is NOT a proof of
infeasibility. The upper test can grow exponentially in the number of nodes.
"""
from fractions import Fraction as F
from itertools import product
import check as iv
from check import Reject, require, num, hull


def precision(bits):
    # Single-threaded. Each trial starts afresh and keeps no old intervals.
    require(type(bits) is int and bits >= 16, "precision")
    iv.D = 1 << bits
    iv.ZERO, iv.ONE = num(0), num(1)


def rational(x):
    require(type(x) in (int, F), "rational input required")
    return F(x)


def moments(data, e, height, widths):
    """Exact segment polynomial integrals with outward-rounded inputs."""
    x, y, m, n = data[:4]
    step = height/len(widths)
    for r in widths:
        m = m+step*(y*(x+r)/2 + step*(x+2*r)/6)
        n = n+step*((x*x+r*r)*(x+r)/12 + (e*y*y-1)*(x+r)/2
                    + e*y*step*(x+2*r)/3 + e*step*step*(x+3*r)/12)
        x, y = r, y+step
    return m, n


def margins(data, height, widths):
    x, _, _, _, c, p, _ = data
    yield height*c-len(widths)*p*(widths[0]-x)
    for left, right in zip(widths, widths[1:]):
        yield 2*left-x-right
        x = left


def inner(a, b, e, height, coefficients, cells=36, bits=80):
    """Verify one rational affine family. Return the two centered signs' intervals."""
    precision(bits)
    a, b, e, height = map(rational, (a, b, e, height))
    require(min(a, b, e, height) > 0 and len(coefficients) > 0, "inner input")
    ee, length = num(e), num(height)
    data = iv.arc_data(num(a), b, ee, cells)
    x, _, _, _, _, p, z2 = data
    require(z2.hi < 10*iv.D and p.lo > 0 and x.lo > 0, "inner contact")
    rows = [tuple(num(rational(q)) for q in row) for row in coefficients]

    def polygon(u, v):
        return [alpha+beta*u+gamma*v for alpha, beta, gamma in rows]

    outputs = []
    for v in (-1, 1):
        ends = []
        for u in (-1, 1):
            nodes = polygon(u, v)
            require(all(r.lo > 0 for r in nodes), "width")
            require(all(g.lo > 0 for g in margins(data, length, nodes)), "concavity")
            m, _ = moments(data, ee, length, nodes)
            require((u*m).lo > 0, "centering")
            ends.append(m)
        l, r = ends
        centered = -(r+l)/(r-l)
        _, n = moments(data, ee, length, polygon(centered, v))
        require((v*n).lo > 0, "inertia")
        outputs.append(n.report())
    return outputs


def grid(maximum, depth):
    n = 1 << depth
    for i in range(n):
        yield hull(num(maximum*i/n), num(maximum*(i+1)/n))


def excludes(a, b, nodes, depth, cells=24, bits=80):
    """One finite outer test. True certifies B(a)<b. False is inconclusive."""
    precision(bits)
    a, b = map(rational, (a, b))
    require(a > 0 and b > 0 and type(nodes) is int and nodes >= 1
            and type(depth) is int and depth >= 0, "outer input")
    if b*b > 6:
        return True
    emax = 144/(a*a)
    h = a+b*b/(2*(1+b*b))
    coeff = (1+b*b)*h*h-4*a*a
    if coeff > 0:
        emax = min(emax, (6-b*b)/coeff)
    for e in grid(emax, depth):
        try:
            data = iv.arc_data(num(a), b, e, cells)
        except Reject:
            return False
        x, y, m, _, _, p, z2 = data
        if (x.hi < 0 or (x*x).lo > 6*iv.D or p.hi < 0 or z2.lo > 10*iv.D
                or y.lo > num(2*a).hi):
            continue
        # Optional exact sign shortcut. The cap has nonnegative first moment.
        if y.lo > 0 and m.lo > 0:
            continue
        for length in grid(3*a, depth):
            if (y+length).lo > num(2*a).hi:
                continue
            err = 6*length/nodes
            tol1 = err*num(2*a)
            tol2 = err*(10+e*num(4*a*a))
            for widths in product(grid(F(3), depth), repeat=nodes):
                if any(g.hi < 0 for g in margins(data, length, widths)):
                    continue
                f, g = moments(data, e, length, widths)
                if (f.lo > tol1.hi or f.hi < -tol1.hi
                        or g.lo > tol2.hi or g.hi < -tol2.hi):
                    continue
                return False
    return True


def stress():
    precision(96)
    for a, b, e, case in [
        (F(2), F(1), 0, "zero inverse inertia"),
        (F(1, 20), F(1, 5), 200, "past vertical"),
        (F(1, 20), F(2, 5), 200, "past pi"),
    ]:
        x, y, _, _, c, p, z2 = iv.arc_data(num(a), b, num(e), 32, 8)
        h = a+b*b/(2*(1+b*b))
        identity = x*x+e*y*y-num(b*b+e*(1+b*b)*h*h)
        require(identity.lo <= 0 <= identity.hi and identity.hi-identity.lo < iv.D//100000,
                "radial identity")
        if e == 0:
            require(x.lo == x.hi == iv.D and z2.lo == z2.hi == 0 and y.hi < 0, case)
        elif b == F(1, 5):
            require(c.hi < 0 < p.lo and x.lo > 0 and z2.hi < 10*iv.D, case)
        else:
            require(z2.lo > 10*iv.D and x.hi < 0 and p.hi < 0, case)
        print("checked arc geometry and radial identity -", case)


def main():
    a, b, e, length = F(17, 20), F(463, 200), F(9, 400), F(19, 5000)
    rows = [(F(238, 125), F(1, 25), F(1, 10)), (F(7, 10), 0, -F(1, 5))]
    print("Generic inner test, b=463/200, centered N in units of 1e-7",
          *inner(a, b, e, length, rows))
    require(excludes(a, F(47, 20), 1, 5), "coarse upper")
    print("Generic upper test, b=47/20, excluded")
    require(not excludes(a, b, 1, 0), "excluded a feasible endpoint")
    print("Coarse outer test at the feasible endpoint correctly inconclusive")
    for label, damaged in [
        ("join", [(3, 0, 0), rows[1]]),
        ("width", [rows[0], (0, 0, 0)]),
        ("centering", [(F(238, 125), 0, F(1, 10)), rows[1]]),
        ("inertia", [(alpha, beta, -gamma) for alpha, beta, gamma in rows]),
    ]:
        try:
            inner(a, b, e, length, damaged)
        except Reject as err:
            print("rejected", label, "-", err)
            continue
        raise RuntimeError("accepted damaged witness")
    stress()
    print("PASS: finite certificate examples")


if __name__ == "__main__":
    main()
