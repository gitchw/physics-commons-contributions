"""Small independent checks for the formulas in proof.md. Standard library only."""

import cmath
import math
from fractions import Fraction as F


def require(condition, name):
    if not condition:
        raise ValueError(name)


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def mul(r, v):
    return tuple(r * x for x in v)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def J(v):
    a, b, c, d = v
    return (-b, a, -d, c)


def E(z):
    a, b, c, d = z
    return (-c, d, a, -b)


def frame_test():
    # h(z) = 9 + <linear,z> + <z,H z>/2 restricted to the unit sphere.
    # Differentiate the ambient expression for R and the moving frame directly.
    H = ((2, 1, -2, 3), (1, 4, 1, 0), (-2, 1, 2, 1), (3, 0, 1, -2))

    def hv(v):
        return tuple(dot(row, v) for row in H)

    for p in [(1, 2, 2, 4, 5), (2, -2, 1, 0, 3), (-3, 2, 6, 0, 7)]:
        z = tuple(F(x, p[-1]) for x in p[:-1])
        e = E(z)
        require(dot(z, z) == 1 and dot(e, z) == dot(e, J(z)) == 0, "frame")
        g = add((1, 2, -1, 3), hv(z))
        h = 9 + dot(g, z) - dot(z, hv(z)) / 2
        # R = J grad_ambient h + (2h - radial derivative) Jz + vertical derivative z.
        c = 2 * h - dot(g, z)
        d = dot(g, J(z))
        R = add(J(g), mul(c, J(z)), mul(d, z))
        require(dot(J(z), R) == 2 * h and dot(z, R) == 0, "Reeb normalization")
        require(dot(g, R) == 2 * h * d, "frame scale")
        de = E(R)
        columns = []
        for v, moving in [(e, de), (J(e), J(de))]:
            dc = dot(g, v) - dot(hv(v), z)
            dd = dot(hv(v), J(z)) + dot(g, J(v))
            dr = add(J(hv(v)), mul(c, J(v)), mul(dc, J(z)), mul(d, v), mul(dd, z))
            column = add(dr, mul(-1, moving), mul(-d, v))
            columns.append((dot(e, column), dot(J(e), column)))
        require(columns[0][0] + columns[1][1] == 0, "symplectic generator")
        for x, y in [(1, 0), (0, 1), (F(3, 5), F(4, 5))]:
            v = add(mul(x, e), mul(y, J(e)))
            dv = add(mul(x, columns[0]), mul(y, columns[1]))
            speed = dot((-y, x), dv)
            sphere_hessian = dot(v, hv(v)) - dot(g, z)
            require(speed == 4 * h + sphere_hessian, "global angular speed")
            require(speed != 2 * h + sphere_hessian, "missing connection term undetected")
    print("PASS  rational moving-frame checks (3 points, 9 directions)")
    print("PASS  rejected omission of the frame rotation")


def algebra_test():
    # For S = [[u,v],[v,w]], the right side of (4) is -det(S-q I).
    for u, v, w in [(4, 0, 4), (2, 3, -5), (5, -1, 3)]:
        for x, y in [(1, 0), (0, 1), (F(5, 13), F(12, 13))]:
            sx, sy = u * x + v * y, v * x + w * y
            q, rho = x * sx + y * sy, y * sx - x * sy
            require(rho**2 == v**2 - (u - q) * (w - q), "stretch identity")
    for lower, upper in [(F(1), F(3, 2)), (F(1, 2), F(1))]:
        for t in [F(0), F(1, 3), F(1)]:
            h = lower + t * (upper - lower)
            center = (upper + lower) / 2
            bound = (upper - center)**2 - (h - center)**2
            require(bound == (h - lower) * (upper - h), "comparison circle")
            require(h*h + bound == upper*h - lower*(upper-h), "period estimate")
    eps, delta = F(1, 10), F(1, 100)
    h0 = 1 - eps * delta
    require(eps**2 * (1 + delta**2) < F(1, 25), "m > 4/5")
    require((2*h0 - eps/delta) * (2*h0) < 0, "saddle at the first axis")
    require(4*h0 - eps/delta < 0, "negative horizontal direction")
    print("PASS  exact stretch, great-circle and speed identities")
    print("PASS  non-dynamically-convex example at epsilon=1/10, delta=1/100")


def spectrum_test():
    def counts(a, b, c, d):
        require(a*d - b*c == 1, "determinant")
        return abs(a+d) <= 2

    for sign in [-1, 1]:
        require(counts(sign, 1, 0, sign), "Jordan endpoint")
        require(not counts(2*sign, 0, 0, F(sign, 2)), "hyperbolic endpoint")
    require(counts(0, -1, 1, 0), "rotation")
    # Trace of an SL(2) square is tr(P)^2-2. A negative hyperbolic
    # orbit can change trace sign on doubling without becoming elliptic.
    require(F(-5, 2)**2 - 2 > 2, "double traversal")
    print("PASS  Jordan blocks at both endpoints and a rotation counted")
    print("PASS  both hyperbolic signs rejected, including the doubled negative case")


def propagate(r, tau, w):
    # Integrate in fixed coordinates, independently of the rotating solution.
    def rhs(t, v):
        return 1j*r*v + 2j*tau*cmath.exp(2j*r*t)*v.conjugate()

    step = math.pi / 512
    for j in range(512):
        t = j * step
        a = rhs(t, w)
        b = rhs(t + step/2, w + step*a/2)
        c = rhs(t + step/2, w + step*b/2)
        d = rhs(t + step, w + step*c)
        w += (step/6) * (a + 2*b + 2*c + d)
    return w


def resonance_test():
    for r, k in [(1, 1), (3, 2)]:
        actions = sorted([F(i) for i in (1, 2, 3)] + [F(2*i, r) for i in (1, 2, 3)])
        require(actions[k-1] == 1 and actions.count(1) == 1, "ellipsoid slot")
        for tau in [-0.01, 0.0, 0.01]:
            a, b = propagate(r, tau, 1), propagate(r, tau, 1j)
            co, si = math.cosh(2*math.pi*tau), math.sinh(2*math.pi*tau)
            require(max(abs(a + complex(co, si)), abs(b + complex(si, co))) < 2e-8,
                    "monodromy mismatch")
            if tau:
                require(a.real + b.imag < -2, "expected negative hyperbolicity")
        print(f"PASS  r={r}, c{k} at pi for the ellipsoid, fixed-frame RK4 matrix error < 2e-8")
    print("PASS  resonances at both signs of tau=0.01 reject a unit-circle return")
    print("Scope: auxiliary checks only. No proof, capacity computation for perturbed")
    print("domains, or official verdict is supplied by this program.")


if __name__ == "__main__":
    frame_test()
    algebra_test()
    spectrum_test()
    resonance_test()
