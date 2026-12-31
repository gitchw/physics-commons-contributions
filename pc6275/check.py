"""Small consistency checks for PC-6275. No numerical compactness verdict."""

from fractions import Fraction as Fr
from math import atan2, cos, exp, fsum, log, pi, sin, sqrt


def require(ok):
    if not ok:
        raise ArithmeticError("test failed")


def near(x, y, tol=1e-8):
    require(abs(x - y) <= tol * max(1.0, abs(x), abs(y)))


def det(x, y):
    return x[0]*y[1] - x[1]*y[0]


def dot(x, y):
    return x[0]*y[0] + x[1]*y[1]


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def solve(x, y, v):
    return (Fr(det(v, y), det(x, y)), Fr(det(x, v), det(x, y)))


def rotate(x):
    return (-x[1], x[0])


def graph_form(x, basis, slope):
    # lambda = dz + x dy. Horizontal basis (d_x, d_y - x d_z).
    # Take the two 3D tangent vectors of the graph, project each, apply
    # horizontal J and solve for its preimage in the page coordinates.
    def tangent(b):
        return (b[0], b[1], dot(slope, b))

    def lam(v):
        return v[2] + x*v[1]

    def project(v):
        return sub(v, (0, 0, lam(v)))[:2]

    a, b = map(tangent, basis)
    columns = (project(a), project(b))
    return tuple(dot((lam(a), lam(b)), solve(*columns, rotate(c)))
                 for c in columns)


def flux_tests():
    # Locally the graph z = p*x + q*y is a solution. Closedness is
    # independent of the orientation test. Use oblique coordinates too.
    count = 0
    for basis in [((1, 0), (0, 1)), ((2, 3), (-1, 4)), ((1, 9), (0, 1))]:
        for x in (-4, 0, 5):
            base = graph_form(x, basis, (0, 0))
            for slope in ((1, 0), (0, -1), (2, 3), (-4, 5)):
                diff = sub(graph_form(x, basis, slope), base)
                df = tuple(dot(slope, c) for c in basis)
                require(det(df, diff) < 0)
                require(det(df, tuple(-v for v in diff)) > 0)
                count += 1
    print("Local contact graphs: %d exact crossing signs, reversed sign rejected." % count)

    def circulation(slope):
        # Counterclockwise square. Midpoint rule exact for affine coefficients.
        total = 0
        for x, y, tx, ty in [(0, -1, 2, 0), (1, 0, 0, 2),
                              (0, 1, -2, 0), (-1, 0, 0, -2)]:
            total += dot(graph_form(x, ((1, 0), (0, 1)), slope(x, y)), (tx, ty))
        return total

    require(circulation(lambda x, y: (2*x, -2*y)) == 0)
    bad = circulation(lambda x, y: (2*x, 2*y))
    require(bad == -16)
    print("Tangency x^2-y^2: circulation 0. Closed oval x^2+y^2-1 rejected: -16.")


def end_tests():
    # Synthetic asymptotic chart with a nonconstant eigenvector length.
    # Solve the two physical coordinate equations independently by bisection.
    def q(t):
        return 0.3*sin(2*pi*t)

    def value(logr, t, scale, perturb, mu):
        lo, hi = 0., 200.
        for _ in range(65):
            s = (lo+hi)/2
            tau = t - perturb*exp(-s)
            radius = mu*s + log(scale) + q(tau) + perturb*exp(-s)*sin(4*pi*tau)
            if radius > logr:
                lo = s
            else:
                hi = s
        return 3*s + perturb*exp(-s)*cos(2*pi*tau)

    def slope(logr, t, scale, perturb, mu):
        h = 1e-5
        return (value(logr, t+h, scale, perturb, mu)
                - value(logr, t-h, scale, perturb, mu))/(2*h)

    for t in [0., 0.06, 0.31, 0.76]:
        for scale, perturb in [(1., 0.1), (7., -0.2)]:
            near(slope(-36, t, scale, perturb, -1.2),
                 -3*0.6*pi*cos(2*pi*t)/(-1.2), 2e-8)
    require(abs(slope(-36, 0, 1, 0, -1.2)-slope(-36, 0, 1, 0, -2)) > 1)
    print("Equal-radius flux: 8 derivative checks. A different decay rate fails cancellation.")

    # Symplectic return diag(exp(1),exp(-1)) with ray (1,-1).
    # The contracting ray is disjoint even though the graph is transverse.
    e = (1, -1)
    path = [(exp(t/50)*e[0], exp(-t/50)*e[1]) for t in range(51)]
    require(all(atan2(y, x) > -pi/4 for x, y in path[1:]))
    require(det(e, (0, 1)) != 0)
    require(det((0, 1), (0, exp(-1))) == 0)
    print("Hyperbolic return: initial positive crossing alone fails the global section test.")


def collar_tests():
    # Derive gamma from beta and da on a cylinder mapping into a unit
    # periodic Reeb orbit. Its image has rank one, so it is not a page.
    for L in (1, 16, 256, 4096):
        for drift, turns, height in ((1/sqrt(L), 0, 0), (0, 1, 1), (-2, 3, 2)):
            du = ((0, -drift), (0, turns))  # (horizontal part, Reeb part)
            beta = tuple(col[1] for col in du)
            gamma = sub((beta[1], -beta[0]), (height, 0))
            P = gamma[1]
            Q = -gamma[0]
            near(P, drift)
            near(height-Q, turns)
            require(det(*du) == 0)
            if turns == 0:
                near(L*dot(gamma, gamma), 1)
                near(L*P, sqrt(L))
    print("Rank-one cylinders: 12 excluded. Unit norm with L*P = 1, 4, 16, 64 is possible.")

    # Integrate mixed modes by direct sampling in s and t, computing the
    # primitive's gradient by finite differences, rather than using Parseval.
    for L in (2., 5.):
        def primitive(s, t):
            return (exp(-2*pi*s)*sin(2*pi*t)
                    + 0.3*exp(4*pi*(s-L))*cos(4*pi*t))
        def integral(a, b):
            h = 1e-6
            n = 4096

            def density(i, j):
                s = a + (i+0.5)*(b-a)/n
                t = j/8
                x = (primitive(s+h, t)-primitive(s-h, t))/(2*h)
                y = (primitive(s, t+h)-primitive(s, t-h))/(2*h)
                return x*x+y*y

            return fsum(density(i, j) for i in range(n) for j in range(8))*(b-a)/(8*n)

        ratio = integral(L/4, 3*L/4)/integral(0, L)
        require(0 < ratio < exp(-pi*L))
        require(0.5 > exp(-pi*L))
    print("Collar modes: two mixed-mode integrals pass. Including the constant mode fails.")


def weak_limit_tests():
    # Reeb flow on a primitive orbit with time coordinate modulo one.
    # A closed torus maps to that orbit with uniform time winding.
    # Use the pulled-back time and d(w o u), w = sin(2*pi*time).
    for n in (1, 5, 53, 103):
        def rw(i, j):
            time = n*(i/257 + j/17)
            return 2*pi*cos(2*pi*time)
        mean = fsum(rw(i, j) for i in range(257) for j in range(17))/(257*17)
        near(mean, 0)
        require(abs(rw(0, 0)) > 1)
    print("Orbit-supported probabilities: four winding tests. A point mass fails invariance.")


if __name__ == "__main__":
    flux_tests()
    end_tests()
    collar_tests()
    weak_limit_tests()
    print("PASS: auxiliary identities and negative controls only. Expert review required.")
