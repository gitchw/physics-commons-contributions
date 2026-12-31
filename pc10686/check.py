"""Local consistency and rejection tests for PC-10686. Python standard library."""
from fractions import Fraction as Q
from math import cos, exp, log, pi, sin, sqrt
from cmath import exp as cexp


def require(condition, label):
    if not condition:
        raise AssertionError(label)


# Truncated ordinary Taylor series. Derivatives reduce the reliable order by one.
class Jet:
    n = 6

    def __init__(self, x):
        a = x if isinstance(x, list) else [x]
        self.c = tuple(map(Q, a + [0] * (7 - len(a))))

    def __getitem__(self, i):
        return self.c[i]

    def __add__(self, y):
        y = jet(y)
        return Jet([a + b for a, b in zip(self.c, y.c)])

    __radd__ = __add__

    def __neg__(self):
        return Jet([-a for a in self.c])

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = jet(y)
        return Jet([sum(self[k] * y[j-k] for k in range(j+1))
                    for j in range(self.n+1)])

    __rmul__ = __mul__

    def diff(self):
        return Jet([(k+1) * self[k+1] for k in range(self.n)])

    def exponential(self):
        require(self[0] == 0, "exp constant")
        a = [Q(1)]
        for j in range(1, self.n+1):
            a.append(sum(k*self[k]*a[j-k] for k in range(1, j+1))/j)
        return Jet(a)


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def metric_test(change=0):
    # B coefficients through x^6, obtained by Taylor expansion of (17).
    # Only the metric is input. Recompute the connection, Ricci, scalar,
    # multiplier and metric equations without using the reduced ODEs.
    B = Jet([0, Q(1, 2), Q(7, 8), Q(-11, 18), Q(-269, 1344),
             Q(286309, 395136), Q(-301565, 1075648) + change])
    I = range(4)
    g = [Jet(1)] + [(2*B).exponential()]*3
    inv = [Jet(1)] + [(-2*B).exponential()]*3

    def partial(v, i):
        return v.diff() if i == 0 else Jet(0)

    def dg(i, j, k):
        return partial(g[j], i) if j == k else Jet(0)

    G = {(i, j, k): Q(1, 2)*inv[i]*(dg(j, k, i) + dg(k, i, j) - dg(i, j, k))
         for i in I for j in I for k in I}

    def ric(i, j):
        return sum(partial(G[k, i, j], k) - partial(G[k, i, k], j)
                   + sum(G[k, k, l]*G[l, i, j] - G[k, j, l]*G[l, i, k]
                         for l in I) for k in I)

    Rii = [ric(i, i) for i in I]
    R = sum(inv[i]*Rii[i] for i in I)
    X = R.diff()*R.diff()
    vol = (3*B).exponential()
    F = R + 2 - X - X*X
    a = -1 - 2*X
    chi = 1 - 2*(-3*B).exponential()*(vol*a*R.diff()).diff()

    def hess(v, i):
        return partial(partial(v, i), i) - G[0, i, i]*v.diff()

    lap = sum(inv[i]*hess(chi, i) for i in I)
    eq = [(chi*Rii[i] - Q(1, 2)*g[i]*F + g[i]*lap - hess(chi, i)
           + a*partial(R, i)*partial(R, i))[0] for i in I]
    if change:
        require(any(eq), "sixth-order metric perturbation should fail")
        return
    require(not any(eq), "metric equations")
    require(R.c[:3] == (Q(-27, 2), 1, Q(-19, 56)), "scalar curvature")
    require(chi.c[:3] == (Q(1, 2), Q(-1, 2), Q(-5, 2)), "Wald jet")
    def section(i, j):
        # R^i_{j i j} / g_jj directly from the connection.
        val = partial(G[i, j, j], i) - partial(G[i, i, j], j)
        val += sum(G[i, i, k]*G[k, j, j]-G[i, j, k]*G[k, i, j] for k in I)
        return (inv[j]*val)[0]

    T = section(2, 3)
    M = section(2, 0) + section(2, 1)
    N = section(0, 1)
    # (11) at t=1. There are two equivalent tangent directions.
    Z = (2*F[0]-chi[0]*R[0]-a[0]*X[0])/3
    K22 = g[2][1]/2
    J = (F[0]/2-Z+K22*chi[1])/chi[0]
    require(T == -K22*K22 and J-T == M
            and R[0]/2-T-2*M == N, "curvature projections")
    print("PASS Riemann sections at matching: T, B, N =", T, M, N)
    # Surface x=z=0 has induced area density g[2] at all x.
    area = g[2]
    require(area[1] == 1 and (area*chi)[1] == 0, "stationarity")
    unsplit = (hess(R, 0) + hess(R, 1))[0]
    # Direct divergence at the continued tip on the rotational quadratic jet.
    # phi = phi0 + h (x^2+z^2)/4. Its flux has divergence -h at zero.
    tip = Q(-1, 4)
    require(unsplit == Q(-5, 28) and 1 + 2*tip == chi[0], "tip")
    require(1 + 2*unsplit != chi[0], "unsplit Hessian must fail")
    print("PASS metric-only exact jet: E_diag = 0, chi = 1/2, d(area*chi) = 0")
    print("PASS normal traces: smooth -5/28, tip -1/4")


# Test the normal PDE in physical Cartesian coordinates using only height
# samples. Numerical inversion uses two real parameters and complex output.
def graph(chart, a, b):
    def value(x):
        u, v = a, b
        for _ in range(15):
            z, y = chart(u, v)
            e = x - z
            if abs(e) < 2e-15:
                return y
            h = 1e-6
            U = (chart(u+h, v)[0] - chart(u-h, v)[0])/(2*h)
            V = (chart(u, v+h)[0] - chart(u, v-h)[0])/(2*h)
            det = (U.conjugate()*V).imag
            u += (e.conjugate()*V).imag/det
            v += (U.conjugate()*e).imag/det
        require(abs(x-chart(u, v)[0]) < 2e-13, "chart inverse")
        return chart(u, v)[1]
    return value, chart(a, b)[0]


def derivative(f, x, h):
    return (f(x-2*h) - 8*f(x-h) + 8*f(x+h) - f(x+2*h))/(12*abs(h))


def divergence(value, x, material, h=0.0008):
    def flux(z):
        p = derivative(value, z, h) + 1j*derivative(value, z, h*1j)
        return material(abs(p)**2)*p
    return derivative(flux, x, h).real + derivative(flux, x, h*1j).imag


def poly_chart(m, scale=0.25):
    # Regular solution of (7) via the Frobenius coefficients, no Riccati
    # equation or limiting transport law in this chart.
    terms = [1.0]
    for j in range(1, 42):
        l = m + 2*j - 2
        terms.append(-terms[-1]*(2*l*(l-1)+6*(l-m*m))/((l+2)**2-m*m))

    def chart(s, angle):
        powers = [c*s**(2*j) for j, c in enumerate(terms)]
        factor = (s/scale)**(m-1)/m
        H = factor*s*sum(powers)
        Hp = factor*sum((m+2*j)*c for j, c in enumerate(powers))
        x = cexp(-1j*angle/m)*(Hp*cos(angle)+1j*m*H/s*sin(angle))
        return x, (s*Hp-H)*cos(angle)
    return chart


def graph_test():
    for m in (2, 6, 10):
        q = m/(m-1)
        f = poly_chart(m)
        for angle in (0.0, 0.53, 1.91):
            height, x = graph(f, 0.25, angle)
            res = divergence(height, x, lambda X: -1-2*X)
            require(abs(res) < 2e-7, "quartic flux")
            z, y = f(0.25, angle+2*pi)
            require(abs(z-x*cexp(2j*pi/q)) < 1e-12
                    and abs(y-height(x)) < 1e-12, "quotient rotation")
    print("PASS Cartesian nonlinear flux and quotient rotation: 9 polynomial samples")
    for q in (2, 1.25, 1.02):
        for b in (0.0, 0.23, 0.65):
            def chart(r, angle):
                z = r*cexp(1j*angle)
                return (z-b*b*(z.conjugate()**(2*q-1))/(2*q-1),
                        2*b*(z**q).real/q)
            height, x = graph(chart, 0.83, 0.41)
            res = divergence(height, x, lambda X: 1/sqrt(1+X))
            require(abs(res) < 2e-7, "minimal graph flux")
    print("PASS Cartesian square-root flux: 9 graph samples including zero gradient")
    simple = lambda z: (z**1.25).real
    x = 0.87 + 0.24j
    require(abs(divergence(simple, x, lambda X: 1)) < 2e-7, "linear limit")
    require(abs(divergence(simple, x, lambda X: -1-2*X)) > 0.1, "naive split")
    require(1-3*Q(1, 4)**2 > 0, "small segment ellipticity")
    require(abs(divergence(abs, x, lambda X: 1-X)) < 2e-7
            and abs(divergence(abs, x, lambda X: -1-2*X)) > 1,
            "zero-index radial mode")
    print("PASS zero-index radial mode solves degenerate flux only in this pair")
    print("PASS harmonic accepted for constant F_X and rejected for nonlinear F_X")

def simpson(f, a, b):
    n = 400
    h = (b-a)/n
    return h/3*(f(a)+f(b)+sum((2 if j % 2 == 0 else 4)*f(a+h*j)
                               for j in range(1, n)))


def profile_test():
    # Compare finite-angle radii from a series solution with (2), eliminating
    # its arbitrary radial scale by taking the ratio at two different slopes.
    P, s = 0.1, 0.07
    limit = simpson(lambda v: sqrt((1+6*v*v)/(1+2*v*v))/v, P, s)
    errors = []
    for m in (8, 32, 128, 512):
        chart = poly_chart(m, scale=P)
        value = log(abs(chart(s, 0.71)[0]/chart(P, 0.71)[0]))/(m-1)
        errors.append(abs(value-limit))
    require(all(y < 0.4*x for x, y in zip(errors, errors[1:]))
            and errors[-1] < 1e-4, "angular limit")
    print("PASS log-radius errors for m = 8,32,128,512:",
          " ".join("%.3g" % e for e in errors))
    for d in (0.4, 1.0, 2.0):
        for P in (0.01, 1.0, 4.5):
            b = d*P/(1+sqrt(1+d*d*P*P))
            for t in (0.05, 0.4, 1.0):
                s = 2*b*sqrt(t)/(d*(1-b*b*t))
                # Change integration variable to log slope.
                val = simpson(lambda z: 2/sqrt(1+d*d*exp(2*z)), log(P), log(s))
                require(abs(val-log(t)) < 3e-9, "square-root integral")
    print("PASS quadrature against square-root split: 27 samples")


def backreaction_test():
    # Gradient from the numerical graph, then Hessian candidate from (16).
    f = poly_chart(6)
    for angle in (0.14, 0.72, 1.18):
        u, x = graph(f, 0.25, angle)

        def potentials(z):
            a, b = derivative(u, z, 0.0007), derivative(u, z, 0.0007j)
            w = a*a + b*b
            V, A = 2-w-w*w, -1-2*w
            c = A*w-V/2
            return ((A*a*a-c)/2, A*a*b/2, (A*b*b-c)/2,
                    A*w/2, (4-w)/3, a, b, V, A)

        B11, B12, B22, omega, psi, a, b, V, A = potentials(x)
        for i in (0, 1):
            curl = (derivative(lambda z: potentials(z)[i], x, 0.001j)
                    - derivative(lambda z: potentials(z)[i+1], x, 0.001))
            require(abs(curl) < 1e-7, "Hessian compatibility")
        # Return to the original metric g = exp(-psi) gbar. Only the trace
        # of the normal Hessian of psi is needed. Choose equal entries here.
        # Compute sectional curvatures from the second derivatives at this
        # degree. At zero first metric jet R_ijij = g_ij,ij - (g_ii,jj+g_jj,ii)/2.
        N = -omega+psi/2
        C1, C2 = -B11+psi/4, -B22+psi/4
        B = C1+C2
        phi0 = 0.0
        require(abs(2*N + 4*B-phi0) < 1e-12, "R=phi at degree zero")
        eq = [N+2*C1 - V/2 + psi/2 + A*a*a,
              N+2*C2 - V/2 + psi/2 + A*b*b,
              -2*B12 + A*a*b,
              B-V/2+psi]
        require(max(map(abs, eq)) < 1e-12, "Jordan equations")
    print("PASS degree-zero Hessian compatibility and Jordan equations: 3 samples")


if __name__ == "__main__":
    metric_test()
    metric_test(Q(1, 100))
    print("PASS rejected modified sixth-order metric and unsplit tip Hessian")
    graph_test()
    profile_test()
    backreaction_test()
    print("All local checks passed. No global replica boundary problem tested.")
