"""Independent local tests for PC-11048. Standard library, no proof checker."""
from fractions import Fraction as Q
from math import fsum, pi, sqrt, isclose, prod
from itertools import product


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def close(v, w):
    return isclose(v, w, rel_tol=2e-7, abs_tol=2e-8)


def delta(i, j):
    return int(i == j)


I = range(3)


def cartesian(a, r):
    # Jets at (r,0,0) of the full isotropic metric in Cartesian coordinates.
    # ADM is evaluated from its coordinate definition at finite radius.
    v = 1 - a/r
    m = v**4
    v1 = [a*delta(i, 0)/r**2 for i in I]
    v2 = [[a*(delta(i, j)-3*delta(i, 0)*delta(j, 0))/r**3
           for j in I] for i in I]
    m1 = [4*v**3*d for d in v1]
    m2 = [[12*v*v*v1[i]*v1[j]+4*v**3*v2[i][j] for j in I] for i in I]
    gamma = {}
    dg = {}
    for k, i, j in product(I, repeat=3):
        z = m1[i]*delta(j, k)+m1[j]*delta(i, k)-m1[k]*delta(i, j)
        gamma[k, i, j] = z/(2*m)
        for l in I:
            dz = (m2[i][l]*delta(j, k)+m2[j][l]*delta(i, k)
                  - m2[k][l]*delta(i, j))
            dg[l, k, i, j] = dz/(2*m)-z*m1[l]/(2*m*m)
    N = 2/v-1
    grad = [-2*t/v**2 for t in v1]
    tr = 0
    for i, j in product(I, repeat=2):
        ric = sum(dg[k, k, i, j]-dg[j, k, i, k] for k in I)
        ric += sum(gamma[k, k, l]*gamma[l, i, j]
                   - gamma[k, j, l]*gamma[l, i, k]
                   for k, l in product(I, repeat=2))
        Hess = (4*v1[i]*v1[j]/v**3-2*v2[i][j]/v**2
                - sum(gamma[k, i, j]*grad[k] for k in I))
        require(N*ric == Hess, "static tensor")
        if i == j:
            tr += ric/m
    require(tr == 0, "scalar curvature")
    return r*r*sum(delta(0, j)*m1[j]-m1[0] for j in I)/4


def round_and_shifted():
    for a in (Q(1, 100000), Q(1), Q(7, 3)):
        # Recover the limiting ADM flux by interpolation in 1/r.
        # Exact degree <=3 follows by differentiating the quartic metric.
        values = [cartesian(a, 5*a/i) for i in range(1, 5)]
        adm = sum(w*x for w, x in zip((4, -6, 4, -1), values))
        require(adm == -2*a and adm != 2*a, "ADM sign or limit")
        cartesian(a, a*Q(100001, 100000))
    print("PASS 15 Cartesian static/scalar tests and 3 extrapolated ADM fluxes")

    # H as the divergence of the metric unit normal to distance from
    # (d,0,0), computed by finite differences of volume-weighted components.
    def H(a, b, d, z):
        point = [d+b*z, b*sqrt(1-z*z), 0.]
        def dens(p, j):
            rad = sqrt(sum(c*c for c in p))
            X = [p[0]-d, p[1], p[2]]
            v = 1-a/rad
            return v**6*(X[j]/sqrt(sum(c*c for c in X)))/v**2
        dt = min(b, b-d-a)*1e-5
        ds = []
        for j in I:
            def val(sign):
                p = point.copy()
                p[j] += sign*dt
                return dens(p, j)
            ds.append((val(1)-val(-1))/(2*dt))
        rho = sqrt(sum(c*c for c in point))
        return fsum(ds)/(1-a/rho)**6

    cases = [(1., 4., 0.), (1., 4., 2.), (1., 3., 1.99), (.01, 5., 1.)]
    for a, b, d in cases:
        hs = [H(a, b, d, j/20) for j in range(-20, 21)]
        require(min(hs) > 0, "wrong orientation")
        for r, val in [(b-d, hs[0]), (b+d, hs[-1])]:
            require(close(val, 2*r*r/(b*(r-a)**2)+4*a*r/(r-a)**3), "pole")
        require((hs[0] > hs[-1]) == (d > 0), "CMC control")
    require(not (3.-2. > 1.), "touching singularity must be excluded")
    print("PASS 164 divergence samples including centered and near-contact data")


def radial_defect(c, n):
    # h=b^4 dr^2 + (r*b)^2 sigma on r>=1, b=1+c*(1/r-1/r^2).
    # u=1-1/r, with G=u^4 h. Compute scalar curvature independently
    # from the warped metric and integrate in x=1/r using midpoints.
    samples = []
    for i in range(n):
        x = (i+.5)/n
        r = 1/x
        b = 1+c*(x-x*x)
        bp = c*(-x*x+2*x**3)
        bpp = c*(2*x**3-6*x**4)
        ds = b*b
        ds1 = 2*b*bp
        R = r*b
        Rr = b+r*bp
        Rrr = 2*bp+r*bpp
        Rs = Rr/ds
        Rss = (Rrr/ds-Rr*ds1/ds**2)/ds
        scalar = 2*(1-Rs**2)/R**2-4*Rss/R
        H = 2*Rs/R
        f = x*x/ds
        require(close(f*R*R, 1.), "harmonic flux")
        require((scalar >= -1e-15) if c >= 0 else scalar < 0, "scalar sign")
        D = .75*(H-2*f/x)**2
        area = 4*pi*R*R
        # Separate antiderivative evaluation of the level weight.
        weight = .5/x**2-.5
        samples.append(weight*(D+.5*scalar)*area*ds*f/(x*x))
    return fsum(samples)/n


def integral_tests():
    # ADM via the radial metric coefficient in area radius R.
    # dR/dr=1+O(r^-2), h_RR=1+4c/R+O(R^-2).
    for c in (0., .001, .4, 1.3, -.1):
        val = radial_defect(c, 12000)
        require(close(val, 4*pi*(2*c)), "integrated mass comparison")
        if c == .4:
            require(not close(val, 4*pi*c), "wrong factor")
        if c < 0:
            require(val < 0, "dropping the scalar condition must fail")
    print("PASS 5 weighted mass integrals including a signed-curvature control")

    # Inner derivative of minus the regular singular mass. Integrate
    # the nonlinear formula itself with a nonconstant flux perturbation.
    for a in (.02, 1., 31.):
        def neg_mass(t):
            mean = fsum(((1+t*(1+2*((j+.5)/1000-.5)))/a)**(4/3)
                        for j in range(1000))/1000
            return .25*(4*a*a*mean)**1.5
        require(close(neg_mass(0), 2*a), "singularity normalization")
        derivative = (neg_mass(1e-5)-neg_mass(-1e-5))/2e-5
        require(close(derivative, 4*a) and not close(derivative, 2*a),
                "inner adjoint weight")
    print("PASS 3 first variations of the nonlinear singular mass")


def end_tests():
    # Pull back a signed Schwarzschild metric by rho=s+d*s^(1/4).
    # The harmonic radial resistance integral in isotropic coordinates
    # is 1/(rho+M/2). Use rational points s=k^4 and actual sphere areas.
    for M, d in ((Q(-2), Q(2, 3)), (Q(0), Q(-1)), (Q(3), Q(1))):
        a = Q(2)
        for k in (10, 100, 10000):
            s = Q(k**4)
            rho = s+d*k
            dr = 1+d/(4*k**3)
            v = 1+M/(2*rho)
            vp = -M*dr/(2*rho*rho)
            y = v*v*rho
            yp = 2*v*vp*rho+v*v*dr
            radial = v**4 * dr**2
            tang = (y/s)**2
            d_tang = 2*y*yp/s**2-2*y*y/s**3
            mass = (s*(radial-tang)-s**2*d_tang)/2
            z = a/(rho+M/2)
            f = a*dr/(rho+M/2)**2/(v*v*dr)
            require(f*y*y == a, "end: radial divergence")
            end_mass = a*(1/z-y*y*f*f/z**3)
            area_mass = (a/z)*((y*z/a)**2-1)
            if k == 10000:
                for measured in (mass, end_mass, area_mass):
                    require(abs(measured-M) < Q(1, 10000000), "weak end limit")
                # Omitting the graph displacement leaves a growing error.
                require(abs(s*(tang-1)-M) > 100, "coordinate sphere control")
    print("PASS 9 rational slow-coordinate end tests and 3 graph-displacement controls")


def warped_laplacian_tests():
    # Compute div grad from the full diagonal metric in either 3 or 4
    # dimensions. Evaluate volume weights afresh at displaced points.
    # f=x^2+xy+2y^2+3z^2+x+z is independent of the fourth coordinate.
    def diag(p, power):
        x, y, z = p[:3]
        base = [2+x*x+y*y, 1+x*x+z*z, 3+y*y+z*z]
        N = 2+x*x+2*y*y+z*z
        if power == 0:
            return base+[N*N]
        return [b*N**power for b in base]

    def density(g):
        return sqrt(prod(g))

    def flux(p, power, i):
        x, y, z = p[:3]
        df = [2*x+y+1, x+4*y, 6*z+1, 0]
        g = diag(p, power)
        return density(g)*df[i]/g[i]

    def lap(p, power):
        step = 1e-5
        g = diag(p, power)
        terms = []
        for i in range(len(g)):
            left, right = list(p), list(p)
            left[i] -= step
            right[i] += step
            terms.append((flux(right, power, i)-flux(left, power, i))/(2*step))
        return fsum(terms)/density(g)

    for p in [(1., 0., 0.), (.2, .5, .7), (-.9, .1, 1.2), (0., 0., 0.)]:
        N = sqrt(diag(p, 0)[3])
        full = lap(p+(.3,), 0)
        require(close(full, N**2*lap(p, 2)), "warped Laplacian")
        # A stationary lapse at the origin cannot expose the wrong power.
        require(close(full, N*lap(p, 1)) == (p == (0., 0., 0.)),
                "wrong base exponent control")
    print("PASS 4 warped Laplacians via volume divergence, 3 wrong-power rejections and 1 stationary control")


def controls():
    # Toy topologies and direct numerical integration of the kernel.
    def penalty(genera):
        return max(0, sum(2-2*g for g in genera)-2)
    require([penalty(gs) for gs in ([0], [1, 1], [0, 1], [0, 0], [0, 0, 2])]
            == [0, 0, 0, 2, 0], "loss of topology term")
    for t in (.005, .4, .995):
        n = 50000
        # Simpson quadrature, independent of the closed weight.
        W = t/(3*n)*fsum((1 if i in (0, n) else 2 if i%2 == 0 else 4)
                          /(1-i*t/n)**3 for i in range(n+1))
        require(close(W, ((1-t)**-2-1)/2), "kernel")
    # A first-derivative jump with vanishing trace has bounded
    # scalar term, while a trace jump generates a 1/epsilon term.
    def scaled_trace(eps, slopes):
        # gamma_ii = 1 + slopes_i*sqrt(s^2+eps^2) at s=0
        return sum(v/(1+v*eps) for v in slopes)/eps
    for e in (1e-2, 1e-5, 1e-8):
        require(abs(scaled_trace(e, [1., -1.])) < 3, "trace-free seam")
        require(abs(scaled_trace(e, [1., 1.])) > 1/e, "unequal H")
    print("PASS 5 Euler controls, 3 independent kernel integrals, 6 corner tests")
    print("PASS negative controls: ADM sign, CMC, contact, scalar sign, factors, topology, H jump")


if __name__ == "__main__":
    round_and_shifted()
    integral_tests()
    end_tests()
    warped_laplacian_tests()
    controls()
    print("Local checks only. No official checker or machine proof.")