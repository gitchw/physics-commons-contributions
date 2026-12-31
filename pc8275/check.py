"""Deterministic consistency and negative tests for PC-8275. Standard library."""
from cmath import sin, cos, sinh, cosh
from math import pi, sqrt, tanh, factorial
from fractions import Fraction as F


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def dx(f, x):
    # Real on the real axis. No subtraction in the real component.
    h = 1.0e-19
    return f(x + 1j*h).imag / h


def quadrature(f):
    # Integrate at fractional heights with composite Simpson quadrature.
    m = 256
    return (f(0) + f(1) + sum((2 + 2*(i % 2))*f(i/m)
                               for i in range(1, m))) / (3*m)


def wave(x, y, t, eps=0):
    # Velocity from an explicit harmonic potential with Neumann bed.
    u = 0.08 + 0.02*t
    w = 0
    for l, a, b in [(1, 0.07+0.03*t, 0.01), (2, -0.017, 0.024*t),
                    (3, 0.008*eps, -0.017*eps)]:
        u += l*(a*cos(l*x)-b*sin(l*x))*cosh(l*(y+1))/cosh(l)
        w += l*(a*sin(l*x)+b*cos(l*x))*sinh(l*(y+1))/cosh(l)
    return u, w


def graph(x, t, eps=0):
    y = 0.12*cos(x-t) + 0.04*sin(2*x+t) + eps*cos(3*x+t)
    s = -0.12*sin(x-t) + 0.08*cos(2*x+t) - 3*eps*sin(3*x+t)
    return y, s


def traces(x, t, eps=0):
    y, s = graph(x, t, eps)
    u, w = wave(x, y, t, eps)
    v = u+s*w
    g = w-s*u
    # Bernoulli kinetic energy minus work at the moving surface.
    R = y+(u*u+w*w)/2-w*g
    return y, v, g, R, u, w


def integrals(x, t):
    y, _, _, R, _, _ = traces(x, t)
    def velocities(r):
        return wave(x, -1 + r*(1+y), t)
    mass = (1+y)*quadrature(lambda r: velocities(r)[0])
    stress = (1+y)*quadrature(lambda r: (velocities(r)[0]**2-velocities(r)[1]**2)/2)
    return mass, y*R-y*y/2+stress


def independent_graph_checks():
    correct, bad, shape, badshape = [], [], [], []
    for i in range(13):
        x, t = 0.37*i-1.3, 0.13*i-0.2
        y, v, g, R, V, B = traces(x, t)
        f = dx(lambda z: traces(x,z)[0], t)-g
        h = dx(lambda z: traces(x,z)[1], t)+dx(lambda z: traces(z,t)[3], x)
        p_t = dx(lambda z: traces(x,z)[0]*traces(x,z)[1], t)
        q_x = dx(lambda z: integrals(z,t)[0], x)
        j_x = dx(lambda z: integrals(z,t)[1], x)
        correct += [abs(q_x+g), abs(v*f+y*h-p_t-j_x)]
        bad.append(abs(v*f+y*h-p_t-j_x-y*graph(x,t)[1]))

        # Vary BOTH the physical graph and a harmonic potential. Its trace
        # variation minus B times the graph variation is the l=3 harmonic.
        s = graph(x,t)[1]
        du, dw = [a-b for a,b in zip(wave(x,y,t,1),wave(x,y,t,0))]
        normal = dw-s*du
        dg = dx(lambda z: traces(x,t,z)[2], 0)
        dR = dx(lambda z: traces(x,t,z)[3], 0)
        e = cos(3*x+t)
        pred = normal-dx(lambda z: traces(z,t)[4]*cos(3*z+t), x)
        vb_x = dx(lambda z: traces(z,t)[5], x)
        # δR + B δG = (1 + V B_x) e + V D(b) with b at fixed height,
        # evaluated as a trace on the original graph.
        shape += [abs(dg-pred),abs(dR+B*dg-(1+V*vb_x)*e-V*(du+s*dw))]
        badshape.append(abs(dg-normal))
    require(max(correct)<1e-9, "mass or momentum")
    require(max(bad)>1e-4, "missing gravitational flux undetected")
    require(max(shape)<3e-13, "shape or good unknown")
    require(max(badshape)>1e-2, "missing transport term undetected")
    print("PASS 13 moving graphs, direct vertical integration, mass and momentum < 1e-9")
    print("PASS graph and harmonic variations, both linearizations < 3e-13")
    print("REJECT missing gravitational flux and missing shape transport")


def raw_cell(theta, l, a, b):
    # Exact bulk harmonic with graph amplitude a. Here the trace of the
    # tangential derivative varies with the shape, even for fixed b.
    y = a*cos(l*theta)
    s = -l*a*sin(l*theta)
    u = b*cos(l*theta)*cosh(l*(1+y))/cosh(l)
    w = b*sin(l*theta)*sinh(l*(1+y))/cosh(l)
    v = u+s*w
    return y, v, w-s*u, y+(u*u+w*w)/2-w*(w-s*u)


def cell_tests():
    c = sqrt(tanh(1))
    for l in [1,2,3,6]:
        def outputs(a,b):
            vals = [0,0]
            for i in range(64):
                x = 2*pi*i/64
                g = raw_cell(x,l,a,b)[2]
                vals[0] += (-c*dx(lambda z: raw_cell(z,l,a,b)[0], x)-g)*sin(l*x)/32
                vals[1] += dx(lambda z: raw_cell(z,l,a,b)[3]
                              - c*raw_cell(z,l,a,b)[1], x)*sin(l*x)/32
            return [z.real for z in vals]
        eps = 1e-6
        cols = []
        for a,b in [(eps,0),(0,eps)]:
            cols.append([(p-m)/(2*eps) for p,m in zip(outputs(a,b),outputs(-a,-b))])
        det = cols[0][0]*cols[1][1]-cols[0][1]*cols[1][0]
        require(abs(det-l*(l*c*c-tanh(l)))<1e-8,"independent determinant")
        require(abs(det)<1e-8 if l==1 else det>0.1*l*l,"harmonic selection")
    print("PASS exact harmonic traces and central differences, modes 1, 2, 3, 6")
    print("REJECT treating the unbordered first harmonic as invertible")

    def moment(a):
        return sum((lambda t: t[0]*t[1])(raw_cell(2*pi*i/64,1,a,a/c))
                   for i in range(64)).real/64
    step = 1e-6
    def jac(a):
        return (moment(a+step)-moment(a-step))/(2*step)
    require(abs(jac(0))<1e-12 and abs(jac(1e-3)/1e-3-1/c)<1e-5,"moment")
    print("PASS tangent family moment slope at a=0.001 and degeneracy at a=0")
    # Lift directional derivative at exact and near resonance.
    for delta in [0.125,0.125+1e-9,0.113]:
        xi = 1-8*delta
        value = quadrature(lambda r: xi**2*(cosh(xi*r)**2+sinh(xi*r)**2)/cosh(xi)**2)
        require(abs(value-xi*tanh(xi))<1e-12,"flat energy")
        require(1+value.real>0.99, "noncoercive low mode")
    require((1-8*0.125)==0, "zero frequency test")
    print("PASS lifted flat energy at zero, near-zero and ordinary frequencies")
    print("REJECT inverting the lifted derivative on all nonconstant torus modes")


def accounting():
    def weight(j,l):
        return F(factorial(j+l),factorial(l))
    for j in range(8):
        for l in range(8):
            require((l+1)*weight(j,l+1)==weight(j+1,l),"time jet")
            require((j+l+1)*weight(j,l)==(l+1)*weight(j,l+1),"mean evolution")
            for m in range(8):
                for n in range(8):
                    require(weight(j,l)*weight(m,n)<=weight(j+m,l+n),"algebra")
    print("PASS 4096 factorial products and 64 pairs of derivative weights")

    def margins(high):
        # Cutoff exponent is measured relative to the current N_j.
        target = -120*F(3,2)
        smooth = (32-8) + (-120+2)
        tail = 32-(high-12)+2+F(2,3)*high
        return target-(2+tail), target-(2+2*smooth)
    a,b = margins(800)
    require(min(a,b)>0 and min(margins(600))<0, "smoothing")
    print("PASS exponent margins at order 800, tail", a, "and quadratic", b)
    print("REJECT closing these bounds at high order 600")

    for d in [0.1,0.01,0.001]:
        # At t=1/d choose the unperturbed phase zero.
        require(abs(cos(d*d/d)-1)<=d and abs(cos(d/d)-1)>0.4,"phase")
    print("REJECT dropping an arbitrary order-delta frequency shift at time 1/delta")


if __name__ == "__main__":
    independent_graph_checks()
    cell_tests()
    accounting()
    print("Consistency tests only. No numerical check of Euler existence or validity.")
