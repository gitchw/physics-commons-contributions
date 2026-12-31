"""Exact checks for the belt extensions. No I/O except the printed report."""
from fractions import Fraction as F
import sympy as s

R = s.Rational
x, y, z, u, w, v, mu, H = s.symbols("x y z u w v mu H", positive=True)
q, t, k = s.symbols("q t k", real=True)


def require(test, name):
    if not test:
        raise ValueError(name)


def zero(expr, name):
    require(s.factor(expr) == 0, name)


def onset(denom=70875):
    f2, f3, f4, t0, t1, h = s.symbols("f2 f3 f4 t0 t1 h")

    def average(expr):
        return s.integrate(expr, (q, -1, 1))

    jet = f2*(h*q)**2/2 + f3*(h*q)**3/6 + f4*(h*q)**4/24
    line = (jet.subs(q, 1)*(1+q) + jet.subs(q, -1)*(1-q))/2
    E = s.cancel((jet-line)/h**2)
    U = s.expand(average(E*(t0+h*q*t1)))
    W = s.expand(average(q*E*(t0+h*q*t1))/h)
    zero(U.coeff(h, 0)+2*t0*f2/3, "mean")
    zero(W.coeff(h, 0)+2*t0*f3/45+2*t1*f2/15, "odd moment")
    zero(U.coeff(h, 2).subs(f3, 0)+t0*f4/15, "mean width derivative")
    # With B=1 solve for the leading second derivative divided by h^2.
    rel = s.expand(U.subs({f2: t*h*h, f3: 0, f4: -1})).coeff(h, 2)
    rate = s.solve(rel, t)[0]
    zero(rate-R(1, 10), "width")
    shape = s.cancel(E.subs({f2: rate*h*h, f3: 0, f4: -1})/h**2)
    zero(shape+(5*q**4-6*q*q+1)/120, "quartic")
    for sign in (1, -1):
        zero(s.diff(shape, q).subs(q, sign)+R(sign, 15), "jump")
        zero(shape.subs(q, sign/s.sqrt(5)), "crossing")
    zero(average(shape**2)/2-R(2, denom), "loss coefficient")


def direction(num=18):
    g = z/(z*z+u*u)**R(3, 2)
    a = (2*t*t-1)/(1+t*t)**R(5, 2)
    zero(s.diff(g, z)+a.subs(t, z/u)/u**3, "axial derivative")
    zero(s.diff(g, z, 2)-3*z*(2*z*z-3*u*u)/(z*z+u*u)**R(7, 2), "axial curvature")
    zero(s.diff(a, t)-3*t*(3-2*t*t)/(1+t*t)**R(7, 2), "mode")
    part1 = 4*(2*x+1)/(2*x-1)**2
    part2 = 5*(1-x)/(1+x)**2
    zero(s.diff(-s.log(a), t, 2)-(part1+part2).subs(x, t*t), "log curvature")
    zero((part1+part2).subs(x, R(3, 2))-R(num, 5), "mode curvature")
    zero(s.diff(part1, x)+8*(2*x+3)/(2*x-1)**3, "first decrease")
    zero(s.diff(part2, x)-5*(x-3)/(1+x)**3, "second decrease")
    zero(part1.subs(x, 3)-R(28, 25), "far bound")
    # x^3=z and y^3=1-z for the formulas at equal one-pole fields.
    radius2 = x*x*y*y*(x*x+y*y)
    zero((x**6+radius2)*y*y-(y**6+radius2)*x*x, "threshold")
    zero(x**4+x*x*y*y+y**4-(x*x-x*y+y*y)*(x*x+x*y+y*y), "factorization")
    zero((x+y)**3-3*x*y*(x+y)-x**3-y**3, "cube relation")
    zero((1-t)**3-(1-3*t)-t*t*(3-t), "cube inequality")


def tilt(cost=2):
    # x and y are independent pole distances. Their sum is one in the slab.
    def dz(expr):
        return s.diff(expr, x)-s.diff(expr, y)

    far = v*y/(y*y+u*u)**R(3, 2)
    kernel = w*x/(x*x+u*u)**R(3, 2)+far
    Q = u*(kernel-mu)
    zero((u-x*k)*s.diff(Q, u) + Q+x*(dz(Q)+k*s.diff(Q, u))
         -u*((x+y)*dz(far)-cost*mu), "homogeneity")
    U = u/s.sqrt(z*z+u*u)
    zero(z*u/(z*z+u*u)**R(3, 2)+(1-z)*(s.diff(U, z)+k*s.diff(U, u))
         -z*z*(u+(1-z)*k)/(z*z+u*u)**R(3, 2), "pole inequality")
    primitive = mu*z**3/3-z-v*(z/(1-z)+2*s.log(1-z))
    zero(s.diff(primitive, z)-(mu*z*z-(1-v)-v*z*z/(1-z)**2), "gap primitive")
    zero(s.integrate(2*x*x*(1-x/H), (x, 0, H))-H**3/6, "tent")
    zero(4*(1-t)**2/3+4*t*t-1-(4*t-1)**2/3, "pivot square")
    zero(1-3*z+3*z*z-(3*(z-R(1, 2))**2+R(1, 4)), "far derivative")


def constants(terms=4):
    require(F(9, 10)/F(9, 70)-3 == 4 and F(9, 10)/F(1, 10)-3 == 6, "volume")
    require(F(1, 10)**(-1)-1 == 9, "split")
    log_low = 2*sum(F(5, 9)**(2*i+1)/(2*i+1) for i in range(terms))
    require(log_low > F(5, 4), "log margin")
    C = F(5, 7)
    slope = C**3/3
    intercept = 6*slope-C
    require(C/(1-C) == F(5, 2) and intercept == F(5, 343), "primitive cutoff")
    require(F(2, 5)**2 < F(1, 6) < (F(1, 2)-F(11, 120))**2, "half width")
    require(intercept > F(4, 3)*4*F(1, 10)**3/3 and slope > F(1, 9), "comparison")
    require(F(11, 120)**3/18 > F(1, 24000) and F(6, 48000) == F(1, 8000), "modulus")
    # Independent coarser split. On c>19d/20 the positive contribution
    # is at most (1/20)^2 times d-c < 1/40.
    center = (6-F(20, 9)**2)*F(1, 10)**3/12
    edge = F(1, 20)**2*F(1, 40)
    require(center == F(43, 486000) and edge == F(1, 16000), "split constants")
    require(min(intercept/400, center-edge) > F(1, 40000), "coarse bound")


def negative(test, arg, label):
    try:
        test(arg)
    except ValueError as err:
        require(str(err) == label, "wrong failure")
        print("rejected", label)
        return
    raise RuntimeError("accepted a mutation in "+label)


if __name__ == "__main__":
    onset()
    print("PASS scaled moments, width, crossings, slope jumps, loss coefficient 2/70875")
    direction()
    print("PASS horizontal-belt derivatives, curvature bounds and reflection algebra")
    tilt()
    constants()
    print("PASS volume and tilt identities, gap bound, tent and all pivot constants")
    print("PASS independent coarse split: 43/486000, 1/16000 and 1/40000")
    negative(onset, 70874, "loss coefficient")
    negative(direction, 17, "mode curvature")
    negative(tilt, 1, "homogeneity")
    negative(constants, 3, "log margin")
    print("PASS four negative controls. Analytic arguments require separate review.")
