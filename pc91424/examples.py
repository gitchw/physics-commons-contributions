"""Floating-point diagnostics of local onset formulas, not part of the proof."""
import mpmath as mp

mp.mp.dps = 55
r = mp.mpf
nodes, weights = mp.gauss_quadrature(12, "legendre")


def check(x):
    y = r("1.5")/x
    denom = (1+x*x)**r("1.5")+(1+y*y)**r("1.5")
    w = (1+x*x)**r("1.5")/denom
    v = 1-w
    level = (x+y)**3/denom
    u = 1/(x+y)
    center = x*u
    slope = 2*(y-x)/5

    def K(z, U):
        return w*z/mp.hypot(z, U)**3+v*(1-z)/mp.hypot(1-z, U)**3

    def Ku(z, U):
        return -3*U*(w*z/mp.hypot(z, U)**5+v*(1-z)/mp.hypot(1-z, U)**5)

    def free(z, mu):
        U = u+slope*(z-center)
        for _ in range(6):
            U -= (K(z, U)-mu)/Ku(z, U)
        return U

    def free_slope(z, U):
        return -mp.diff(lambda arg: K(arg, U), z)/Ku(z, U)

    def along(t):
        return K(center+t, u+slope*t)

    def along_u(t):
        return Ku(center+t, u+slope*t)

    ku = along_u(0)
    T = -u*ku
    A = -(mp.diff(along_u, 0, 2)-2*mp.diff(along_u, 0)**2/ku)/ku**2
    B = mp.diff(along, 0, 4)/ku
    if not (A > 0 and B > 0 and abs(along(0)-level) < r("1e-50")):
        raise ArithmeticError("critical data")

    for h in (r("0.01"), r("0.005")):
        def data(m, mu):
            left, right = free(m-h, mu), free(m+h, mu)
            return left, right, (left+right)/2, (right-left)/(2*h)

        def moments(m, mu):
            _, _, a, b = data(m, mu)
            values = []
            for q, weight in zip(nodes, weights):
                U = a+b*h*q
                values.append(weight*U*(K(m+h*q, U)-mu))
            return mp.fsum(values)/h**2, mp.fdot(nodes, values)/h**3

        m, mu = mp.findroot(moments, (center, level+B*h*h/(10*A)),
                            tol=r("1e-39"))
        left, right, a, b = data(m, mu)
        if max(map(abs, moments(m, mu))) > r("1e-33"):
            raise ArithmeticError("scaled moments")
        if w > r("0.50001") and b >= 0:
            raise ArithmeticError("direction")
        if abs(w-r("0.5")) < r("1e-30") and abs(b) > r("1e-30"):
            raise ArithmeticError("symmetry")

        def phi(z, U):
            return 1-w*z/mp.hypot(z, U)-v*(1-z)/mp.hypot(1-z, U)-mu*U*U/2

        loss = h*mp.fsum(weight*(phi(m+h*q, free(m+h*q, mu))
                                 -phi(m+h*q, a+b*h*q))
                         for q, weight in zip(nodes, weights))
        ratios = (10*A*(mu-level)/(B*h*h),
                  15*(free_slope(m-h, left)-b)/(B*h**3),
                  15*(b-free_slope(m+h, right))/(B*h**3),
                  loss*70875/(2*T*B*B*h**9))
        print(*(mp.nstr(t, 10) for t in (w, h, b, *ratios)))
        if max(abs(ratio-1) for ratio in ratios) > 4*h:
            raise ArithmeticError("onset ratios")


if __name__ == "__main__":
    print("w, half-width, slope, ratios for multiplier shift, left/right jumps, penalized loss")
    check(mp.sqrt(r("1.5")))
    check(r("1.5"))
    print("PASS four numerical examples. The loss check uses a common multiplier.")
