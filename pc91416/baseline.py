"""Numerical orientation only. Zhang-Cui (11), (15), no input data."""
from math import exp, log, pi, sqrt


def estimate(n):
    c = 1/sqrt(3)
    step = 2/(3*n)
    # Start at the first positive mesh point, using the regular initial
    # value and the limiting integrands on [0,step]. Refine to compare.
    y0 = (1+sqrt(5))/4
    u0 = sqrt(2-2*y0)
    state = (y0, step/u0, 0.0)

    def rhs(d, y):
        a = 1-d
        r = sqrt(a)
        u = sqrt((1+y)/a + 1-3*y)
        z = 1/((1+r)*2*a*u)
        return ((1+u-2*y)/d, (1+3*r)*z, (1-r)*z)

    for j in range(1, n):
        d, y = j*step, state[0]
        k1 = rhs(d, y)
        k2 = rhs(d+step/2, y+step*k1[0]/2)
        k3 = rhs(d+step/2, y+step*k2[0]/2)
        k4 = rhs(d+step, y+step*k3[0])
        state = tuple(s + step*(a+2*b+2*f+g)/6
                      for s, a, b, f, g in zip(state, k1, k2, k3, k4))
    y, log_a, log_d = state
    h0 = c/(1+c*c)**2
    cost = pi/6-sqrt(3)/4 + h0*(1+c*c+(1-c*c)**2*y)
    return cost, h0*exp(pi/3+log_a), exp(log(c)-pi/3+log_d)/2


if __name__ == "__main__":
    print("Numerical orientation only, no certified rounding")
    print("geometric threshold %.9f" % (exp(-pi/2)/2))
    for n in (1000, 2000, 4000):
        print("steps %d, C* %.9f, A %.9f, D/2 %.9f" % (n, *estimate(n)))
