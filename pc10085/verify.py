"""Exact arithmetic for the inequalities in proof.md, Sections 2-4."""
from fractions import Fraction as Q


def exp_upper(x):
    # e^x <= 1 + x + (x^2/2)/(1-x/3) for 0 <= x < 3
    return 1 + x + x*x/2/(1-x/3)


def exp_lower(x, n):
    term = total = Q(1)
    for k in range(1, n+1):
        term *= x / k
        total += term
    return total


def check(width=Q(1, 10**8), annulus=38, grid=Q(9, 100), alpha=Q(1, 3500)):
    def require(test, name):
        if not test:
            raise ValueError(name)

    pi = Q(22, 7)  # classical strict upper bound
    sqrt2 = Q(141422, 100000)
    sqrt11 = Q(3317, 1000)
    require(sqrt2**2 > 2 and sqrt11**2 > 11, "root bounds")
    log2, log5 = Q(694, 1000), Q(161, 100)
    require(exp_lower(log2, 10) > 2 and exp_lower(log5, 14) > 5, "log bounds")
    eps = Q(1, 10000)
    tau = Q(1, 1000)
    a = 1 + width/2
    A = a + tau/2
    cap = Q(11, 5)
    require(1/Q('0.96')**2 <= cap/2, "mollifier cap")
    require(cap*25 <= 55, "cluster coefficient")
    require(width + 2*A/4 < Q('.51'), "disk Fourier coefficient")
    require(width + 2*A*eps**2 < Q('.001'), "inner Fourier coefficient")
    require(cap*tau*exp_upper(tau*eps**2) <= Q('.003'), "tilt error")
    require(2*A + Q('.003') <= 3 and Q(32, 3) <= 24, "zero mode")
    factor = cap/Q('.999')
    require(width*factor < 1 and factor*Q(32, 3) < 24, "other modes")
    require(1+2*a+tau <= Q('3.01'), "magnetic mass")
    require(A/4 + width/2 < Q('.5') and A < Q('1.01'), "circulation")
    require(Q(16, 3) + Q('62.5')*width < 24, "radial completion")
    cost = 24 * (1+Q(9, 4))
    require(cost <= 78 and cost + 6 <= 84, "annulus multiplicity")
    phase = tau*sqrt11/2 + 2*pi*width
    require(phase < Q('.002') and 2-sqrt2 > Q('.765')**2, "exchange phase")
    require(pi**2 + 1 < 11, "polar speed")
    for speed2, coefficient in ((4, 14), (2, 7), (11, annulus)):
        require(2*speed2 < Q('.763')**2*coefficient, "exchange constant")
    part = Q(1, 4)-Q(1, 25)
    require(2*part/Q('.75') == Q('.56') and part*log5 < Q('.34'), "rays")
    require(Q('1.56')*Q(4, 3)*annulus*2*log2+Q('.34') < 111, "H")
    h = 2*grid
    require(2*h <= 1 and 1+sqrt2/(2-sqrt2) < 5, "grid geometry")
    ratio = Q('1.30')
    require(exp_upper(2*sqrt2*grid) < ratio, "grid weight")
    require(pi*(3+2*log2) < 14, "total mass")
    require(3*h*h*(log2/2+Q(1, 4)) < Q('.059'), "inner rays")
    require(1+Q('1.5')*ratio*14/grid**2 <= 3400, "L mass")
    require(Q('.059')+Q('1.5')*ratio*7*grid**2 <= Q('.17'), "L kinetic")
    keep = alpha*(Q('.9')-Q('3.01')*Q('.17'))-width*(78*111+110*14)
    loss = alpha*Q('3.01')*3400+(84+4*78)*width
    require(keep > 0, "kinetic balance")
    require(loss < Q('2.95'), "mass balance")
    gap = 1-tau-Q('2.95')/4
    require(gap > Q(1, 4), "form bound")
    return keep, loss, gap


if __name__ == "__main__":
    k, m, c = check()
    print("PASS exact scalar bounds at beta = 2 + 1/100000000")
    print("K coefficient at least", k)
    print("M loss at most", m)
    print("Form lower bound after rounding M loss to 2.95:", c)
    for change, expected in [
        (dict(width=Q(2, 10**8)), "kinetic balance"),
        (dict(annulus=37), "exchange constant"),
        (dict(grid=Q(8, 100)), "L mass"),
        (dict(alpha=Q(1, 3000)), "mass balance"),
    ]:
        try:
            check(**change)
        except ValueError as err:
            if str(err) != expected:
                raise
            print("PASS rejected", next(iter(change)), "change at", expected)
        else:
            raise RuntimeError("negative test accepted")
    print("Arithmetic only. No verification of the analytic proof or maximal endpoint.")
