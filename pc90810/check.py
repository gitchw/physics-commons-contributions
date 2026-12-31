"""Single-process consistency and falsification tests. No dependencies or files."""
from collections import defaultdict
import cmath
from itertools import product
from math import (asinh, atan, cos, exp, factorial, log, pi, prod, sin,
                  sqrt, tan, tanh)


def require(test, description):
    if not test:
        raise ValueError(description)


def close(x, y, tolerance):
    require(abs(x-y) <= tolerance, (x, y, tolerance))


def gauss(n):
    """Legendre quadrature on [0,1]."""
    nodes = []
    for i in range(n // 2):
        x = cos(pi * (i+.75)/(n+.5))
        for _ in range(20):
            p, r = 1., 0.
            for j in range(1, n+1):
                p, r = ((2*j-1)*x*p - (j-1)*r)/j, p
            dp = n*(x*p-r)/(x*x-1)
            if abs(p/dp) < 2.e-16:
                break
            x -= p/dp
        w = 1/((1-x*x)*dp*dp)
        nodes.extend([((1-x)/2, w), ((1+x)/2, w)])
    close(sum(w for x, w in nodes), 1., 2.e-14)
    return sorted(nodes)


C = 2*sqrt(2)*pi/(2*pi)**3
angles = [(1-2*t**4, 8*w*t**3) for t, w in gauss(40)]


def polar(e, target):
    """Delta shell times original solid angle. Includes 2 pi from Golden Rule."""
    if target <= 0:
        return (0., 0.)
    r, v = sqrt(2*e), sqrt(2*target)
    loss = gain = 0.
    for u, w in angles:
        val = (2*pi)**2*C*v*w/((r-v)**2+2*r*v*(1-u))
        loss += val
        gain += u*val
    return loss, gain


def scalar_tests():
    nodes = gauss(240)
    grid = [(tan(pi*t/2), w*pi/(2*cos(pi*t/2)**2)) for t, w in nodes]
    shift = -4*pi*C*sum(w/(1+k*k/2) for k, w in grid)
    mass = -8*pi*C/3*sum(w*k*k/(1+k*k/2)**3 for k, w in grid)
    close(shift, -1., 2.e-13)
    close(mass, -1/6, 2.e-13)
    for r, z in [(0., -.7+.5j), (.1, 1+.8j), (1.2, 2+1j), (3., 4+2j)]:
        direct = 2*pi*C*sum(
            w*sum(2*a/(z-(r*r+k*k-2*r*k*(2*u-1))/2) for u, a in nodes)
            for k, w in grid)
        kap = cmath.sqrt(-2*z)
        predicted = -sqrt(2)*(cmath.atan(r/kap)/r if r else 1/kap)
        close(direct, predicted, 2.e-11)
    for e in (0., 1.e-10, .2, .999999, 1., 4., 12.):
        loss, gain = polar(e, e+1)
        down, dgain = polar(e+1, e)
        t = 2*asinh(sqrt(e))
        close(loss, t/sqrt(e) if e else 2., 2.e-10)
        close(gain/loss, 1/tanh(t)-1/t if t else 0., 2.e-10)
        close(sqrt(e)*loss, sqrt(e+1)*down, 2.e-11)
        close(sqrt(e)*gain, sqrt(e+1)*dgain, 2.e-11)
    require(polar(1., 0.) == polar(.75, -.25) == (0., 0.), "threshold")
    require(0 < polar(1.+1.e-10, 1.e-10)[0] < .0001, "opening")
    print(f"ground shift {shift:.9f}  curvature correction {mass:.9f}")
    print("PASS complex recoil integral (4 cases), angular rates and thresholds")



def spectrum_test():
    # Imaginary boundary of (8) vs direct angular rates in both channels.
    for e in (0., .2, .99, 1., 1.0001, 3., 9.):
        for sign in (-1, 1):
            r = sqrt(2*e)
            kap = cmath.sqrt(-2*(e-sign+1.e-15j))
            val = -sqrt(2)*(cmath.atan(r/kap)/r if r else 1/kap)
            close(-2*val.imag, polar(e, e-sign)[0], 1.e-7)
    # Compare canonical weights built directly from exponentials.
    for gap in (0., 1.e-4, .8, 12.):
        beta = 3.
        g1, g2 = exp(-beta*.4), exp(-beta*(.4+gap))
        weight = (g1-g2)/gap if gap else beta*g1
        r = beta*gap/2
        close(weight, beta*(g1+g2)/2*(tanh(r)/r if r else 1.), 1.e-11)
    nodes = gauss(160)
    for rate in (.01, .8, 15.):
        for probe in (.2, 1., 2.):
            value = sum(w*probe/(probe**2+(rate*tan(pi*t/2))**2)
                        for t, w in nodes)
            close(value, 1/(rate+probe), 4.e-11)
    print("PASS boundary rates, canonical weights and folded Cauchy transform")


def residual_test():
    """Occupation-number matrix action vs ordered insertion sum through sector 3."""
    modes = ((.4, +1, .31), (-.4, -1, .21), (1.2, +1, .35), (.8, -1, .12))
    letters = range(len(modes))
    alpha, z, initial = .08, .4+1.2j, .8
    root = sqrt(alpha)

    def D(word):
        return ((initial-sum(modes[i][0] for i in word))**2-initial**2)/2 + sum(
            modes[i][1] for i in word)

    def occ(word):
        return tuple(word.count(i) for i in letters)

    # Arbitrary complex shifts test (14) independently of the on-shell formula.
    def shift(word):
        return .1*sum(modes[i][1] for i in word)-.15j-.03j*len(word)**2

    def f(word):
        value = 1/(z-shift(()))
        for j, i in enumerate(word):
            pre = word[:j+1]
            value *= root*modes[i][2]/(alpha*(z-shift(pre))-D(pre))
        return value

    phi = defaultdict(complex)
    formal = defaultdict(complex)
    wrong = defaultdict(complex)
    diag = {}
    for n in range(5):
        for word in product(letters, repeat=n):
            index = occ(word)
            norm = sqrt(prod(factorial(t) for t in index))
            phi[index] += norm*f(word)
            diag[index] = D(word)
            if n <= 3:
                value = shift(word)*f(word)
                for pos in reversed(range(n+1)):
                    value -= sum(modes[i][2]*f(word[:pos]+(i,)+word[pos:])/root
                                 for i in letters)
                    if pos == n:
                        wrong[index] += norm*value
                formal[index] += norm*value
    discrepancy = dropped = 0.
    for h in formal:
        actual = (z-diag[h]/alpha)*phi[h] - int(sum(h) == 0)
        for i in letters:
            for sign in (-1, +1):
                if h[i]+sign < 0:
                    continue
                neighbor = list(h)
                neighbor[i] += sign
                mult = sqrt(max(h[i], neighbor[i]))
                actual -= mult*modes[i][2]*phi[tuple(neighbor)]/root
        discrepancy = max(discrepancy, abs(actual-formal[h]))
        dropped = max(dropped, abs(actual-wrong[h]))
    require(discrepancy < 1.e-11 and dropped > 1.e-4, (discrepancy, dropped))
    print(f"PASS creation and removal residuals on {len(formal)} occupations")
    print(f"NEGATIVE dropping earlier removals gives max error {dropped:.7f}")


def time_test():
    """Direct two-level transition probability vs the squared resolvent."""
    grid = gauss(160)
    for gap, g, y in [(0., .35, .9), (1.8, .12, 1.2), (-.7, .83, 1.6)]:
        freq = sqrt(gap**2+4*g**2)
        time = 0.
        energy = 0.
        for u, w in grid:
            t = 24*u/y
            time += 24*w/y*exp(-2*y*t)*(2*g*sin(t*freq/2)/freq)**2
            z = tan(pi*(u-.5))+1j*y
            energy += w*(1+z.real**2)/2*abs(g/(z*(z-gap)-g*g))**2
        close(time, energy, 2.e-12)
        require(abs(time-2*energy) > 1.e-5, "factor of two")
    print("PASS time and resolvent normalization at three gaps")

def shells(beta, probe=0., levels=12, order=64, gain=True):
    """Compute exp(-beta) B_beta(probe*b) from angular quadrature and a linear solve."""
    q = exp(-beta)
    total = 0.
    for x, w in gauss(order):
        v = x*min(sqrt(beta), 9.)
        e0 = v*v/beta
        # Row j>=1 is scaled by q to keep emission coefficients bounded.
        upper, rhs, rad = [], [], []
        for j in range(levels):
            e = e0+j
            a, au = polar(e, e+1)
            d, dl = polar(e, e-1)
            row = q if j else 1.
            diag = d+(a+probe)*row
            lo = -dl if gain else 0.
            hi = -au*row if gain else 0.
            value = row*sqrt(2*e)
            if j:
                diag -= lo*upper[-1]
                value -= lo*rhs[-1]
            require(diag > 0, "singular shell system")
            upper.append(hi/diag)
            rhs.append(value/diag)
            rad.append(sqrt(e))
        for j in reversed(range(levels-1)):
            rhs[j] -= upper[j]*rhs[j+1]
        average = sum((r/rad[0])*q**j*sqrt(2)*r*rhs[j] for j, r in enumerate(rad))
        total += w*min(sqrt(beta), 9.)*4/sqrt(pi)*v*v*exp(-v*v)*average
    return (1-q)*beta*total/3


def kinetic_tests():
    print("beta  scaled mobility  scaled difference from 1/2 times beta")
    # Four-decimal reference values from the proposal. No fit is used.
    for beta, ref in [(5, .5789), (10, .5696), (20, .5366), (50, .5150),
                      (100, .5076), (256, None), (512, None)]:
        result = shells(beta)
        comparison = shells(beta, levels=8, order=48)
        close(result, comparison, 1.e-8)
        if ref is not None:
            close(result, ref, .000051)
        print(f"{beta:4}    {result:.9f}     {(result-.5)*beta:.7f}")
    for probe in (0., 1., 5.):
        def slope(t):
            return (shells(t, probe)-1/(probe+2))*t
        extrap = 2*slope(512)-slope(256)
        target = 55/(18*(probe+2)**2)
        close(extrap, target, .00015)
        print(f"probe {probe:g}  extrapolated slope {extrap:.7f}  target {target:.7f}")
    bad = 512*(shells(512, gain=False)-.5)
    require(abs(bad-55/72) > .4, "loss only")
    print(f"NEGATIVE omission of angular gain gives slope at 512 of {bad:.7f}")


def order_test():
    # An atomless probability with density 1 on [0,1], evaluated by its integral.
    # Add epsilon mass uniform on [0,eps^2], or translate the whole law by eps.
    for eps in (1.e-2, 1.e-4):
        def probes(lam):
            base = atan(1/lam)
            add = (1-eps)*base + atan(eps**2/lam)/eps
            move = atan((1+eps)/lam)-atan(eps/lam)
            return base, add, move
        base, add, move = probes(.5)
        require(max(abs(add-base), abs(move-base)) <= 3*eps, "fixed probe")
        base, add, move = probes(eps**4)
        require(add > 1/eps and move < 2*eps**2, "narrow probe")
        print(f"NEGATIVE eps={eps:g}  small probe values {base:.6f} {add:.6f} {move:.3e}")


if __name__ == "__main__":
    scalar_tests()
    spectrum_test()
    residual_test()
    time_test()
    kinetic_tests()
    order_test()
    print("PASS local consistency checks only. No official checker or DC verdict.")
