"""Exact arithmetic checks for proof.md. Python 3.9+, standard library only."""
from fractions import Fraction as F
from math import isqrt


def check(value, message):
    if not value:
        raise AssertionError(message)


PI_LO, PI_HI = F(157, 50), F(22, 7)
ETA = F(1, 200)
CUTS = [F(0), F(41, 100), F(42, 100), F(1)]
TABLE = [
    [531165, 123606, 4122, 227],
    [227, 132, 106, 146],
    [146, 2468, 227686, 187500],
]


def R(w):
    return -3 + 10*w - F(767, 80)*w**2 + F(77, 27)*w**3


def P(w):
    return ((1-w)*(2-5*w)**2/10 + (38-160*w+169*w**2)/252
            + w**2*(F(31, 1680) - 16*w/945))


def from_section_estimates(w):
    # The log(w) terms cancel. Use the old c and log(2) <= 7/10.
    h = 1-w
    c = F(5, 36)
    u = c*(-h+h*h/2)+(1-c)*h*h*(F(1, 2)-w/7)
    t = F(11, 280)*(24-32*w+9*w**2+w**3)
    return 3-2*w - 4*(u+t) - F(7, 30) - R(w)


def Q(w, eta):
    return P(w) + F(1, 500) + eta*(R(w) + F(23, 100) - 1 - F(5, 9)*(1-w))


def bernstein(a, b, eta):
    # Recover a cubic's four Bernstein coefficients from equally spaced values.
    u, v, w, z = [Q(a+(b-a)*i/3, eta) for i in range(4)]
    x = 27*v-8*u-z
    y = 27*w-u-8*z
    return [u, (2*x-y)/18, (2*y-x)/18, z]


def certificate(eta):
    if not (0 < eta < 1 and F(1, 150) >= 5*eta/9):
        return False
    if F(8, 5)*(F(10, 3)-PI_LO) >= (1-eta)*F(44, 135):
        return False
    return all(min(bernstein(a, b, eta)) > 0 for a, b in zip(CUTS, CUTS[1:]))


def main():
    partial = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(3))
    tail = F(2, 7*3**7)*F(9, 8)
    check(F(69, 100) < partial < partial+tail < F(347, 500), "log 2")
    check(F(5, 36)-F(1, 600) > (4/PI_LO-1)/2, "c prime")
    check((F(7, 10)-F(347, 500))/3 == F(1, 500), "log gain")
    check(4*F(5, 36) == F(5, 9), "log cancellation")
    # Equality at four points is a polynomial identity for these cubics.
    check(all(P(F(i)) == from_section_estimates(F(i)) for i in range(4)),
          "expansion of P")
    check(certificate(ETA), "scalar certificate")
    for i, (a, b) in enumerate(zip(CUTS, CUTS[1:])):
        row = [v*10**6//1 for v in bernstein(a, b, ETA)]
        check(row == TABLE[i], "Bernstein table")
        print("Bernstein floors", str(a), str(b), *row)
    check(F(3, 4)*ETA*F(1, 2)*F(1, 3) == F(1, 1600), "half order")
    check(3 < PI_LO and 125 < 4*PI_LO**4 and 3 < 2*PI_LO, "small frequency")
    check((F(121, 10)-F(516, 100))**2 > 2*F(49, 10)**2, "measure")
    check(F(121, 10)**2 < 200, "perimeter")
    print("PASS scalar comparison, deficit 1/1600, small-frequency and perimeter constants")

    # Regular tetrahedron. Upper bounds use 1 < sqrt(2) < 3/2.
    check(5*F(1, 2) > 2 and PI_HI < 36 and 35*PI_HI < 216, "collars")
    b_over_pi = 210 + 4500*F(3, 2) + 189*PI_HI
    check(b_over_pi == 7554, "graph cost")
    rho = F(1, 13_000_000)
    check(rho < F(2, 3)/(4*12) and rho*(2*6*11 + 1600*6*b_over_pi) < 6,
          "graph radius")
    print("PASS tetrahedral graph radius 1/13000000")

    # Perforated cube, annular outlet. Deliberately enlarge all costs.
    a_lo, a_hi = 3*PI_LO/64, 3*PI_HI/64
    volume_hi, area_hi = 1+2*a_hi, 6+25*PI_HI/16
    cost_hi = 9*volume_hi/2 + 15*F(3, 2)*area_hi + 3*PI_HI/2*12*a_hi
    check(volume_hi < 8 and a_hi < 4 and cost_hi < 270, "outlet cost")
    check(7_000_000*a_lo/3200 > 300, "outlet gain")
    print("PASS annular outlet G > 300 and B < 270")

    # Controls test only the claimed certificate and counting convention.
    check(not certificate(F(1, 100)), "a doubled gain must fail this certificate")
    check(100*a_hi/3200 < 15*6, "short outlet must fail the sufficient test")
    # Square of side pi, length pi, energy 5. The transverse eigenvalue 5 is double.
    modes = [2, 5, 5, 8]
    closed = sum(1+isqrt(5-v) for v in modes if v <= 5)
    omit_ties = sum(1+isqrt(5-v) for v in modes if v < 5)
    omit_zero = sum(isqrt(5-v) for v in modes if v <= 5)
    check((closed, omit_ties, omit_zero) == (4, 2, 1), "mixed endpoint convention")
    print("PASS negative controls: doubled gain, short outlet, ties and axial zero modes")
    print("Exact arithmetic only. No analytic theorem or spectrum is machine-certified.")


if __name__ == "__main__":
    main()
