"""Exact checks of selected identities and constants. No wave solver is run."""
from fractions import Fraction as Q
from math import factorial


def require(ok, label):
    if not ok:
        raise ValueError(label)


def reject(func, *args):
    try:
        func(*args)
    except ValueError as exc:
        print("REJECT", exc)
        return
    raise RuntimeError("An intentionally corrupted test passed")


def levels(flux_sign=1):
    count = 0
    for d in (2, 3):
        m = d - 1
        for s in (Q(1, 3), Q(7, 4), Q(11, 3)):
            x = s**d
            for lam in (Q(2, 5), Q(1), Q(9, 4)):
                for d0 in (Q(-7, 3), Q(4, 5)):
                    d1 = -s*s/d0 - m
                    f = 1 / (d-2 + lam*d0)
                    mu1 = m + lam*d1
                    if not mu1:
                        continue
                    c = x * (d/mu1 - 1)
                    trace = s + c / s**m
                    require(s-m*c/s**m == flux_sign*lam*d1*trace,
                            "opposite interface normals")
                    # Cancel the common log(s) on the planar level.
                    left = d/(x+c) - m*(1-lam)/x
                    right = -lam**2*f if d == 2 else lam**2*(1/s + 1/(s*(f-1)))
                    require(left == right, "static level")
                    count += 1
    print("PASS pressure/flux and eliminated levels:", count, "rational fixtures")


def angular(shift=0):
    count = 0
    for d in (2, 3):
        m = d-1
        for n in range(40):
            eig = lambda j: j*(j+d-2)
            grad = Q(eig(1)+eig(n+1)-eig(n), 2)
            require(grad == n+m+shift, "wrong angular projection")
            for lam in (Q(1, 3), Q(4, 3), Q(7, 2)):
                eta = lam-1
                b, s2 = Q(17, 5), Q(49, 4)
                B = n - (b-m)/eta
                if B == 0:
                    continue
                dipole = -eta*b*(s2/B-n-m)-s2+eta*grad/lam
                require(-B*dipole == s2*(B+eta*b)-eta*(n+m)*(b+1/lam)*B,
                        "dipole recurrence")
                count += 1
    print("PASS top projection and recurrence (11):", count, "rational fixtures")


def radial(factor=2):
    for d in (2, 3):
        # On homogeneous solid harmonics times powers of r^2, the
        # Laplacian lowers degree by two. The mass operator preserves it.
        for n in range(12):
            for j in range(1, 8):
                m = n+2*j
                lap = 2*j*(2*n+2*j+d-2)
                require((m+d)*lap-(m-2+d)*lap == factor*lap,
                        "wrong dilation commutator")
        require(Q(2, 2*d-1) <= Q(d+2, 2*d), "radial barrier")
    # Lower derivative polynomials from the alternating series.
    require(1-3*Q(11, 10)**2/8 > Q(1, 4), "planar dipole")
    require(1-Q(12, 10)+Q(80, 280)-Q(448, 15120) > 0, "spatial dipole")
    require(Q(10*4, 280) < Q(3, 10), "spatial polynomial slope in s^2")
    require(Q(4*2**3, 27) < Q(11, 10)**2 and Q(4*3**3, 27) == 4,
            "critical radii")
    print("PASS dilation, radial barrier and low-radius series inequalities")


def slope(use_positive=False):
    # Endpoint differentiation contributes r f' phi, and the integral
    # contributes -r f' sigma h. Check both signs and both envelope edges.
    for sigma in (-1, 1):
        for signed_slope in (-2, 0, 3):
            for phi in (Q(1), Q(7, 8)):
                for h in (-phi, 0, phi):
                    exact = signed_slope*phi - signed_slope*sigma*h
                    cost = 2*phi*max(0, signed_slope if use_positive else -signed_slope)
                    require(exact >= -cost, "positive part used instead of negative part")
    print("PASS signed endpoint and bulk derivative terms")


def constants(gradient=Q(25, 48), cutoff=Q(3, 4)):
    # log 2 via 2 atanh(1/3), with geometric tail.
    l2 = 2*sum(Q(1, (2*j+1)*3**(2*j+1)) for j in range(6))
    u2 = l2 + Q(2, 13*3**13)*Q(9, 8)
    h32 = sum(Q(1, i) for i in range(1, 33))
    require(h32-5*u2-Q(1, 32) > Q(55, 100) and h32-5*l2 < Q(3, 5),
            "Euler constant bounds")
    pi_lo, pi_hi = Q(314, 100), Q(22, 7)
    require((2*u2-Q(55, 100)+pi_hi/2)/(4*pi_lo) < Q(1, 5), "log normalization")
    require((u2+Q(1, 2))/8 < Q(15, 100), "log integral")
    require(Q(1, 8)/pi_lo < Q(4, 100) and Q(14, 10)/(16*pi_lo) < Q(3, 100),
            "kernel tails")
    require(Q(15, 100)+Q(34, 100)*pi_hi/4 < Q(44, 100), "2D volume kernel")
    require(Q(1, 2)+Q(17, 100)*pi_hi/4 < Q(64, 100), "2D derivative kernel")
    require(pi_hi/20 < Q(16, 100), "forward term")
    M = Q(3, 2)/(1-Q(60, 400))
    require(M == Q(30, 17), "2D field bound")
    for d, S, A, B, expected in (
            (2, Q(1, 4), Q(60, 100)*M, 2*Q(80, 100)*M,
             [Q(33, 32), Q(1, 68), Q(197, 544)]),
            (3, cutoff**2, Q(1, 7), 2*gradient*Q(8, 7),
             [Q(711, 1024), Q(27, 224), Q(969, 1024)])):
        L, c = 1-S/2, Q(d+2, 2*d)
        require(L-A*S > 0 and c*A > 0, "phase or concavity")
        margins = []
        for s2, t2 in ((S, S), (0, S), (S, 0)):
            delta = abs(s2-t2)
            margins.append((d-c*s2)*(L-A*delta)-2*t2-B*delta)
        require(min(margins) > 0,
                "nonpositive margin at cutoff " + str(cutoff) + ", gradient " + str(gradient))
        require(margins == expected, "unexpected endpoint values")
    print("PASS corrected radial margins, minima 2D 1/68 and 3D 27/224")


def material(mass_factor=True):
    # Values inside the inclusion after scaling by k sqrt(q).
    for lam in (Q(1, 4), Q(1), Q(5, 3)):
        for q in (Q(1, 3), Q(7, 4), Q(5)):
            a = lam
            b = (lam if mass_factor else 1)*q
            require(b/(a*q) == 1, "wrong interior refraction")
    print("PASS scaled interior mass/gradient ratio")


def square(sign=-1):
    # A2(z,w)=B(z,u1) and A2(w,w)=-B(u1,u1).
    for z in range(-4, 5):
        for u in range(-3, 4):
            require(-z*z+2*z*u-u*u == -(z+sign*u)**2,
                    "reversed cross term in the index bound")
    print("PASS scalar completed square for the index comparison")


if __name__ == "__main__":
    levels()
    angular()
    radial()
    slope()
    constants()
    material()
    square()
    reject(levels, -1)
    reject(angular, 1)
    reject(radial, -2)
    reject(slope, True)
    reject(constants, Q(7, 10))
    reject(constants, Q(25, 48), Q(1))
    reject(material, False)
    reject(square, 1)
    print("PASS all checks, including eight negative controls. Expert review required.")
