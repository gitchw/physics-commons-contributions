"""Independent exact arithmetic checks for PC-91599. Python standard library."""
from fractions import Fraction as F
from itertools import product


def require(test, message):
    if not test:
        raise ValueError(message)


def band(q_slope=F(1, 21), cap=F(5, 16)):
    # Polynomial identities of degrees <= 7, 5. Eight distinct exact inputs
    # suffice by the root count. Positivity is then checked on the whole band.
    for i in range(8):
        k = F(1, 2) + F(3*i, 14)
        b, x, z = k**3, 2*k-1, 3*k-2
        q = k*k/(1+b)
        diff = q - F(2, 9) - q_slope*(F(9, 4)-(k-1/k)**2)
        rhs = 30*x + 1449*x**2 + 1195*x**3 + x**4*(98-44*x+21*x*x) + 3*x**7
        require(8064*k*k*(1+b)*diff == rhs, "q polynomial")
        lhs = 16*cap*(1+b)*(1+k)**2 - 4*(1+k+k*k)**2
        rhs = 43 + 58*z + z*z*(481+317*z) + z**4*(68+5*z)
        require(243*lhs == rhs, "first forcing coefficient")
        require((1+b)*(1+k)**2/b ==
                1+(k*k+2/k**2)+(2*k+1/k)+1/k**3, "second decomposition")
    require(44**2 < 4*98*21, "quadratic sign for x >= 0")
    require(min(43-F(58, 2), 481-F(317, 2), 68-F(5, 2)) > 0, "z >= -1/2")
    require((F(25, 4)-1)**2 < 16*2, "AM-GM bound")
    # k^3 <= 2k^2 <= (k+1)^2 follows from (k-1)^2 <= 1.
    require(max((k-1)**2 for k in (F(1, 2), F(2))) <= 1, "band endpoints")


def products(p_sign=1, shift_sign=1, weight_power=3):
    # Start from u, v, y and y' without a shifted velocity. Check the
    # numerator N = omega Z, so no irrational square root is needed.
    # These are diagnostic substitutions, separate from the polynomial proof.
    count = 0
    for k in map(F, ("1/2", "2/3", "1", "5/4", "2")):
        b, d, om2 = k**3, k**2, k*(k*k-1)**2
        for mu in (F(1, 10), F(1, 97)):
            for p in (F(-5, 4), F(0), F(13, 8)):
                for u, v, y, yp in [(2, -3, 7, 5), (-1, 2, 0, -3), (3, 0, 1, mu)]:
                    vt = -2*mu*d*v + (p_sign*b*p-om2)*u
                    ypp = (p+mu*mu)*y
                    X, Xt = y*u, yp*u+y*v
                    N = y*v - b*yp*u + mu*d*X
                    Nt = yp*v+y*vt-b*(ypp*u+yp*v)+mu*d*Xt
                    Jnum = (1-b)*yp*(v+mu*d*u)+shift_sign*mu**2*b*(k-1)*X
                    require(Xt == -mu*d*X+N+(1+b)*yp*u, "X equation")
                    require(Nt == -mu*d*N-om2*X+Jnum, "Z equation")
                    if om2:
                        half_der = (X*Xt+N*Nt/om2)/(1+k**weight_power)
                        target = -mu*d*(X*X+N*N/om2)/(1+b)+y*yp*u*u+Jnum*N/om2/(1+b)
                        require(half_der == target, "product energy weight")
                        require((d-b)**2/om2 == b/(1+k)**2, "release boundary")
                        require(b*(1-b)**2/(4*d*(1+b)*om2) ==
                                (1+k+k*k)**2/(4*(1+b)*(1+k)**2), "A1")
                        require(b*b*(k-1)**2/(4*d*(1+b)*om2) ==
                                b/(4*(1+b)*(1+k)**2), "A2")
                    count += 1
    return count


def scaled():
    # Independent time scaling s=mu*t. Here v=du/ds, h=dy/ds,
    # a=omega^2/mu^2, pi=(P-2)/mu^2. Treat a as independent of k.
    # The residuals below have degree <=10 in k and <=1 each in a, pi.
    # In each of (u,v), (y,h) they are homogeneous of degree 0, 1 or 2.
    # A homogeneous quadratic is determined by its values on these 3 pairs.
    # This is polynomial interpolation, so k can be outside the physical band.
    pairs = [(1, 0), (0, 1), (1, 1)]
    count = 0
    for k, a, pi, (u, v), (y, h) in product(range(1, 12), [1, 2], [-1, 2], pairs, pairs):
        b, d = k**3, k**2
        hp, vp = (1+pi)*y, (b*pi-a)*u-2*d*v
        require(v*v+u*vp+2*d*u*v == v*v-a*u*u+b*pi*u*u, "pressure identity")
        require(2*v*vp+2*a*u*v == -4*d*v*v+2*b*pi*u*v, "dissipation")
        X = u*y
        A = y*v-b*h*u+d*y*u
        Ap = h*v+y*vp-b*hp*u-b*h*v+d*(h*u+y*v)
        B = (1-b)*h*(v+d*u)+(d*d-b)*X
        require(Ap+d*A+a*X == B, "scaled cancellation")
        # Test the completed square in the derivative of (a X^2+A^2)/2.
        lhs = 4*d*(a*X*(v*y+u*h)+A*Ap)
        rhs = 4*d*a*((1+b)*y*h*u*u-d*X*X)+B*B-(2*d*A-B)**2
        require(lhs == rhs, "square completion")
        count += 1
    return count


def comparison(S=F(67, 200), mu=F(1, 10)):
    require(F(1, 3) < S < F(3, 5)**2 and 0 < mu, "ratio or viscosity range")
    require(18 < F(17, 4)**2, "velocity estimate")
    pressure = 2*mu*F(3, 5)*(F(17, 4)+F(3, 2)*mu)
    require(pressure < F(11, 20), "pressure estimate")
    V = (F(9, 4)+F(11, 20))/2
    require(V == F(7, 5), "potential bound")
    require((1+mu**2)*F(9, 4)+2*mu**2 < F(23, 10), "shifted velocity")
    require(F(5, 16)*F(23, 10)*S < F(491, 1000)**2, "triangle bound")
    lower = F(2, 9)+(F(9, 4)-V)/21
    upper = (F(491, 1000)+mu/5)**2
    require(upper < lower, "no separation")
    return lower, upper


def main():
    band()
    print("Band identities and sign certificates passed")
    print("Exact diagnostic substitutions passed:", products())
    print("Scaled identities, exact interpolation tuples:", scaled())
    lower, upper = comparison()
    print("Required weighted mean >", lower)
    print("Under S <= 67/200 the same mean <", upper)
    print("Strict gap:", lower-upper)
    tests = [
        (band, {"q_slope": F(1, 20)}, "q polynomial"),
        (band, {"cap": F(3, 10)}, "first forcing coefficient"),
        (products, {"p_sign": -1}, "Z equation"),
        (products, {"shift_sign": -1}, "Z equation"),
        (products, {"weight_power": 2}, "product energy weight"),
        (comparison, {"S": F(17, 50)}, "triangle bound"),
        (comparison, {"mu": F(1, 9)}, "pressure estimate"),
    ]
    for test, changes, target in tests:
        try:
            test(**changes)
        except ValueError as exc:
            require(str(exc) == target, "unexpected rejection reason")
        else:
            raise ValueError("invalid control accepted")
    print("Negative controls rejected for the intended reasons:", len(tests))
    print("Local algebra check only. The continuum argument is in proof.md.")


if __name__ == "__main__":
    main()
