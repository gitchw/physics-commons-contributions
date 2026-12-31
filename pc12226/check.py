"""Exact auxiliary checks for PC-12226. Only Python's standard library is used."""
from fractions import Fraction as F


def require(value, label):
    if not value:
        raise ValueError(label)


def poly_derivative(coeff):
    return [i * a for i, a in enumerate(coeff) if i]


def at_one(coeff):
    return sum(coeff)


def cutoff():
    q = [1, 0, 0, -10, 15, -6]
    qp = poly_derivative(q)
    qpp = poly_derivative(qp)
    require(qp == [0, 0, -30, 60, -30], "first derivative")
    require(qpp == [0, -60, 180, -120], "second derivative")
    require([v[0] for v in (q, qp, qpp)] == [1, 0, 0], "left join")
    require([at_one(v) for v in (q, qp, qpp)] == [0, 0, 0], "right join")
    # t(1-t) <= 1/4. For exp(1), bound the tail from 1/4! geometrically.
    require(F(30, 16) <= 2 and F(60, 4) <= 15, "cutoff bounds")
    e_upper = 1 + 1 + F(1, 2) + F(1, 6) + F(1, 24) / (1 - F(1, 5))
    require(e_upper < F(11, 4) and 2 * F(11, 4)**4 < 128, "support")


def polar_formula(corrupt=False):
    # Evaluate the Cartesian Hessian of P(w)*chi(log |w|) at unit radius.
    # Each residual is polynomial of degree <= 6 in x,y. The rational
    # circle substitution has denominator 1+t^2 and numerator degree <= 2.
    # Thirteen distinct arguments suffice for degree <= 12 after clearing.
    for t in range(-6, 7):
        x, y = F(1-t*t, 1+t*t), F(2*t, 1+t*t)
        require(x*x + y*y == 1, "unit vector")
        p, px, py = x*y/2, y/2, x/2
        for q, d, dd in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
            hxx = 2*px*d*x + p*(d + (dd-2*d)*x*x)
            hyy = 2*py*d*y + p*(d + (dd-2*d)*y*y)
            hxy = F(q, 2) + d*(px*y + py*x) + p*(dd-2*d)*x*y
            # D(A0 w + J grad psi) - I/2 in Cartesian coordinates
            xx, xy, yy = hxy-F(1, 2), (hyy-hxx)/2, F(1, 2)-hxy
            rr = x*x*xx + 2*x*y*xy + y*y*yy
            rt = x*y*(yy-xx) + (x*x-y*y)*xy
            a = q-1+d
            b = q-1+F(d, 2)+(0 if corrupt else F(dd, 4))
            require(xx + yy == 0, "trace")
            require(rr == a*(x*x-y*y)/2, "radial formula")
            require(rt == -b*x*y, "mixed formula")


def margins(sink=F(3, 4), scale=4):
    # Use sum(r_i^2)/h^2 <= mass, delta=h/10000 and h<=1/3.
    mass = F(1, 128**2)
    require(sink*mass/3 < F(1, 10000), "outer wall")
    require(F(2, 10000)+sink*mass/3 < F(3, 10000), "center offset")
    beta_hessian = max(4*15, 2*2*2)
    beta_total = 2*4 + beta_hessian
    err = F(1, 30000) + sink*mass/4 + beta_total*F(3, 10000)
    require(err < F(1, 32), "error budget")
    require(sink - F(1, 2) - F(1, 32) > 0, "inner wall")
    require(1-sink-F(1, 32) > 0, "inner strain")
    dot, ddot = F(2, scale), F(15, scale**2)
    dev = (1 + max(dot, dot/2+ddot/4))/2
    residual = 1-dev-sink/4-F(1, 32)
    require(residual >= F(1, 32), "transition strain")
    require(F(1, 2)-sink*mass > 0, "outside strain")
    return residual


def domain(centers, radii, h):
    m = len(centers)
    require(m == len(radii) and m >= 2 and 0 < h <= F(1, 3), "domain")
    for i, ((x, y), r) in enumerate(zip(centers, radii)):
        require(x*x+y*y <= (1-3*h)**2, "outer separation")
        require(abs(y) <= h/10000, "diameter offset")
        require(r > 0 and 128**2*m*r*r <= h*h, "radius")
        for u, v in centers[:i]:
            require((x-u)**2+(y-v)**2 >= (3*h)**2, "hole separation")


def rotation_wall(winding):
    # Unit disk, angular speed 2 and duration pi. Divide integrals by pi.
    # Radial Euler gives p(r)=2*r^2 in the action gauge. F is multivalued.
    speed = F(2)
    kinetic = speed**2 / 2
    pressure = speed**2 / 2
    circulation_over_pi = 2 * speed
    require(kinetic == pressure, "rotation action")
    require(kinetic + pressure == winding * circulation_over_pi, "false zero winding")


def expect_rejection(label, operation):
    try:
        operation()
    except ValueError as exc:
        require(str(exc) == label, "unexpected rejection")
        print("REJECT as expected |", label)
    else:
        raise RuntimeError("missed negative test " + label)


def main():
    cutoff()
    polar_formula()
    print("PASS | cutoff joins, support and Cartesian strain identity (13 x 4)")
    print("PASS | planar estimates, transition margin =", margins())
    centers = [(F(-1, 2), 0), (F(1, 2), 0)]
    radii = [F(1, 1200)]*2
    h = F(1, 6)
    domain(centers, radii, h)
    print("PASS | two holes with radius 1/1200")
    f_end = F(1, 2) + F(12, 2) - 7
    f_min = F(1, 2)-F(7, 8)
    band_margin = f_min+F(1, 2)-F(1, 16)
    require(f_end == F(-1, 2) and band_margin == F(1, 16), "band")
    print("PASS | right seam =", f_end, "and band margin =", band_margin)
    rotation_wall(1)
    expect_rejection("false zero winding", lambda: rotation_wall(0))
    expect_rejection("mixed formula", lambda: polar_formula(corrupt=True))
    expect_rejection("inner wall", lambda: margins(sink=F(0)))
    expect_rejection("inner strain", lambda: margins(sink=F(1)))
    expect_rejection("transition strain", lambda: margins(scale=2))
    expect_rejection("radius", lambda: domain(centers, [F(1, 100)]*2, h))
    expect_rejection("hole separation", lambda: domain([centers[0]]*2, radii, h))
    print("PASS | auxiliary algebra and 7 negative controls. No official checker.")


if __name__ == "__main__":
    main()
