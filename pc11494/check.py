"""Finite sanity checks for PC-11494. Standard library only, no file or network I/O."""

from cmath import exp as cexp
from math import cos, erf, exp, expm1, fsum, pi, sin, sqrt


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def nodes(n, lo, hi):
    """Gauss-Legendre nodes and weights, computed by the polynomial recurrence."""
    pairs = []
    for j in range(1, n + 1):
        z = cos(pi * (j - 0.25) / (n + 0.5))
        for _ in range(30):
            p, q = 1.0, z
            for k in range(2, n + 1):
                p, q = q, ((2*k-1)*z*q - (k-1)*p)/k
            deriv = n * (p - z*q) / (1 - z*z)
            if abs(q/deriv) < 5e-16:
                break
            z -= q/deriv
        else:
            raise ArithmeticError("root did not converge")
        pairs.append(((lo+hi+(hi-lo)*z)/2, (hi-lo)/((1-z*z)*deriv**2)))
    require(abs(fsum(w for _, w in pairs) - (hi-lo)) < 1e-11, "weights")
    return pairs


def b(c):
    return 1 + 0.3*c + 0.4*c*c


def direct_origin(gamma, radial, angles):
    # v = 0, u along the third axis. Evaluate p, q from the collision rule.
    terms = []
    for u, wu in radial:
        for c, wc in angles:
            transverse = u*sqrt(1-c*c)/2
            p2 = transverse**2 + (u*(1-c)/2)**2
            q2 = transverse**2 + (u*(1+c)/2)**2
            terms.append(wu*wc*u**(gamma+2)*b(c)*exp(-0.7*p2-1.3*q2))
    return 8*pi**2*fsum(terms)


def plane_integral(gamma, radial, speed=None, reverse=False):
    # Independent z,y polar integral with orthogonal directions.
    terms = []
    for r, wr in radial:
        for t, wt in radial:
            l = sqrt(r*r+t*t)
            c = (t*t-r*r)/(l*l)
            if speed is None:
                profile = exp(-0.7*r*r-1.3*t*t)
            else:
                # Maxwellian gain divided by mu(v), averaging mu(v+z+y)
                # over rotations of the frame with |z+y| fixed.
                profile = (2*pi)**(-1.5) * exp(-0.5*(speed-l)**2)
                profile *= -expm1(-2*speed*l)/(2*speed*l)
            terms.append(wr*wt*r*t*l**(gamma-1)*b(-c if reverse else c)*profile)
    return 32*pi**2*fsum(terms)


def check_measure():
    angles = nodes(28, -1, 1)
    radial = nodes(96, 0, 14)
    for gamma in (0.2, 1.0):
        direct = direct_origin(gamma, radial, angles)
        plane = plane_integral(gamma, radial)
        require(abs(plane/direct-1) < 3e-7, "Carleman normalization")
        require(abs(plane_integral(gamma, radial, reverse=True)/direct-1) > 0.01,
                "unequal inputs must detect angular sign reversal")
        print(f"origin gamma={gamma:.1f} direct={direct:.6f} plane={plane:.6f} reversed-sign rejected")
    for v in (0.01, 2.0, 6.0):
        # For gamma=1, integrate |v-u| against a standard normal using the
        # noncentral Maxwell mean, multiplied by the angular mass of b.
        freq = (4*pi*(1+0.4/3)
                * (sqrt(2/pi)*exp(-v*v/2) + (v+1/v)*erf(v/sqrt(2))))
        plane = plane_integral(1.0, radial, speed=v)
        require(abs(plane/freq-1) < 3e-7, "Maxwellian balance")
        print(f"speed={v:.2f} frequency={freq:.6f} plane_gain_over_mu={plane:.6f}")


def check_powers():
    total = 0
    for kappa in (1.0001, 1.25, 1.75, 1.9999):
        theta = 2**(kappa/2)-1
        a = (1 + theta)/2
        require(theta < a < 1 and 1-kappa < 0, "open range")
        # Vary the original pre-collision pair, including zero relative
        # velocity, equal post-collision lengths and an input at zero.
        for v in (0, 0.01, 1, 10, 100):
            for u in (-10, -1, 0, 0.2, 1, v):
                for j in range(33):
                    phi = j*pi/32
                    mid, rad = (v+u)/2, abs(v-u)/2
                    p, q = sorted(abs(mid+sign*rad*cexp(1j*phi)) for sign in (-1, 1))
                    lhs = a*p**kappa + q**kappa - v**kappa
                    rhs = (a-theta)*p**kappa + (v*v+u*u)**(kappa/2) - v**kappa
                    require(lhs+1e-10*(1+v*v+u*u) >= rhs, "power gap")
                    total += 1
        # v=sqrt(2), u=0, scattering at a right angle makes p=q=1.
        require(theta-0.01 + 1 - sqrt(2)**kappa < -0.009, "false rate not detected")
    require(2**(2/2)-1 == 1 and 1-1 == 0, "endpoint flags")
    print(f"power inequalities={total} subthreshold rates rejected, endpoint gaps vanish")


def check_azimuth():
    # Uniform midpoint cells. D=5, J=11. Every sector contains 12 of 60 cells.
    D, J, cells = 5, 11, 60
    N = J*cells
    az = [2*pi*(i+0.5)/N for i in range(N)]
    for shift in (0, 13, 49):
        density = [D if (i-shift) % cells < cells//D else 0 for i in range(N)]
        for j in range(J):
            for k in range(J-j):
                err = fsum((w-1)*cos(t)**j*sin(t)**k for w, t in zip(density, az))/N
                require(abs(err) < 2e-14, "angular monomial")
        visible = abs(sum(w*cexp(1j*J*t) for w, t in zip(density, az))/N)
        require(visible > 0.9, "forbidden extension through J")
    print("angular data D=5 J=11 shifts=3 degrees 0..10 agree, harmonic 11 detected")


def check_comparisons():
    # The polynomial low-input coefficient of (16) using b<=1.7 and
    # integral b>=4*pi*0.7. Here 2 counts the two choices of low input.
    def bound(P):
        eta = 1/P
        raw = 2*4*1.7 * 2*pi/(P-2) * 2 / (4*pi*0.7)
        return raw*(1-eta**2)**(-P/2)/(1-eta)**2
    require(bound(256) < 0.25 and bound(8) > 0.25, "low-input coefficient")
    print(f"polynomial comparison P=256 upper={bound(256):.6f} P=8 estimate insufficient")

    # A mass-one uniform velocity ball, output zero, b=1/(4*pi).
    # Original collision rule gives max(|p|,|q|)^2=u^2(1+|c|)/2.
    # Compare Q+/sup f after shrinking, keeping the local mass fixed.
    def ball(R, gamma):
        return 3/R**3 * fsum(w*(R*sqrt(2/(1+c)))**(3+gamma)/(3+gamma)
                              for c, w in nodes(24, 0, 1))
    for g in (0.0, 0.2, 1.0):
        ratio = ball(0.01, g)/ball(1.0, g)
        require(abs(ratio-0.01**g) < 1e-12, "concentration scaling")
        require((ratio < 0.99) == (g > 0), "gamma=0 boundary")
    print("shrinking velocity ball at fixed mass, decay fails for gamma=0")

    # Plane integration in (21), by direct radial quadrature in the
    # perpendicular plane. Check both moderate and far-tail scales.
    count = 0
    for kappa in (1.01, 1.3, 1.99):
        for L in (1.0, 12.0, 100.0):
            for R in (1.0, 31.0):
                d = L/R**kappa
                for r in (R, 2.5*R, 10*R):
                    scale = r**(1-kappa/2)/sqrt(d)
                    plane = 2*pi*fsum(w*y*exp(-d*((r*r+y*y)**(kappa/2)-r**kappa))
                                       for y, w in nodes(96, 0, 52*scale))
                    scaled = plane/scale**2
                    # In the transformed integral use 1 <= (1+t)^a <= 1+t.
                    require(2*pi/kappa-1e-7 <= scaled <= 4*pi/kappa+1e-7,
                            "plane tail estimate")
                    count += 1
    print(f"stretched-exponential plane tests={count}")

    # Two perpendicular moves starting at the north pole. Compute a
    # fourth moment from frames and compare with the polar kernel.
    N = 31
    moment = fsum(cos(2*pi*j/N)**4 for j in range(N))/N
    polar = fsum(w*cos(t)**4 for t, w in nodes(32, 0, pi))/pi
    require(abs(moment-polar) < 1e-12 and abs(moment-0.375) < 1e-12,
            "great-circle kernel")
    require(abs(moment-1/5) > 0.1, "uniform-area substitute")
    print("two circles fourth moment=0.375 uniform-area substitute rejected")


def check_transport():
    # Finite cyclic translation model, testing just the exact transport
    # and order of norms. Unit mean velocity masses.
    n, bins = 7, 5
    size = n*bins
    h = [[bins if (x+v) % bins == 0 else 0 for v in range(size)] for x in range(size)]
    after = [[h[(x-v) % size][v] for v in range(size)] for x in range(size)]
    for arr in (h, after):
        for v in range(size):
            for k in range(1, n):
                mode = sum(arr[x][v]*cexp(-2j*pi*k*x/size) for x in range(size))/size
                require(abs(mode) < 2e-14, "low spatial mode")
    def norms(arr):
        return (sum(map(max, zip(*arr)))/size, max(map(sum, arr))/size,
                sum(map(sum, arr))/(size*size))
    require(norms(h) == (5, 1, 1) and norms(after) == (5, 5, 1), "refocusing")
    print("cyclic free transport (mean_v max_x, max_x mean_v, mean_xv) (5,1,1) -> (5,5,1)")
    print("spatial-average substitution rejected")


if __name__ == "__main__":
    print("PC-11494 | finite identity checks only | no official checker")
    check_measure()
    check_powers()
    check_azimuth()
    check_comparisons()
    check_transport()
    print("PASS | no numerical claim about the threshold or nonlinear evolution")
