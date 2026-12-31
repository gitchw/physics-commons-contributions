"""Supplementary checks for PC-9694. Python 3.9+, standard library only."""
from fractions import Fraction as F
from math import cos, sin, pi, gcd, sqrt, floor, hypot, isclose


def require(ok, message):
    if not ok:
        raise ValueError(message)


def reject(operation, label):
    try:
        operation()
    except ValueError as exc:
        require(str(exc) == label, "unexpected reason for rejection")
        print("negative control rejected:", label)
        return
    raise RuntimeError("negative control accepted: " + label)


def block_count(t, trial):
    actual = max(m * (t - 2*m + 1) for m in range(1, t//2 + 1))
    require(trial == actual, "block count")
    require(8*actual >= t*t, "quadratic growth")


def cover(N, p, q):
    require(0 < p*N < q and gcd(p, q) == 1, "outside open rotation interval")
    g = gcd(2, q)
    r, a = q//g, 2*p//g
    require(gcd(r, a) == 1 and g*a == 2*p and g*r == q, "half-turn reduction")
    return g, r, a


def check_bounds():
    for t in range(2, 1001):
        block_count(t, (t+1)**2//8)
    # Clear denominators with y = eta, 0 <= y <= 1/100.
    # (1-y) - (1-6y)(1+2y)^2 = y + 20y^2 + 24y^3.
    # (1+6y)(1-2y)^2 - (1+y) = y - 20y^2 + 24y^3.
    require(1 - 20*F(1, 100) > 0 and F(32, 256) < F(1, 5), "curvature margins")
    count = 0
    for N in (8, 16, 32):
        for q in range(N+1, 121):
            for p in range(1, (q-1)//N + 1):
                if gcd(p, q) != 1:
                    continue
                g, r, a = cover(N, p, q)
                for t in (2, 3, 4, 5, 6, 7, 16, 59):
                    M = (t+1)**2//8
                    for H in (r*t+1, r*(t+1)):
                        require((H-1)//r == t, "integer horizon")
                        require(F(g, 32*r*r*M) <= F(g, 4*(H-r)**2) <= F(g, H*H),
                                "uniform coefficient")
                        count += 1
    print("integer optimizations: 999; rational bound cases:", count)


def check_join(p, q, t, B=0.5):
    # Unit circle, arclength angles. Compare the complete concatenation
    # with the sum of unmodified blocks, using the most distant allowed cut.
    g, r, a = cover(8, p, q)
    m = max(range(1, t//2+1), key=lambda z: z*(t-2*z+1))
    step = a*pi/r
    shifts = [i*pi/(2*r*m) for i in range(m+1)]
    states = shifts + [shifts[-1]]*(t-2*m) + shifts[-2::-1]
    require(len(states) == t+1 and states.count(shifts[-1]) == t-2*m+1, "block list")
    pins = [j*a*pi + states[j] + i*step for j in range(t) for i in range(r)]
    pins.append(t*a*pi)
    edges = [y-x for x, y in zip(pins, pins[1:])]
    require(all(0 < edge < 2*pi for edge in edges), "inadmissible join")
    loss = 2*t*r*sin(step/2) - sum(2*sin(edge/2) for edge in edges)
    require(0 < loss <= B*pi*pi/(4*r*r*m) + 1.e-11, "transition budget")


def normal(psi, c, freq, eps):
    d = c + eps*cos(freq*psi)
    d1 = -freq*eps*sin(freq*psi)
    d2 = -freq**2*eps*cos(freq*psi)
    b = 2*c-d
    h = cos(b)
    h1 = sin(b)*d1
    rho = h*(1-d1*d1) + sin(b)*d2
    return h*cos(psi)-h1*sin(psi), h*sin(psi)+h1*cos(psi), d, rho


def reflection(N, freq, eps):
    c = pi/N
    for i in range(257):
        psi = 2*pi*(i+0.31)/257
        x, y, d, rho = normal(psi, c, freq, eps)
        X, Y, e, _ = normal(psi+2*c, c, freq, eps)
        dx, dy = X-x, Y-y
        chord = hypot(dx, dy)
        nx, ny = cos(psi+d), sin(psi+d)
        require(rho > 0 and 0 < d < 2*c, "convexity or angle")
        require(abs(dx*nx+dy*ny) < 2.e-13*chord and dy*nx-dx*ny > 0
                and abs(d+e-2*c) < 2.e-13, "periodic boundary")


def spectral(N, H, flip=False):
    k, c = 3*N//2, pi/N
    eps = cos(c)/(256*(k*k+2)*H*H)
    reflection(N, k, eps)
    Rplus, _, _, _ = normal(0, c, k, eps)
    x, y, _, rho = normal(pi/k, c, k, eps)
    Rminus = hypot(x, y)
    require(isclose(Rplus-Rminus, 2*sin(c)*sin(eps), abs_tol=4.e-16), "radius identity")
    s = sin(pi/k)
    b = s/(2*Rminus)
    diag = 2*b - 2*s/rho
    eta = k*k*eps*sin(c+eps)/rho
    J = floor(pi/(2*sqrt(eta))) + 1
    for j in (H, J):
        eig = 4*b*(eta-sin(pi/(2*j))**2)
        require((eig < 0 if j == H else eig > 0), "spectral sign")
        # Apply the actual tridiagonal Hessian to a sine vector.
        for i in range(1, j):
            v = sin(i*pi/j)
            near = sin((i-1)*pi/j) + sin((i+1)*pi/j)
            residual = diag*v + (-b if flip else b)*near - eig*v
            require(abs(residual) <= 2.e-14, "Hessian off-diagonal")
    print("N=%d k=%d H=%d J=%d; negative at H and positive at J" % (N, k, H, J))


def main():
    check_bounds()
    for p, q in ((1, 9), (1, 10), (2, 17), (3, 26), (5, 41)):
        for t in range(2, 22):
            check_join(p, q, t)
    print("circle concatenations: 100")
    for N in (8, 16, 32):
        for H in (2*N, 4*N):
            spectral(N, H)
    reject(lambda: block_count(7, 7), "block count")
    reject(lambda: cover(8, 1, 8), "outside open rotation interval")
    reject(lambda: cover(8, 1, 4), "outside open rotation interval")
    reject(lambda: check_join(2, 17, 6, B=0), "transition budget")
    reject(lambda: reflection(8, 16, 1.e-5), "periodic boundary")
    reject(lambda: spectral(8, 16, flip=True), "Hessian off-diagonal")
    print("PASS: supplementary checks only; no official checker")


if __name__ == "__main__":
    main()
