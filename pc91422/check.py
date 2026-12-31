"""Diagnostics for one negative block with two switches per half. Python 3.10+."""
from dataclasses import dataclass, replace
from math import atan, atanh, cos, cosh, fsum, isclose, sin, sinh, sqrt, tanh


def require(ok, where):
    if not ok:
        raise ValueError(where)


def close(a, b, where):
    require(isclose(a, b, rel_tol=3e-9, abs_tol=3e-10), where)


def quad(f, upper):
    # Composite Simpson rule, used only in diagnostics.
    n = 512
    step = upper / n
    return (step / 3) * fsum(
        (1 if j in (0, n) else 2 if j % 2 == 0 else 4) * f(j * step)
        for j in range(n + 1)
    )


@dataclass(frozen=True)
class Row:
    A: float
    P: float
    a: float  # negative acceleration time per side
    t: float  # positive saturation time per side
    Z: float
    b: float


def build(A, y):
    require(A > 1 and y >= 0, "parameters")
    h = sqrt(A + 1)
    delta = sqrt(A - 1) / h
    beta = A / (A + 1)

    def D(w):
        return atan(tanh(w) / delta) / delta

    def N(w):
        d = w - y
        return (sinh(w)**2 - sinh(y)**2 - d * sinh(2 * y)) / d**2

    lo, hi = y, y + 2 / delta
    for _ in range(58):
        w = (lo + hi) / 2
        if w - y + sinh(2 * y) / (2 * N(w)) > D(w):
            hi = w
        else:
            lo = w
    B = sqrt(beta / N(w))
    Z = B * sqrt(cosh(w)**2 + (sinh(w) / delta)**2)
    e = B * cosh(y)
    r = h * tanh(y) * sqrt(1 - e**2)
    require(0 <= r < 1, "beyond branch")
    b = e * sqrt(1 - r**2)
    L = quad(lambda q: sqrt(1 - (b * cosh(q))**2), atanh(r))
    a, t = D(w) / h, (w - y) / h
    return Row(A, 2 * (a + t + L), a, t, Z, b)


def check(row, *, enforce_moment=True):
    # Use physical time from the maximum. Recover the join by propagation,
    # without calling the outward-coordinate equations of build().
    A, P, a, t, Z, b = row.A, row.P, row.a, row.t, row.Z, row.b
    require(A > 1 and a > 0 and t > 0 and 2 * (a + t) < P, "durations")
    k, h = sqrt(A - 1), sqrt(A + 1)
    z1 = Z * cos(k * a)
    v1 = -k * Z * sin(k * a)
    u1 = -A * a

    def pair(s):
        return (z1 * cosh(h*s) + (v1 / h) * sinh(h*s),
                h * z1 * sinh(h*s) + v1 * cosh(h*s))

    e, v = pair(t)
    u = u1 + A * t
    require(0 < b < e < 1 and v < 0 and z1 > e, "join order")
    close(u, e * v, "velocity")
    close(e**2 - (1 - e**2) * v**2, b**2, "first integral")
    moment_error = u1*t + A*t**2/2 - (e**2 - z1**2)/2
    if enforce_moment:
        close(moment_error, 0, "switch integral")
    close(v*v - e*e - u*u, -b*b, "join H")
    if enforce_moment:
        close(v1*v1 - z1*z1 - u1*u1, -b*b, "first switch H")
    require((e**2 + v**2) / (1 - e**2) < A, "acceleration")
    require(u1 > z1*v1, "first crossing")
    for j in (range(1, 16) if enforce_moment else ()):
        s = t * j / 16
        z, _ = pair(s)
        require(u1*s + A*s*s/2 - (z*z - z1*z1)/2 > 0, "positive sign")
        s = a * j / 16
        require(A*(a*a-s*s) + z1*z1 - (Z*cos(k*s))**2 < 0, "negative sign")

    # Use z=b sec(theta).
    # This avoids an endpoint singularity and differs from build().
    alpha = atan(sqrt(e**2 - b**2) / b)

    def dt(q):
        return sqrt(1 - (b / cos(q))**2) / cos(q)

    L = quad(dt, alpha)
    close(P/2, a + t + L, "period")
    close(-u, quad(lambda q: ((b/cos(q))**2 +
          ((b/cos(q))**2 - b*b)/(1 - (b/cos(q))**2))
          / (1 - (b/cos(q))**2) * dt(q), alpha), "free impulse")

    # Basis at the join with columns (z,z') and (0,1/z).
    # Its transfer to the trough uses the integral of 1/z^2.
    K = quad(lambda q: dt(q) * (cos(q)/b)**2, alpha)
    # Propagate a second independent initial condition (0,1).
    z2, v2 = sin(k*a)/k, cos(k*a)
    z3 = z2*cosh(h*t) + v2*sinh(h*t)/h
    v3 = z2*h*sinh(h*t) + v2*cosh(h*t)
    wr = e*v3 - v*z3
    close(wr, Z, "Wronskian")
    # Half-transfer has first column (b/Z,0), second (B2,D2).
    # Reflection gives full trace 2*(b/Z)*D2.
    B2, D2 = b*(z3/e + K*wr), wr/b
    require(B2 > 0, "shear")
    trace = 2*(b/Z)*D2
    close(trace, 2, "period trace")

    def free_cost(q):
        z = b / cos(q)
        return z*z * (z*z-b*b)/(1-z*z) * dt(q)

    J = 2*(A*A*(2*a**3-(a-t)**3)/3 + quad(free_cost, alpha))
    return J, trace


def critical_test(A):
    row = build(A, 0.0)
    k, h = sqrt(A - 1), sqrt(A + 1)
    a = row.a
    close(row.t, a, "critical quarter time")
    close(k*sin(k*a)/cos(k*a), h*tanh(h*a), "critical match")
    return row.P


def shape_test(row, y):
    """Quadrature of the switching moment and the two means in section 6."""
    h, beta = sqrt(row.A + 1), row.A / (row.A + 1)
    w = y + h * row.t
    d = w - y
    N = quad(lambda t: 2*(1-t)*cosh(2*(y+t*d)), 1)
    M = N / cosh(2*y)
    M1 = quad(lambda t: 2*t*(1-t)*cosh(2*(y+t*d)), 1) / cosh(2*y)
    Nw = quad(lambda t: 4*t*(1-t)*sinh(2*(y+t*d)), 1)
    require(3*M1 <= M*M, "two means")
    s = sinh(2*y)/(2*N)
    Dp = 1/(2*beta*cosh(w)**2 - 1)
    require(1-Dp > s*Nw/N, "root derivative")
    close(d+s, row.a*h, "integrated moment")
    e = sqrt(beta/N)*cosh(y)
    left, right = build(row.A, y*.99), build(row.A, y*1.01)
    require(left.P < row.P < right.P, "period order")
    require(left.b > row.b > right.b, "trough order")
    require(0 < row.b < e < 1, "height")
    # At the peak S=(A*a^2+z1^2-Z^2)/2. Test the conserved H there.
    z1 = row.Z*cos(sqrt(row.A-1)*row.a)
    S0 = (row.A*row.a**2+z1*z1-row.Z**2)/2
    require(S0 < 0, "peak sign")
    close(-row.Z**2 + 2*row.A*abs(S0), -row.b**2, "peak H")


def continuity_only():
    """Perturb w and recover B from u=zv alone. Omit the moment on purpose."""
    A, y = 3.0, .45
    h, delta = sqrt(A+1), sqrt((A-1)/(A+1))
    w = y + h*build(A, y).t + 1e-4
    D, d = atan(tanh(w)/delta)/delta, w-y
    B = sqrt(2*(A/(A+1))*(D-d)/sinh(2*y))
    Z = B*sqrt(cosh(w)**2+(sinh(w)/delta)**2)
    e = B*cosh(y)
    r = h*tanh(y)*sqrt(1-e*e)
    b = e*sqrt(1-r*r)
    L = quad(lambda q: sqrt(1-(b*cosh(q))**2), atanh(r))
    row = Row(A, 2*((D+d)/h+L), D/h, d/h, Z, b)
    # All state and velocity joins, impulse, period and trace still close.
    check(row, enforce_moment=False)
    try:
        check(row)
    except ValueError as err:
        require(str(err) == "switch integral", "wrong reason for rejection")
    else:
        raise AssertionError("accepted continuity alone")
    print("Rejected a continuous boundary drive at the switch integral.")


def main():
    print("A  y  Pcrit  P  t1  t2  J  trace")
    for A, y in [(1.1, .03), (1.5, .18), (2, .55), (3, .45),
                 (10, .2), (100, .005), (10000, .001)]:
        pc = critical_test(A)
        row = build(A, y)
        J, trace = check(row)
        shape_test(row, y)
        require(pc < row.P, "strict feasibility")
        print(" ".join(f"{x:.9g}" for x in
                       (A, y, pc, row.P, row.a, row.a+row.t, J, trace)))
    base = build(3, .45)
    damaged = [replace(base, a=base.a*1.01), replace(base, t=base.t*.97),
               replace(base, Z=base.Z*1.03), replace(base, b=base.b*1.02),
               replace(base, P=base.P*1.01), replace(base, A=base.A*1.05),
               replace(base, t=0), replace(base, b=-base.b)]
    for row in damaged:
        try:
            check(row)
        except ValueError:
            continue
        raise AssertionError("accepted a damaged row")
    print(f"Rejected {len(damaged)} damaged rows.")
    continuity_only()
    print("Local floating-point checks passed. No optimality inference.")


if __name__ == "__main__":
    main()
