"""Independent floating-point diagnostics for PC-91369. No part of the proof uses them."""
import math as m
import os
import sys

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp


def require(flag, explanation):
    if not flag:
        raise ValueError(explanation)


def integral(f):
    return quad(f, 0, m.pi/2, epsabs=2e-12, epsrel=2e-12, limit=300)[0]


def verify_periods(P, Q, D, M1, M2, k):
    require(P > Q > 0 and D > 0, "period order")
    require(abs(P-Q-D) < 1e-9*D, "period difference")
    require(0 < k*M1 < D and 0 < k*M2 < M1, "moment inequalities")


def periods(A, B, C, k):
    require(A > B > C > 0 and C < k < A and k != B, "period domain")
    lo, hi = sorted((B, k))
    # x=hi+(A-hi)sin^2(t), y=C+(lo-C)sin^2(t).
    def top(t):
        z = hi+(A-hi)*m.sin(t)**2
        shift = (A-hi)*m.sin(t)**2
        return 2*m.sqrt(z/((hi-C+shift)*(hi-lo+shift)))

    def bottom(t):
        z = C+(lo-C)*m.sin(t)**2
        shift = (lo-C)*m.cos(t)**2
        return 2*m.sqrt(z/((A-lo+shift)*(hi-lo+shift)))

    def weight(t, j):
        # r=k tan^2(t) in the negative-axis integral
        s, c = m.sin(t)**2, m.cos(t)**2
        return 2*k*s*(c/k)**j/m.sqrt((A*c+k*s)*(B*c+k*s)*(C*c+k*s))

    P, Q = integral(top), integral(bottom)
    M = [integral(lambda t: weight(t, j)) for j in range(3)]
    verify_periods(P, Q, *M, k)
    return P, Q, *M


def verify_root(n, s, P, Q, derivative, dk):
    require(n*Q < s < n*P, "zero outside period bracket")
    require(derivative*dk > 0, "angular sign")


def compare_last(A, B, C, X, V, L, x0, y0, k, n, s, per, derivative):
    """Reconstruct both end integrals from scalar phases, using only the measured s."""
    P, Q, _, M1, M2 = per
    lo, hi = sorted((B, k))
    sumdot = -2*float(X @ V)
    proddot = 2*A*B*C*float((L*X) @ (L*V))
    xdot = (x0*sumdot-proddot)/(x0-y0)
    ydot = sumdot-xdot

    def phase(q, v):
        if abs(v) < 1e-12:
            q = round(q)
        return m.copysign(m.asin(m.sqrt(q)), v)

    alpha = phase((x0-hi)/(A-hi), xdot)
    beta = phase((y0-C)/(lo-C), ydot)

    def upper(t, state):
        a = state[0]
        dx = (A-hi)*m.sin(a)**2
        x = hi+dx
        inv = 1/(hi-k+dx)
        return m.sqrt((hi-C+dx)*(hi-lo+dx)/x), inv, inv*inv

    def lower(t, state):
        b = state[0]
        dy = (lo-C)*m.cos(b)**2
        y = lo-dy
        inv = 1/(k-lo+dy)
        return m.sqrt((A-lo+dy)*(hi-lo+dy)/y), inv, inv*inv

    def segment(rhs, angle, dt, period):
        sol = solve_ivp(rhs, (0, dt), (angle, 0, 0), method="DOP853",
                        rtol=2e-12, atol=2e-14, max_step=period/12)
        require(sol.success, "phase integration")
        return sol.y[:, -1]

    a, neg_R1, neg_R2 = segment(upper, alpha, s-n*P, P)
    b, S1, S2 = segment(lower, beta, s-n*Q, Q)
    d1 = hi-k+(A-hi)*m.sin(a)**2
    d2 = k-lo+(lo-C)*m.cos(b)**2
    predicted = 1.5*d1*d2*(S2-neg_R2-n*M2)
    err1 = abs((n*M1-neg_R1)/S1-1)
    err2 = abs(predicted/derivative-1)
    require(err1 < 2e-5 and err2 < 2e-5, f"moment or derivative residual {err1}, {err2}")
    return max(err1, err2)


def ray(axes, w, theta, order, tag):
    # X = diag(a,b,c) w / |w|. Diagonalize the restriction of L to T_X E.
    a, b, c = axes
    A, B, C = a*a, b*b, c*c
    L = 1/np.square(axes)
    X = np.array(axes)*w/np.linalg.norm(w)
    normal = L*X
    normal /= np.linalg.norm(normal)
    frame = np.linalg.qr(normal.reshape(3, 1), mode="complete")[0][:, 1:]
    val, E = np.linalg.eigh(frame.T @ (L[:, None]*frame))
    x0, y0 = 1/val
    require(x0-y0 > 1e-9*A, "source must be nonumbilic")
    e = frame @ E[:, 0]
    if e[np.argmax(abs(e))] < 0:
        e = -e
    f = np.cross(normal, e)
    V = m.cos(theta)*e+m.sin(theta)*f
    k = y0+(x0-y0)*m.sin(theta)**2
    dk = (x0-y0)*m.sin(2*theta)
    per = periods(A, B, C, k)
    P, Q = per[:2]
    det = 1/(A*B*C)
    l1, l2, l3 = map(float, L)

    def rhs(t, state):
        x, y, z, u, v, w, j, jp, h, hp, s = state
        g1, g2, g3 = l1*x, l2*y, l3*z
        g2sum = g1*g1+g2*g2+g3*g3
        force = -(l1*u*u+l2*v*v+l3*w*w)/g2sum
        K = det/g2sum**2
        # W=(LX/|LX|) cross V, d_theta X=J W, h=d_theta J.
        dot = (l1*g1*(g2*w-g3*v)+l2*g2*(g3*u-g1*w)
               +l3*g3*(g1*v-g2*u))/m.sqrt(g2sum)
        dK = -4*K*j*dot/g2sum
        # Nonnegative even at internal RK stages off the surface.
        shift = (A-B)*(1-x*x/A)+(C-B)*(1-z*z/C)
        gap2 = shift**2+4*(A-B)*(B-C)*y*y/B
        return (u, v, w, force*g1, force*g2, force*g3, jp, -K*j,
                hp, -K*h-dK*j, 1/m.sqrt(gap2))

    def zero(t, state):
        return state[6]

    # The initial zero is event number one. K lies in [C/(AB), A/(BC)].
    zero.terminal = order+1
    upper = (order+1)*m.pi*m.sqrt(A*B/C)
    step = 0.45*m.pi*m.sqrt(B*C/A)
    result = solve_ivp(rhs, (0, upper), [*X, *V, 0, 1, 0, 0, 0],
                       events=zero, method="DOP853", max_step=step,
                       rtol=2e-12, atol=2e-14)
    require(result.status == 1 and len(result.t_events[0]) == order+1, "events")
    grid = result.y
    points, velocities = grid[:3], grid[3:6]
    normsq = np.sum((L[:, None]*points)**2, axis=0)
    # Joachimsthal integral |LX|^2 (V.LV) = k/(ABC).
    err = max(np.max(abs(np.sum(L[:, None]*points**2, axis=0)-1)),
              np.max(abs(np.sum(velocities**2, axis=0)-1)),
              np.max(abs(np.sum(L[:, None]*velocities**2, axis=0)*normsq/(det*k)-1)))
    require(err < 1e-8, "constraint, speed or first integral")
    margins = []
    for n, row in enumerate(result.y_events[0][1:], 1):
        deriv = -row[8]/row[7]
        s = row[10]
        verify_root(n, s, P, Q, deriv, dk)
        margins.append(min(s-n*Q, n*P-s)/(n*(P-Q)))
    residual = compare_last(A, B, C, X, V, L, x0, y0, k, order, s, per, deriv/dk)
    print(f"{tag:14} {order:2} {k-B:+.4e} {P/Q:7.4f} {min(margins):.3e} "
          f"{deriv/dk:.4e} {err:.1e} {residual:.1e}")
    return order


def main():
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}, SciPy {scipy.__version__}")
    stress = [(9, 4, 1, 4-1e-5), (9, 4, 1, 4+1e-5),
              (1.000001, 1, 0.999999, 1.0000005), (1e4, 3, 1e-4, 7000),
              (100, 4, 1, 1.000001), (100, 4, 1, 99.999999)]
    for args in stress:
        periods(*args)
    print(f"PASS {len(stress)} stress cases for periods and moments")
    print("ray            n   k-B         P/Q    min margin  dt_n/dk  invariant moments")
    total = 0
    for i in range(4):
        total += ray((3, 2, 1), (1, 2, 3), 0.31+i*m.pi/2, 12, f"quadrant-{i+1}")
    for sign in [-1, 1]:
        total += ray((3, 2, 1), (0, 1, 0), m.asin(m.sqrt((3+sign*1e-3)/8)),
                     4, f"near-B{sign:+d}")
    total += ray((3, 2, 1), (m.sqrt(5), 1e-3, m.sqrt(3)), 0.34, 5, "near-umbilic")
    total += ray((1.003, 1, 0.998), (1, 1, 1), 1.19, 32, "near-sphere")
    total += ray((2, 1, 0.15), (1, 0, 1), 0.47, 6, "flat")
    total += ray((15, 1.4, 1), (0, 1, 0), 1.12, 5, "long")
    print(f"PASS {total} positive Jacobi zeros, brackets, signs and invariants")
    P, Q, D, m1, m2 = periods(9, 4, 1, 6)
    mid = P+Q
    verify_root(2, mid, P, Q, 1, 1)
    bad = [
        ("middle value", lambda: periods(9, 4, 1, 4)),
        ("swapped periods", lambda: verify_periods(Q, P, D, m1, m2, 6)),
        ("wrong factor", lambda: verify_periods(P, Q, 2*D, m1, m2, 6)),
        ("excess moment", lambda: verify_periods(P, Q, D, m1, m1, 6)),
        ("strict endpoint", lambda: verify_root(2, 2*P, P, Q, 1, 1)),
        ("reversed sign", lambda: verify_root(2, mid, P, Q, -1, 1)),
    ]
    for label, test in bad:
        try:
            test()
        except ValueError as exc:
            print(f"PASS rejected {label} ({exc})")
        else:
            raise AssertionError(label)
    print("Diagnostics only. The analytic proof is independent of this run.")


if __name__ == "__main__":
    main()
