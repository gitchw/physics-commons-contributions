"""Local algebra and adversarial checks for the SQG three-sheet argument.

Run with Python 3.11 or later. No files are read. No PDE is evolved.
"""
from decimal import Decimal as D, localcontext
from itertools import product
from math import exp, log, log1p, sqrt


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def algebra():
    # Independent entries: log r, X, Y, three slopes, three lambda factors,
    # A, B. Both expressions are affine separately in each variable.
    # Testing a two-point grid in every coordinate determines the polynomial.
    count = bad_sign = omitted = 0
    for data in product((-2, 3), repeat=11):
        R, X, Y, p, q, s, l1, l2, l3, A, B = data
        jumps = (A, -A, B)
        slopes = (p, q, s)
        lam = (l1, l2, l3)
        logdist = ((0, R-X, R), (R-X, 0, R-Y), (R, R-Y, 0))
        v = [sum(jumps[j]*lam[j]*(slopes[i]-slopes[j])*logdist[i][j]
                 for j in range(3)) for i in range(3)]
        direct = (v[1]-v[0], v[2]-v[1])
        da, db = q-p, s-q
        adv = (A*l1 - A*l2 + B*l3)*R
        main = (adv*da + l2*B*Y*db,
                adv*db + l2*(A*X*da + (A-B)*Y*db))
        delta = A*(l1-l2)*X*da - B*(l3-l2)*Y*db
        require(direct == (main[0]-delta, main[1]+delta), "gap matrix")
        omitted += direct != main
        bad_sign += direct[0] != main[0]-delta-2*l2*B*Y*db
        count += 1
    require(omitted and bad_sign, "mutation sensitivity")
    print("PASS exact multi-affine identity (3), grid size", count)
    print("REJECT wrong off-diagonal sign on", bad_sign, "grid points")
    print("REJECT missing slope correction on", omitted, "grid points")


def extremes():
    cases = 0
    with localcontext() as ctx:
        ctx.prec = 155
        one, tol = D(1), D("1e-65")
        for A, B in [(1, 1), (1, 3), (3, 1), (999, 1000), (1000, 999)]:
            for power, side in product((1, 3, 9, 20, 40, 75), (0, 1)):
                t = D(10) ** (-power)
                z = t if side == 0 else one-t
                w = one-z
                X, Y = -z.ln(), -w.ln()
                c = (A-B)*Y
                disc = (c*c + 4*A*B*X*Y).sqrt()
                rho = 2*A*X/(disc+c) if c >= 0 else (disc-c)/(2*B*Y)
                N = z*rho+w
                # Differentiate r*h(z) using h'/h in (6), with h factored out.
                P, Q = 1+w*(rho-1)/N, 1-z*(rho-1)/N
                require(min(P, Q) > 0, "positive weights")
                require(abs(P*z+Q*w-1) < tol, "homogeneous gradient")
                # A horizontal derivative tangent to a W level set.
                va, vb = B*Y*(-P), A*X*Q + (A-B)*Y*(-P)
                res = abs(P*va+Q*vb)/(abs(P*va)+abs(Q*vb))
                require(res < tol, "eigenvector cancellation")
                if A > B and side:
                    # X <= w/z. The endpoint scale depends on the strengths.
                    lower = 1/(1+A/((A-B)*Y))
                    require(Q*w+tol >= lower, "small vacuum endpoint")
                    if power == 75 and A == 1000:
                        require(Q*w < D("0.5"), "nonuniform threshold")
                cases += 1
    print("PASS positive gradient and stationary cancellation,", cases,
          "samples through gap fraction 1e-75")
    print("REJECT Q*b/W >= 1/2 at fraction 1e-75 for A=1000, B=999")


def scalar(a, b, A, B, steps):
    # Composite Simpson in log(a/b). This computes W from its integral,
    # independently of the gradient formulas used in extremes().
    def integrand(t):
        z, w = 1/(1+exp(-t)), 1/(1+exp(t))
        X, Y = log1p(exp(-t)), log1p(exp(t))
        c = (A-B)*Y
        disc = sqrt(c*c + 4*A*B*X*Y)
        rho = 2*A*X/(disc+c) if c >= 0 else (disc-c)/(2*B*Y)
        return z*w*(rho-1)/(z*rho+w)
    dt = log(a/b)/steps
    total = integrand(0) + integrand(dt*steps)
    total += sum((4 if i % 2 else 2)*integrand(i*dt)
                 for i in range(1, steps))
    return (a+b)*exp(dt*total/3)


def scalar_tests():
    count = 0
    for A, B in [(1, 1), (1, 4), (4, 1)]:
        for t in (-20, -5, -1, 0, 1, 5, 20):
            a, b = exp(min(t, 0)), exp(min(-t, 0))
            val = scalar(a, b, A, B, 2048)
            coarse = scalar(a, b, A, B, 1024)
            require(abs(coarse/val-1) < 1e-8, "quadrature refinement")
            require(scalar(a/2, b, A, B, 2048) < val, "strip monotonicity")
            require(scalar(a, b/2, A, B, 2048) < val, "exterior monotonicity")
            count += 1
    # With A>B one cannot exclude a small scalar just by a fixed strip width.
    require(scalar(1, exp(-30), 4, 1, 4096) < 1e-8, "degenerate endpoint")
    print("PASS scalar quadrature refinement and both monotonicities,", count,
          "samples")
    print("REJECT proposed lower bound 1e-8 for W(1,exp(-30)) at A=4, B=1")


def negative_controls():
    # Mixed sign quadratic with A=1, B=-1. Take z=1/4.
    X, Y = log(4), log(4/3)
    require(4*Y*Y-4*X*Y < 0, "mixed sign discriminant")
    print("REJECT real eigenvector in mixed-sign example z=1/4")
    # Static graphs f1=0, f2=e^2, f3=3e^2+e*x+x^2.
    # At x=0 only the third sheet contributes to the log part of gap 1.
    ratios = []
    for power in (3, 6, 9):
        e = 10.0**(-power)
        a = e*e
        leading = e*log(1.5)/sqrt(1+e*e)
        ratios.append(leading/(a*(1-log(a))))
    require(ratios[-1] > 1e6 and ratios[0] < ratios[1] < ratios[2],
            "uncoupled-gap control")
    print("REJECT bounding the isolated log term by a*L(a) with unit constant")
    print("static ratios for e=1e-3,1e-6,1e-9", *(f"{x:.5e}" for x in ratios))


if __name__ == "__main__":
    algebra()
    extremes()
    scalar_tests()
    negative_controls()
    print("Local checks only. No official checker, proof certification or flow simulation.")
