"""Offline algebra and ODE diagnostics for the PC-91563 proof. Python 3.10+."""
from fractions import Fraction as F
from math import comb, cos, sin, pi, exp, copysign
import cmath


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def add(p, q):
    return tuple((p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
                 for i in range(max(len(p), len(q))))


def scale(p, a):
    return tuple(x * a for x in p)


def mul(p, q):
    ans = ()
    for i, x in enumerate(p):
        ans = add(ans, (0,) * i + scale(q, x))
    return ans


def deriv(p):
    return tuple(i * p[i] for i in range(1, len(p)))


def primitive(p):
    return (0,) + tuple(F(x, i + 1) for i, x in enumerate(p))


def exponential_primitive(p, a):
    # Solve r' - a r = p, so e^(-a x) r integrates e^(-a x) p.
    z = [F(0)] * (len(p) + 1)
    for i in reversed(range(len(p))):
        z[i] = ((i + 1) * z[i+1] - p[i]) / a
    return z


def divided_integral():
    # Store the two coefficients of 1 and exp(-a) independently.
    total = 0
    for g in [(0, 1, -1), (0, 1, -3, 2), (0, 0, 1, -2, 1)]:
        for a in [F(3), F(11, 2), F(13)]:
            R = (1, 1, -4, 6, -4, 1)  # extend R as one after x=1
            P = primitive(primitive(primitive(g)))
            direct = exponential_primitive(mul(g, R), a)
            target = (-direct[0]/a**3, sum(direct)/a**3)
            tilted = R
            for _ in range(3):
                tilted = add(tilted, scale(deriv(tilted), -1/a))
            truncated = exponential_primitive(mul(P, tilted), a)
            # Taylor jet of degree two at x=1. Higher powers are interior only.
            p0, p1, p2 = sum(P), sum(deriv(P)), sum(deriv(deriv(P)))/2
            tail = exponential_primitive((p0-p1+p2, p1-2*p2, p2), a)
            got = (-truncated[0], sum(truncated) - sum(tail))
            require(got == target, "third primitive")
            require((-truncated[0], sum(truncated)) != target, "lost tail accepted")
            total += 1
    print("Exact divided integrals with polynomial tails:", total)
    print("Negative control: deleting the tail failed in every case")


def interpolation():
    count = 0
    for m in (5, 6, 8):
        for first in (0, 1):
            nodes = [F(first + i*(i+1), 2) for i in range(m)]
            weights = []
            for x in nodes:
                p = (1,)
                for y in nodes:
                    if y != x:
                        p = mul(p, (-y/(x-y), 1/(x-y)))
                weights.append(p[2])
            for j in range(m + 1):
                v = sum(w*x**j for w, x in zip(weights, nodes))
                if j < m:
                    require(v == int(j == 2), "quadratic extraction")
                    count += 1
                else:
                    require(v != 0, "spurious extra vanishing order")
    print("Exact quadratic-coefficient monomial tests:", count)
    print("Negative control: all six degree-m terms leaked as expected")


def step(y, yp, U, length):
    a = cmath.sqrt(U)
    c = cmath.cosh(a*length)
    s = cmath.sinh(a*length)/a if a else length
    return c*y + s*yp, U*s*y + c*yp


def energy():
    # Piecewise constant ODE fixtures, not smooth admissible examples.
    # Extract the actual Taylor coefficient by complex circle sampling.
    # Independently integrate the primitive formula in real depth.
    total = 0
    for Q, W in [((0, 0, 0), (0.04, -0.07, 0.03)),
                 ((0.13, -0.04, 0.08), (-0.05, 0.06, 0.01))]:
        for k in (0, 0.5, 1.5, 2):
            def left(lam):
                y, yp = 1, -k
                for q, w in reversed(list(zip(Q, W))):
                    y, yp = step(y, yp, k*k + q - lam*w, -1/3)
                return y, yp

            coeff = 0j
            for j in range(32):
                lam = cmath.exp(2j*pi*j/32)
                y, yp = left(lam)
                coeff -= yp/y/lam**2/32
            norm = left(0)[0].real
            n = 4096
            dx = 1/(3*n)
            y, yp = 1, -k
            inner = 0.0
            value = 0.0
            for q, w in reversed(list(zip(Q, W))):
                prev = (y.real/norm)**2
                for j in range(1, n+1):
                    z = step(y, yp, k*k+q, -j*dx)[0]
                    curr = (z.real/norm)**2
                    new = inner + dx*w*(prev + curr)/2
                    value += dx*(inner**2/prev + new**2/curr)/2
                    prev, inner = curr, new
                y, yp = step(y, yp, k*k+q, -1/3)
            require(value > 0 and abs(coeff+value) < 2e-6*value, "energy mismatch")
            require(abs(coeff-value) > value, "wrong energy sign accepted")
            total += 1
    print("Cauchy coefficient vs depth quadrature (relative tolerance 2e-6):", total)
    print("Negative control: reversed energy sign rejected in every case")


def convolution(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i+j] = out.get(i+j, 0) + x*y
    return {k: v for k, v in out.items() if v}


def ordered():
    # Laurent arithmetic with z=exp(i theta). Drop a nonzero common
    # scalar per letter and per integration. Detect any constant
    # integrand explicitly rather than assuming a parity rule.
    A = {-1: -1, 1: 1}
    envelope = {2*i-5: (-1)**(5-i)*comb(5, i) for i in range(6)}

    def primitive_of_word(prev, letter):
        prod = convolution(prev, letter)
        if 0 in prod:
            raise ValueError("secular term")
        out = {k: F(v, k) for k, v in prod.items()}
        out[0] = -sum(out.values())
        return {k: v for k, v in out.items() if v}

    count = 0
    for n, depth in [(16, 3), (21, 4), (31, 6)]:
        B = convolution(envelope, {n: 3, -n: -3, 3*n: 1, -3*n: -1})
        layer = [(0, {0: 1})]
        for r in range(1, depth+1):
            layer = [(odd ^ bit, primitive_of_word(p, letter))
                     for odd, p in layer for bit, letter in enumerate((A, B))]
            for odd, p in layer:
                if odd:
                    end = sum((-v if i % 2 else v) for i, v in p.items())
                    require(end == 0, "nonzero odd word")
                    count += 1
    for label, carrier in [("threshold", {5: 1, -5: -1}),
                           ("low harmonic", {31: 1, -31: -1, 1: 1, -1: -1})]:
        try:
            primitive_of_word({0: 1}, convolution(envelope, carrier))
        except ValueError:
            continue
        raise ArithmeticError(label + " passed")
    print("Exact odd ordered integrals, two-harmonic test:", count)
    print("Negative controls: n=5 at length one and added low harmonic rejected")


def transfer(n, sign, mode):
    # Three ODEs in theta: original, gauge transformed, and a mutation
    # with the same initial matrix but no v^2 term in the original Q.
    # Positive plateau in W, and S flat on open sets around pi Z.
    def rhs(theta, Y):
        z = sin(n*theta)
        t = z*z - 1/9
        S = St = 0.0
        if t > 0:
            S = copysign(exp(-0.15/t), z)
            St = S*0.30*z*cos(n*theta)*n/(t*t)
        s = sin(theta)
        f = s**4*S
        ft = 4*s**3*cos(theta)*S + s**4*St
        dx = 0.25*s
        v = sign*0.04*f/n**2
        vt = sign*0.04*ft/n**2
        W = 0.015 + sign*0.04*f/n
        lo = dx*(1.5**2 - 1.25*W)
        diag = 0.0
        if mode == "gauge":
            diag = v*dx
        else:
            lo += vt
            if mode == "original":
                lo += v*v*dx
        a, b, c, d = Y
        return (diag*a+dx*c, diag*b+dx*d, lo*a-diag*c, lo*b-diag*d)

    def shift(Y, k, t):
        return tuple(a+t*b for a, b in zip(Y, k))

    Y = (1.0, 0.0, 0.0, 1.0)
    count = 768*n
    dt = pi/count
    for i in range(count):
        t = i*dt
        k1 = rhs(t, Y)
        k2 = rhs(t+dt/2, shift(Y, k1, dt/2))
        k3 = rhs(t+dt/2, shift(Y, k2, dt/2))
        k4 = rhs(t+dt, shift(Y, k3, dt))
        Y = shift(Y, [a+2*b+2*c+d for a, b, c, d in zip(k1, k2, k3, k4)], dt/6)
    return Y


def transfer_tests():
    def error(X, Y):
        return max(abs(a-b) for a, b in zip(X, Y))

    for n in (12, 31):
        pair = []
        for sign in (-1, 1):
            T = transfer(n, sign, "original")
            require(error(T, transfer(n, sign, "gauge")) < 1e-10, "gauge mismatch")
            a, b, c, d = T
            require(abs(a*d-b*c-1) < 1e-10, "determinant")
            pair.append(T)
        if n == 12:
            require(error(pair[1], transfer(n, 1, "mutant")) > 1e-10, "missing square")
        else:
            require(error(*pair) < 1e-10, "sign-pair transfer")
    print("Smooth transfer: four original/gauge and determinant tests passed")
    print("Smooth n=31 pair matched to 1e-10 in the test transfer")
    print("Negative control: deleting v squared detected at n=12")


if __name__ == "__main__":
    divided_integral()
    interpolation()
    energy()
    ordered()
    transfer_tests()
    print("PASS: local diagnostics only, no verification of asymptotic bounds")
