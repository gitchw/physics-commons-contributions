"""Local exact checks for examples and algebra in proof.md. Standard library only."""

from fractions import Fraction as F


def require(condition, message):
    if not condition:
        raise ValueError(message)


def cubic(v):
    a = (3*v*v - 1)/(2*v)

    def f(z):
        return z + a*z*z - z**3

    def df(z):
        return 1 + 2*a*z - 3*z*z

    w = -1/(3*v)
    require(df(w) == df(v) == 0 and w != v, "critical points")
    require(f(v) == v*(1+v*v)/2, "critical value")
    require(f(-1) == f(a) == a and df(a) == 1-a*a < -1, "repeller")
    require(w < f(w) < 0, "negative orbit")
    return f(f(v)) + 1


def bracket(left, right):
    require(F(3, 2) <= left < right <= F(8, 5), "interval")
    fl, fr = cubic(left), cubic(right)
    require(fl > 0 > fr, "missing sign change")
    return fl, fr


def direction(h0, h1, h2):
    # P = z + (z^2 - 1)^2 has A = 4 at either fixed point.
    # This checks only the first variations, without a connectivity claim.
    return tuple(-4*(h0 + h1*x + h2*x*x) for x in (-1, 1))


def aligned(h):
    require(direction(*h) == (1, 1), "unmatched parabolic directions")


def radial_derivative(x, T, proposed):
    # psi = T + T (w+b)/(1+bw), b = x/T-1.
    b = x/T - 1
    require(abs(b) < 1 and T*(1-b*b) == proposed, "disk derivative")


def expansion(e, coefficients, errors):
    # Independent explicit sum for solutions of E[j+1] = A[j] E[j] + e.
    for k, result in enumerate(errors):
        prod = F(1)
        total = e
        for a in reversed(coefficients[:k]):
            prod *= a
            total += e*prod
        require(total == result, "block sum")


def negative(label, fn, *args):
    try:
        fn(*args)
    except ValueError as exc:
        print(f"PASS rejected {label} ({exc})")
        return
    raise RuntimeError(f"accepted invalid input {label}")


def main():
    lo, hi = F(3, 2), F(8, 5)
    fl, fr = bracket(lo, hi)
    print(f"PASS cubic endpoint values {fl} and {fr}")
    # a(v) increases. On [lo,hi] this rational inequality suffices.
    a_hi = (3*hi**2 - 1)/(2*hi)
    require(a_hi/(3*lo) + 1/(9*lo**2) < 1, "uniform trapping inequality")
    for _ in range(40):
        mid = (lo+hi)/2
        if cubic(mid) > 0:
            lo = mid
        else:
            hi = mid
    bracket(lo, hi)
    print(f"PASS 40 exact bisections give [{lo}, {hi}]")

    aligned((F(-1, 4), 0, 0))
    require(direction(0, 1, 0) == (4, -4), "independence")
    print("PASS simultaneous first variations at two simple parabolic points")

    count = 0
    for j in range(1, 17):
        u = F(j, 100)
        alpha, beta = -u, u
        for y in [F(-1, 5), F(-1, 13), F(0), u*u]:
            fy = y+(y-alpha)*(y-beta)
            require((fy-alpha)*(y-beta)*(1+y-alpha) ==
                    (fy-beta)*(y-alpha)*(1+y-beta), "ratio identity")
            require(0 < (1+y-beta)/(1+y-alpha) < 1, "real contraction")
            count += 1
    print(f"PASS {count} exact fixed-point ratio checks on real model germs")

    # At a multiplicity-k critical point of z^(k+1), use perturbation
    # -(k+1)u^k z. A split critical point is u and its value is -k u^(k+1).
    for k in range(2, 9):
        u = F(1, 7)
        s = -(k+1)*u**k
        require((k+1)*u**k+s == 0 and u**(k+1)+s*u == -k*u**(k+1),
                "collision")
    print("PASS split critical values for multiplicities 2 through 8")

    for j in range(1, 16):
        T, x, r = F(1, 3), F(j, 48), F(1, 7)
        derivative = 2*x-x*x/T
        radial_derivative(x, T, derivative)
        sigma = 1-r/2
        require(sigma*(1/x+1/(2*T-x))*derivative == 2-r, "integration")
    print("PASS 15 disk derivatives and strict Harnack integration identities")
    vals = [F(1, 2), F(0), F(7), F(1, 5), F(10)]
    errors = [F(1, 17)]
    for a in vals:
        errors.append(a*errors[-1]+errors[0])
    expansion(errors[0], vals, errors)
    print("PASS orbit comparison sum including zero derivative")

    negative("same-sign bracket", bracket, F(3, 2), F(1501, 1000))
    negative("opposite cuts", aligned, (0, 1, 0))
    negative("omitted quadratic term", radial_derivative, x, T, 2*x)
    negative("dropped restart term", expansion, errors[0], vals,
             errors[:-1]+[errors[-1]-errors[0]])
    print("Local arithmetic only. No official or numerical dynamics verdict.")


if __name__ == "__main__":
    main()
