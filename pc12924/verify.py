"""Auxiliary exact checks for PC-12924. No floating-point comparisons or downloads."""
from fractions import Fraction as F
from math import factorial as fac
from sys import argv


def check(flag, message):
    if not flag:
        raise ValueError(message)


def poly(*a):
    a = list(map(F, a))
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def add(*args):
    out = [F(0)] * max(map(len, args))
    for a in args:
        for i, v in enumerate(a):
            out[i] += v
    return poly(*out)


def scale(a, c):
    return poly(*(v * c for v in a))


def mul(a, b):
    out = [F(0)] * (len(a) + len(b))
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            out[i+j] += v*w
    return poly(*out)


def derivative(a):
    return poly(*(i*a[i] for i in range(1, len(a))))


def lag(j, alpha):
    """L_j^alpha divided by its value at zero."""
    if j < 0:
        return ()
    out = [F(1)]
    for i in range(j):
        out.append(out[-1]*(i-j)/((i+1)*(F(alpha)+i+1)))
    return poly(*out)


one = poly(1)
z = poly(0, 1)


def pair(k, n, s, mutation=""):
    # Work with z=2y/h. Clear h+kappa from the signed equations (3)-(4).
    # The two rescaled polynomials are M_n and n*M_{n-1}/(h+kappa).
    s = F(s)
    hh = n*n + 2*n*s + k*k
    x = lag(n, 2*s)
    m = lag(n-1, 2*s)
    if mutation == "radial-sign":
        m = scale(m, -1)
    check(mul(z, derivative(x)) == scale(add(x, scale(m, -1)), n),
          "first radial equation")
    check(scale(mul(z, derivative(m)), n) ==
          add(scale(x, hh-k*k), scale(mul(poly(-n-2*s, 1), m), n)),
          "second radial equation")
    ell, c = n/(n+2*s), n*(n+s)/hh
    j0 = 2*(n+s)*k*k/((n+2*s)*hh)
    check(1+ell-2*c == j0, "pair cancellation")
    xx, mm, xm = mul(x, x), mul(m, m), mul(x, m)
    p = add(xx, scale(mm, ell), scale(xm, -2*c))
    direct = add(mul(poly(s-1, -F(1, 2)), p), scale(mul(z, derivative(p)), F(1, 2)))
    T = poly(k*k*(n+s)/hh, F(1 if mutation == "slope-sign" else -1, 2))
    from_ode = add(mul(T, add(xx, scale(mm, -ell))), scale(p, -1))
    check(direct == from_ode, "spatial slope identity (5)")
    if n:
        w = scale(mul(z, lag(n-1, 2*s+1)), 1/(2*s+1))
        check(x == add(m, scale(w, -1)), "contiguous Laguerre identity")
        rhs = add(mul(poly(s-1, -s*hh/(2*(n+s)*k*k)), mm),
                  scale(mul(add(T, poly(c-1)), mul(m, w)), -2/j0),
                  scale(mul(add(T, poly(-1)), mul(w, w)), 1/j0))
        check(direct == scale(rhs, j0), "higher-channel formula (7)")
        # In (10), write b*y and c*y^2 as polynomials in z.
        v = lag(n-1, 2*s+1)
        by = scale(z, (n*s+k*k)*(n+2*s)/(2*(n+s)*k*k*(2*s+1)))
        cyy = scale(mul(z, z), hh*(n+2*s)/(2*(n+s)*k*k*(2*s+1)**2))
        hpoly = add(mm, scale(mul(by, mul(m, v)), -2), mul(cyy, mul(v, v)))
        check(p == scale(hpoly, j0), "density formula (10)")
    return p, direct


def shell(N, mutation=""):
    # At t=0, group by n+k=N. Every polynomial shares exp(-z).
    exact = ()
    slope = ()
    for k in range(1, N+1):
        n = N-k
        p, dp = pair(k, n, k)
        mass = F(4*k*fac(n+2*k), N**3*fac(n)*fac(2*k)**2)
        if mutation == "double-zero" and n == 0:
            mass *= 2
        weight = poly(*([0]*(2*k-2)), mass)
        exact = add(exact, mul(weight, p))
        slope = add(slope, mul(weight, dp))
    axis = scale(add(*(mul(lag(j, 0), lag(j, 0)) for j in range(N))), F(2, N**4))
    check(exact == axis, "axis versus signed shell density")
    m = lag(N-1, 1)
    check(slope == scale(mul(z, mul(m, m)), F(-1, N*N)), "shell slope (14)")


def constants(mutation=""):
    e8 = sum((F(1, fac(i)) for i in range(9)), F())
    check(e8 > F(8, 3) and e8 + F(10, 9*fac(9)) < F(68, 25), "e bounds")
    check(F(68, 25)**2 < F(15, 2), "e square")
    check(F(69, 20)**2 < 12 and F(2, 9)**29 < F(23, 200)**20, "k=2 gamma")
    # For k>=3, H_{k+1}/H_k is bounded by the product below.
    check(F(7, 6)*F(3, 2)*4/(6*7)**2 < F(1, 100), "geometric tail")
    h3 = F(6*2*4**3, fac(5)**2*5)
    bound = F(15, 4)*(F(3, 2)*F(23, 200) + F(100, 99)*h3)
    check(bound < (F(1, 2) if mutation == "overclaim" else F(3, 4)),
          "ground-state comparison")
    return bound


def run():
    count = 0
    for k in range(1, 7):
        for v in ([F(1, 100), F(2, 5), F(4, 5), F(1)] if k == 1 else
                  [k-F(1, 2*k), k-F(1, 4*k), F(k)]):
            for n in range(0, 10):
                pair(k, n, v)
                count += 1
    print(f"PASS exact radial and paired polynomial checks: {count} parameter triples")
    for N in range(1, 13):
        shell(N)
    print("PASS exact nonrelativistic principal shells: N=1,...,12")
    print(f"PASS all-k arithmetic majorant in (9): {constants()} < 3/4")
    print("Auxiliary checks only. The analytic proofs require expert review.")


def negatives():
    for name, test, reason in [
        ("radial-sign", lambda: pair(1, 2, F(3, 5), "radial-sign"), "first radial equation"),
        ("slope-sign", lambda: pair(2, 3, F(9, 5), "slope-sign"), "spatial slope identity (5)"),
        ("double-zero", lambda: shell(4, "double-zero"), "axis versus signed shell density"),
        ("overclaim", lambda: constants("overclaim"), "ground-state comparison"),
    ]:
        try:
            test()
        except ValueError as exc:
            check(str(exc) == reason, "unexpected reason for rejection")
            print(f"PASS rejected {name}: {exc}")
        else:
            raise ValueError("accepted mutation " + name)


if __name__ == "__main__":
    if argv[1:] == ["--negative"]:
        negatives()
    elif len(argv) == 1:
        run()
    else:
        raise SystemExit("usage: python -I -B verify.py [--negative]")
