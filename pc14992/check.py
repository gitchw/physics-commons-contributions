"""Exact checks for selected finite identities in proof.md. Standard library only."""
from fractions import Fraction as F


def require(ok, name):
    if not ok:
        raise ValueError(name)


def sectors(chi_offset=40):
    # Represent each angle by its coefficients on (d_0, h, 2*pi).
    def add(*vs):
        return tuple(map(sum, zip(*vs)))

    def sub(x, y):
        return tuple(a - b for a, b in zip(x, y))

    def pos(v, name):
        d, h, tau = v
        d, gap = d + 8*tau, tau
        # d_0 and 2*pi-8*d_0 are both strictly above 100*h.
        require(d >= 0 and gap >= 0 and 100*(d+gap)+h > 0, name)

    turn = (0, 0, 1)
    omega = (3, 20, 0)
    chi = (6, chi_offset, 0)
    collar = (1, 2, 0)
    m1 = sub(omega, (2, 4, 0))
    m2 = sub(turn, (1, 12, 0))
    fold = (3, 2, 0)
    safety = (0, 4, 0)
    pos(sub(sub(m1, collar), safety), "power left")
    pos(sub(sub(turn, add(m2, collar)), safety), "power right")
    pos(sub(sub(omega, fold), safety), "cutoff left")
    pos(sub(sub(chi, safety), add(omega, fold)), "small sector left")
    pos(sub(sub(m2, collar), add(chi, safety)), "small sector right")
    require(sub(omega, add(m1, collar)) == (1, 2, 0), "wave overlap")


def margins(k=32):
    # Rational lower/upper bounds used here: 3 < pi < 22/7.
    require(all((k * theta) % 2 == 0 for theta in (F(1, 8), F(1, 4))),
            "fold centers")
    require(F(1, 4) - F(1, 8) > F(2, k), "disjoint bands")
    gap = (F(1, 2) - F(9, 32))*3 - F(2, 100)
    require(gap*F(99, 100) > F(1, 2), "lower angle in (17)")
    require(F(22, 14)*F(101, 100) < 2, "upper angle in (17)")
    require(F(5, 4)*50 > 60 and 99 > 50, "inverse and middle")
    require(99 + 100*k > 2*50, "persistence lower")
    require(2*k - F(3, 2)*k > 2, "persistence upper")
    require(F(3, 2)*k - F(5, 4)*k > 2, "pullback left edge")


def endpoint(center=75, shift=F(3, 2)):
    # Work in independent variables b', R=rho*P, S=rho*P', M=L+delta,
    # e=first chart error, d=second log error, g=second chart error.
    # Both expressions have degree <= 1 separately in each variable.
    # Their equality on a two-point grid per variable is an identity test
    # by repeated linear interpolation.
    from itertools import product
    k = 32
    for b1, R, S, M, e, d, g in product((F(0), F(1)), repeat=7):
        a1 = 50*R
        r1 = k*b1 - k*R*M + e
        b2 = S*(100 + k*(b1 - shift*a1))
        r2 = k*b2 - k*S*(100 + r1 + d) + g
        expected = k*k*S*R*(M-center) - k*S*(e+d) + g
        require(r2 == expected, "two-step cancellation")


def check():
    for fn in (sectors, margins, endpoint):
        fn()
        print("PASS", fn.__name__)
    for label, fn, reason in (
        ("sector collision", lambda: sectors(22), "small sector left"),
        ("wrong exponent", lambda: margins(31), "fold centers"),
        ("wrong center", lambda: endpoint(74), "two-step cancellation"),
        ("wrong radial shift", lambda: endpoint(75, F(5, 4)), "two-step cancellation"),
    ):
        try:
            fn()
        except ValueError as exc:
            require(str(exc) == reason, "unexpected rejection")
            print("REJECT", label, "-", exc)
        else:
            raise RuntimeError("missed negative control " + label)
    print("Only the listed identities and margins were checked. Expert review required.")


if __name__ == "__main__":
    check()
