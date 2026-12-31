"""Exact finite checks for the PC-91443 estimates. No external files needed."""

from fractions import Fraction as F


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def reject(label, test):
    try:
        test()
    except AssertionError as exc:
        require(str(exc) == label, "unexpected failure")
        print("Rejected:", label)
        return
    raise AssertionError("negative control passed: " + label)


def strips(translate=True, extra_box=False):
    # With total averaging width s, the extrema suffice for these affine maps.
    for ell in (2, 5, 11):
        s, T0 = F(1, 4**ell), F(39, 10)
        width = s/4 + (ell + int(extra_box))*3*s/(4*ell)
        for h in (0, s/2, s, 4*s):
            for offset in (0, width):
                for x in (0, T0-s):
                    require(0 <= x+offset <= T0, "oversized smoothing support")
                for x in (s+h, T0+h):
                    y = x - offset - (h if translate else 0)
                    require(0 <= y <= T0, "missing left translation")


def tail(cutoff=4):
    # Square the integral-test bound after dropping the factor 2 ||D||_1.
    for ell in range(2, 49):
        V = 4**ell
        cutoff_sq = cutoff**2 * ell * V
        base = F(8*ell*V, 3*cutoff_sq)
        squared = F(cutoff_sq, (2*ell-1)**2) * base**(2*ell)
        require(squared <= F(16, ell * 9**ell), "undersized cutoff in (7)")
        for delta in (F(1, 6), F(1, 4), F(1, 100)):
            B = ell
            exact = -B + (2*B-1)*(F(1, 2)+delta)
            require(exact == (2*B-1)*delta-F(1, 2), "power exponent")
    require(-2 + 3*(F(1, 2)+F(1, 6)) == 0, "borderline exponent")


def groups(inclusive=False):
    # w denotes pi/J. Test both boundary conventions with rational w.
    for ell in range(3, 18):
        s = F(1, 4**ell)
        for w in (s, s*F(5, 4), s*F(399, 100), 4*s):
            levels = [j for j in range(ell-1, ell+2)
                      if 1 <= w*4**j and
                      (w*4**j <= 4 if inclusive else w*4**j < 4)]
            require(len(levels) == 1, "double-counted group boundary")
            u = F(1, 4**levels[0])
            require(u+w <= 2*w, "endpoint width")
        if ell >= 4:
            # pi>3, so J > 3 V/4 in the group.
            require((F(3, 4)/s)**2 >= 16*ell/s, "group cutoff")


def phi(x):
    # A piecewise-linear proxy tests only support and telescoping.
    return max(0, min(1, 2-2*abs(x)))


def partition(ratio=4):
    for ell in (4, 8, 12):
        V = 4**ell
        for k in range(1, ell+1):
            for t in (F(0), F(1, 9), F(1, 8), F(1, 5),
                      F(1, 4), F(3, 4), F(1), F(-1, 7)):
                v = t*4**k
                value = phi(v/4)
                for j in range(2, ell+1):
                    z = v/4**j
                    band = phi(z) - phi(ratio*z)
                    if band:
                        require(F(1, 8) <= abs(z) <= 1, "band support")
                    value += band
                require(value == phi(v/V), "wrong telescoping factor")


def scales(gamma=F(3, 4)):
    theta = F(7, 8)
    for L in (32, 64, 128, 256):
        k0 = -(-gamma*L // 1)
        start = -(-theta*L // 1)
        for ell in range(start, L+1):
            require(8*k0 - 7*ell <= 8, "uncontrolled low band")
            require(16*L*4**L >= 2*4**ell, "unmeasured square band")
            for k in (k0+1, ell):
                # Raise the coefficient of A_k in (17) to the eighth power.
                lhs = 4**ell * F(4**k, 4**ell)**8 / 4**k
                require(lhs == F(1, 4**(7*(ell-k))), "convolution weight")


def phases():
    # Rationally equivalent sites with relative positions 1/3, 1/5 apart.
    for n in (15, 30, 45):
        for shift in (F(1, 3), F(1, 5)):
            require((n*n*shift).denominator == 1, "phase grouping")
    require((25 * F(1, 3)).denominator > 1, "denominator control")
    for j in (4, 8, 12, 16):
        u, n = F(1, 2**j), 2**j
        height = 2**(7*j//4)
        width = u**2/8
        require(n*n*width == F(1, 8), "spike phase span")
        require((8*width*height)**4 == u, "spike mass power")
        require(height**4 * u**7 == 1, "critical variation")


def main():
    strips()
    tail()
    groups()
    partition()
    scales()
    phases()
    print("Passed: strips, tails, grouping, frequency partition, scale weights, phases and spikes")
    reject("missing left translation", lambda: strips(translate=False))
    reject("oversized smoothing support", lambda: strips(extra_box=True))
    reject("undersized cutoff in (7)", lambda: tail(2))
    reject("double-counted group boundary", lambda: groups(True))
    reject("wrong telescoping factor", lambda: partition(2))
    reject("uncontrolled low band", lambda: scales(F(9, 10)))
    print("PASS: finite identities only. The analytic estimates require proof review.")


if __name__ == "__main__":
    main()
