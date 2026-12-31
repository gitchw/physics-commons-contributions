"""Finite checks accompanying PC-8769. Uses the Python standard library only."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys


PIN = "25809666e4ecd82503370d23c3647f77abba34bf46365f1dd12e6b0ef9e2ee26"
# Line numbers include the definitions. This indexes citations, not implicit uses.
LINES = {
    "b:pres": "245 266 454 654 938 966 1085 1313 1323 1865 2222 2239 2276 2459 2500 2529 2584 3010 3071",
    "b:ordinary": "250 504 540 654 850 1204 1242 1313 1572 1593 1785 3071 3073",
    "b:tail": "253 266 398 443 504 654 975 1044 1085 1313 1572 1604 1902 1981 2276 2488 3010",
    "b:mean": "254 270",
    "s:fail": "1310 1313 1337 1376 2459",
    "s:big": "1340 1417 1446",
    "s:bad": "1333 1344 1417 1446",
    "g:detour": "2581 2590",
    "c:apriori": "395 755 1367",
    "s:radius": "1368 1417",
    "eqref{U}": "128 202 205 238 387 516 637 775 833 1218 1632 1751 1781 1813 3035",
}


def require(ok, label):
    if not ok:
        raise ValueError(label)


def reject(fun, label):
    try:
        fun()
    except ValueError:
        return
    raise ValueError("negative control accepted " + label)


def exponents(beta, a, k, xi, local, second=False):
    require(0 < beta < a < k, "absorb the coarse tail")
    require(second or k < F(1, 4), "initial secant exponent")
    require(0 < xi and 4 * xi < min(1, a / 2), "tube and bad-chain exponents")
    require(local > 0 and beta + 4 * local < a, "selected contact test")
    require(not second or local > 5, "constant shift angular sum")
    require(6 - beta > 0, "overwhelming probability threshold")


def test_parameters():
    count = 0
    for beta in (F(1, 1000), F(1, 20), F(1, 8), F(249, 1000), F(1, 4) - F(1, 10**9)):
        for second in (False, True):
            k = F(201) if second else (beta + F(1, 4)) / 2
            a = F(200) if second else (beta + k) / 2
            xi = min(F(1, 100), a / 32)
            local = (a - beta) / 10
            exponents(beta, a, k, xi, local, second)
            count += 1
    bad = [
        (beta, beta, k, xi, local, True),
        (F(1, 8), F(1, 5), F(1, 4), F(1, 100), F(1, 100)),
        (F(1, 8), F(1, 5), F(9, 40), F(1, 20), F(1, 100)),
        (F(1, 8), F(1, 5), F(9, 40), F(1, 100), F(1, 40)),
        (F(1, 8), F(200), F(201), F(1, 100), F(5), True),
    ]
    for i, args in enumerate(bad):
        reject(lambda: exponents(*args), "exponents " + str(i))
    print(f"Exponent choices {count} passed, {len(bad)} invalid choices rejected")


def second(f, center, step):
    return (f(center - step) + f(center + step) - 2 * f(center)) / step**2


def test_normalization():
    # Do not choose Q^3=n, which would hide an inverted multiplier.
    n, q, p = F(625), F(7), F(2, 5)
    h = lambda y: 4 - y**2 - y**4
    t = 2 * p + 4 * p**3
    scaled = lambda x: n / q * (h(p) - h(p + x / q) - t * x / q)
    for lam, r in product((F(1, 80), F(1, 64)), (F(1), F(4, 3), F(2))):
        lhs = second(scaled, 0, r * q * lam)
        raw = -second(h, p, r * lam)
        require(lhs == n / q**3 * raw, "equation (18)")
        reject(lambda: require(lhs == q**3 / n * raw, "inverted"), "PF-1")
    print("Tilt normalization 6 exact identities, 6 reciprocal factors rejected")


def test_geometry():
    # Test the determinant on jets of a support profile, then the chord factor.
    count = 0
    for g, gp, gpp, t in product((F(1), F(5, 4)), (F(-1), F(0), F(1, 3)),
                                  (F(2, 7), F(4)), (F(-1), F(0), F(1, 2), F(1))):
        aa = (g - t * gp)**2 + g * gpp * t**2
        ab = (g - t * gp) * gp - g * gpp * t
        bb = gp**2 + g * gpp
        require(aa * bb - ab**2 == g**3 * gpp > 0, "squared norm Hessian")
        count += 1
    for i in range(101):
        lam = F(i, 100)
        require(lam * (1 - lam) >= min(lam, 1 - lam)**2, "chord")
    reject(lambda: require(F(1)**3 * F(0) > 0, "flat jet"), "zero curvature")
    print(f"Hessian {count} positive jets, 101 chord parameters, zero curvature rejected")


def pin(data):
    require(sha256(data).hexdigest() == PIN, "source revision or line endings")


def audit(path):
    data = path.read_bytes()
    pin(data)
    reject(lambda: pin(data + b"\n"), "modified source")
    lines = data.decode("utf-8").splitlines()
    require(len(lines) == 5208, "line count")
    hits = 0
    for key, expected in LINES.items():
        seen = [str(i) for i, line in enumerate(lines, 1) if key in line]
        require(" ".join(seen) == expected, "source occurrences " + key)
        hits += len(seen)
    print(f"Source SHA-256 {PIN}")
    print(f"Source index {len(lines)} lines, {len(LINES)} strings, {hits} hits, tampered copy rejected")


def main(args):
    require(len(args) <= 1, "usage: python -B check.py [planar.tex]")
    test_parameters()
    test_normalization()
    test_geometry()
    if args:
        audit(Path(args[0]))
    else:
        print("Source index skipped (supply the pinned planar.tex to include it)")
    print("PASS finite checks only. Neither the analytic proof nor the upstream Lean project was checked by this program.")


if __name__ == "__main__":
    main(sys.argv[1:])
