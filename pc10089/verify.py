"""Deterministic finite checks for PC-10089. Standard library only."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import exp, factorial, fsum, log, sqrt


def require(test, message):
    if not test:
        raise AssertionError(message)


def fourier(t):
    """Finite expansion of exp(t cos x), through degree 22."""
    out = {0: 1.0}
    term = {0: 1.0}
    for n in range(1, 23):
        new = {}
        for k, v in term.items():
            for j in (k - 1, k + 1):
                new[j] = new.get(j, 0.0) + v * t / (2 * n)
        for j, v in new.items():
            out[j] = out.get(j, 0.0) + v
        term = new
    return out


def probe_checks():
    # At fixed Fourier degree integrate both Gaussian components exactly
    # by their characteristic functions. The checks are on finite sums.
    weights = fourier(0.7)
    require(exp(0.7) * 0.7**23 / factorial(23) < 1e-22, "series tail")
    probes = [(0.27, -0.27), (-0.51, 0.51)]
    s, t = 0.5, 0.0025

    def expect(extra, shift, coarse=False, angle=False):
        x, y = shift

        def term(i, j):
            if angle and i + j != 0:
                return 0.0
            u, v = i + x, j + y
            h, k = (i, j) if coarse else (u, v)
            var = u*u + 0.4*u*v + 1.3*v*v + t*(h*h + k*k)
            var += extra * ((u + v)**2 + 0.25*(u - v)**2)
            return weights[i] * weights[j] * exp(-0.5 * var)

        return fsum(term(i, j) for i in weights for j in weights)

    def numerator(extra, coarse=False, angle=False):
        total = []
        for i, j in product((-1, 0, 1), repeat=2):
            shift = tuple(i*x + j*y for x, y in zip(*probes))
            total.append((s / 2)**(abs(i)+abs(j)) * expect(extra, shift, coarse, angle))
        return fsum(total)

    normalized, raw = [], []
    for noise in (0.0, 0.04, 0.5, 4.0):
        z = expect(noise, (0, 0))
        n = numerator(noise)
        m = numerator(noise, coarse=True)
        p, q = (expect(noise, a) / z for a in probes)
        require(n/z >= (1+s*p)*(1+s*q) - 1e-13, "probe product")
        require(m >= numerator(noise, True, True) - 1e-13, "period averaging")
        bound = s/(1-s) * sqrt(t) * sum(sqrt(x*x+y*y) for x, y in probes)
        require(abs(log(n/m)) <= bound, "fine probe relocation")
        normalized.append(n/z)
        raw.append(z)
    for seq in (normalized, raw):
        require(all(u > v for u, v in zip(seq, seq[1:])), "noise order")
    print("PASS  Gaussian Fourier sums at four noise levels, (3), angle and fine probes")
    # A signed Fourier coefficient reverses the period-average inequality.
    require(1 - 0.5*exp(-0.5) < 1, "signed counterexample")
    print("NEG   1 - cos(X)/2 has larger expectation after a uniform angle")


def determinant(matrix):
    a = [list(map(Q, row)) for row in matrix]
    val = Q(1)
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return Q(0)
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            val *= -1
        val *= a[j][j]
        for i in range(j + 1, len(a)):
            k = a[i][j] / a[j][j]
            for col in range(j, len(a)):
                a[i][col] -= k*a[j][col]
    return val


def grid_checks():
    # Differences of independent increments on two coordinate axes.
    for side in (2, 3, 4):
        pts = list(product(range(side), repeat=2))
        parent = {p: ((p[0]-1, p[1]) if p[0] else (0, p[1]-1)) for p in pts[1:]}

        def cov(p, q):
            x, y = p
            a, b = q
            return min(x, a) + min(y, b) + int(p == q and p != (0, 0))

        def diff(p, q):
            return cov(p, q) - cov(parent[p], q) - cov(p, parent[q]) + cov(parent[p], parent[q])

        def matrix(fn):
            return [[fn(p, q) for q in pts[1:]] for p in pts[1:]]

        det = determinant(matrix(cov))
        require(0 < det == determinant(matrix(diff)) <= 3**len(parent), "tree bound")
        require(max(diff(p, p) for p in parent) <= 3, "tree diagonal")
    require(cov((3, 3), (3, 3)) == 7, "origin control")
    print("PASS  Exact tree determinants for 3, 8 and 15 nonroot grid points")
    print("NEG   A direct diagonal bound by 3 fails before tree subtraction (7)")


def cycle_checks():
    # Reconstruct the connected part from all partitions, separately
    # enumerate oriented cycles, and compare in exact integer arithmetic.
    def a(i, j):
        return 1 + ((7*i + 3*j + 2*i*j) % 11)

    def moment(ids):
        return determinant([[a(i, j) for j in ids] for i in ids])

    @lru_cache(None)
    def connected(ids):
        n = len(ids)
        value = moment(ids)
        for mask in range((1 << (n-1))-1):
            block = (ids[0],) + tuple(v for k, v in enumerate(ids[1:]) if mask & (1 << k))
            value -= connected(block) * moment(tuple(i for i in ids if i not in block))
        return value

    for n in range(2, 8):
        ids = tuple(range(n))
        cycles = 0
        for order in permutations(ids[1:]):
            v = 1
            for i, j in zip((0,) + order, order + (0,)):
                v *= a(i, j)
            cycles += v
        require(connected(ids) == (-1)**(n+1) * cycles, "cycle sign or count")
        require(abs(connected(ids)) != n * cycles, "root overcount")
    print("PASS  Connected determinants versus directed cycles for orders 2 to 7")
    print("NEG   Summing all permutations without fixing a root overcounts")


def endpoint_checks():
    with localcontext() as ctx:
        ctx.prec = 70
        x = Decimal("1e-10")
        root = (4 + x*x).sqrt()
        asinh = ((x + root)/2).ln()
        f = 1/x**2 - 4*asinh/(x**3 * root)
        require(abs(f - Decimal(1)/6) < Decimal("1e-20"), "zero frequency")
    # In 2D, power of r in the small-radius integral is 1 - 2d + alpha.
    def integrable(d, alpha):
        return 1 - 2*d + alpha > -1

    require(integrable(1, Q(1, 2)), "4pi difference")
    require(not integrable(1, 0), "4pi bare pair")
    require(not integrable(Q(3, 2), 1), "6pi marginal")
    print("PASS  Covariance bracket near zero and integrability with a half-power gain")
    print("NEG   The bare 4pi pair and the 6pi pair with just one power are marginal")

    # Arbitrary random constants are invisible on neutral tests.
    field, shifted = (2, -4, 1), (9, 3, 8)
    def smear(x, g):
        return sum(a*b for a, b in zip(x, g))
    for g in ((1, 0, -1), (2, -1, -1)):
        require(smear(field, g) == smear(shifted, g), "neutral shift")
    require(smear(field, (1, 1, 1)) != smear(shifted, (1, 1, 1)), "full shift")
    print("NEG   An independent fair choice of additive shift 0 or 7 changes full tests")


def path_checks():
    # Check the mixed gradient sign with independent formal real components.
    for a, b, u, v in product((-2, 0, 3), repeat=4):
        d = (b-1j*a)/2
        dc = (b+1j*a)/2
        require((-1j*d)*(u-1j*v) + (1j*dc)*(u+1j*v) == -a*u-b*v,
                "integration by parts")
    # A signed test with nearly cancelling integral. The two ratios are
    # samples of h_epsilon/P consistent with the heat error envelope.
    L, eps, mass = 1, 1, 0.001
    envelope = mass**2 * eps**2 + exp(-L**2/(4*eps**2))
    f = (1.0, -0.9)
    ratios = (0.45, 0.5)
    require(all(abs(y-1) <= envelope for y in ratios), "heat envelope")
    step = abs(sum(a*b for a, b in zip(f, ratios)))
    require(step < abs(sum(f))/2, "small-step branch")
    require(L**2 * eps**(-1.5) * envelope >= abs(sum(f))/(2*sum(map(abs, f))),
            "fallback lower bound")
    print("PASS  Gradient signs and the small-shift fallback in (13)")
    print("NEG   The heat error envelope alone need not preserve half the step")

    for p in (2, 3, 6):
        alpha = 1/(p-1)
        require(abs(alpha/2 + (1-alpha)/(2*p) - 1/p) < 1e-14, "interpolation")
        for k in range(2, 18):
            L = 2**k + 1
            T = 2**k
            for mass in (1/L**2, 1/L, 1/sqrt(L)):
                for j in (0, k//2, k):
                    series = sum(2**(-i*alpha) for i in range(j, k)) + 1/(mass*T)
                    bound = 2**(-j*alpha)/(1-2**(-alpha)) + 2/(mass*L)
                    require(series <= bound, "dyadic telescoping")
    require(all((1/L)*L == 1 for L in (2, 4, 8, 16, 32)), "borderline")
    print("PASS  Dyadic estimate for p = 2, 3, 6 and three mass scalings")
    print("NEG   With m = 1/L the terminal error term 1/(mL) stays at one")


if __name__ == "__main__":
    probe_checks()
    grid_checks()
    cycle_checks()
    endpoint_checks()
    path_checks()
    print("Finite checks passed. The continuum argument requires mathematical review.")
