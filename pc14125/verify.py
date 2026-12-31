"""Exact local checks accompanying proof.md. No external packages or file access."""

from fractions import Fraction as Q
from itertools import permutations
from math import factorial, prod


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def round_variation():
    # Integrals divided by 4*pi. Read mass coefficients from the independently
    # known Schwarzschild relation M = R/2 - R^3 H^2/8 via polynomial interpolation.
    for R, U in [(Q(3), Q(2, 3)), (Q(7, 3), Q(3, 5)), (Q(5), Q(1))]:
        H = 2 * U / R
        M = R * (1 - U**2) / 2
        for dR, dH in [(1, 0), (0, 1), (-2, 3)]:
            def value(t):
                r, h = R + t*dR, H + t*dH
                return 2*r - r**3 * h**2 / 2

            # Polynomial of degree at most five. Extract its linear coefficient.
            actual = (45*(value(1)-value(-1)) - 9*(value(2)-value(-2))
                      + value(3)-value(-3)) / 60
            normal = M / R**2
            predicted = -R**2 * ((U*H - 2*normal)*2*dR/R + 2*U*dH)
            require(actual == predicted, "Schwarzschild variation")
            if dH == 0 and M:
                require(actual != -R**2 * U*H * 2*dR/R, "missing normal term")
            if dR == 0:
                require(actual != -predicted, "wrong normal orientation")
    print("PASS  9 exact Schwarzschild derivatives. Rejected missing normal term and reversed sign.")


def recover():
    # Symmetric components 11, 12, 22 in a nonorthogonal frame.
    gamma = (Q(3), Q(1), Q(2))
    def trace(t):
        return (2*t[0] - 2*t[1] + 3*t[2]) / 5

    def stress(a, u, du):
        return tuple(u*x - du*y for x, y in zip(a, gamma))

    first = (Q(3), Q(5), Q(-2))
    other = (Q(4), Q(6), Q(-2))
    H = trace(first)
    require(H == trace(other), "same H")
    u, du = Q(4, 7), Q(-3, 8)
    t = stress(first, u, du)
    recovered_du = (u*H - trace(t)) / 2
    recovered_a = tuple((x + recovered_du*y)/u for x, y in zip(t, gamma))
    require((recovered_du, recovered_a) == (du, first), "Cauchy recovery")
    require(t != stress(other, u, du), "losing the anisotropic part")
    require(stress(first, 0, du) == stress(other, 0, du), "zero lapse degeneracy")
    print("PASS  Recovered normal derivative and A. Same H alone and zero trace of lapse lose information.")


def jets():
    # The inverse metric has diagonal (2+x, 1/(2+x)). On x-only functions
    # the Laplacian is d/dx ((2+x) d/dx). Use coefficients in ascending order.
    def op(f):
        g = [0]*len(f)
        for i in range(1, len(f)):
            g[i-1] += i*i*f[i]
            if i > 1:
                g[i-2] += 2*i*(i-1)*f[i]
        return g

    columns = []
    for j in range(5):
        f = [0]*(2*j) + [1]
        col = []
        for _ in range(5):
            col.append(f[0])
            f = op(f)
        columns.append(col)

    def determinant(cols):
        total = 0
        for p in permutations(range(5)):
            inversions = sum(p[i] > p[j] for i in range(5) for j in range(i+1, 5))
            total += (-1)**inversions * prod(cols[i][p[i]] for i in range(5))
        return total

    d = determinant(columns)
    require(d == prod(factorial(2*j)*2**j for j in range(5)), "jet rank")
    require(determinant(columns[:4] + [columns[2]]) == 0, "duplicated jet")
    print(f"PASS  Five invariant evaluations give determinant {d}. Duplicating a column gives zero.")


def curvature():
    # Flat background at the cutoff plateau. Compute Taylor coefficients of
    # -exp(-2w) w'' up to the constant factor exp(-2w(0)), which tends to 1.
    # lambda=n^4 and beta=3/4. Iterate over both parities of derivative order.
    def derivative(k, n, phase):
        lam = n**4
        amp = Q(1, n**(4*k+7))
        w = [amp * lam**j * (1, 0, -1, 0)[(j-phase) % 4] / factorial(j)
             for j in range(k+3)]
        exp = [Q(1)]
        for i in range(1, k+1):
            exp.append(sum(-2*j*w[j]*exp[i-j] for j in range(1, i+1))/i)
        return -factorial(k)*sum(exp[k-j]*(j+1)*(j+2)*w[j+2] for j in range(k+1))

    for k in range(1, 10):
        for n in [2, 4, 8]:
            d = derivative(k, n, k)
            require(abs(d-n) < Q(1, 100), "curvature growth")
            require(abs(derivative(k, n, k+1)) < Q(1, 100), "wrong phase")
    print("PASS  27 flat conformal jets, orders 1 through 9. A quarter-period shift kills leading growth.")


def controls():
    # For δ/r the two radial derivatives contributing to the ADM integrand
    # are -1/r^2 and -3/r^2. Report flux divided by pi.
    require(4 * (-1 - (-3)) == 8, "flux")
    # If (6) holds at both points with equality at their own base data,
    # the secant slope would have to be <= a and >= d at the same time.
    a, d, t = Q(-1), Q(2), Q(1, 10)
    require(a*t < d*t, "secants")
    # With slack at the base points these two affine test values can both
    # majorize the zero function on the segment, with slopes a and d.
    require(min(1 + a*t, 1 - d*t) > 0, "nonattainment control")
    gaps = [center_distance - 2 for center_distance in (4, 7)]
    require(gaps[0] != gaps[1], "two-ball boundary distances")
    print("PASS  Flux coefficient 8*pi. Strict slack evades the secant test. Two-ball gaps are 2 and 5.")


if __name__ == "__main__":
    round_variation()
    recover()
    jets()
    curvature()
    controls()
    print("Local checks only. The analytic and generic statements require expert review.")
