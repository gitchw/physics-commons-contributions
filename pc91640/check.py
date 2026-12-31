"""Reproducible stress tests for the common-copy theorem. No network or file I/O."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

from math import cosh, sinh, sqrt
import numpy as np

rng = np.random.Generator(np.random.PCG64(91640))
powers = (1.01, 1.1, 1.25, 1.5, 1.75, 1.9, 1.99)
norm = np.linalg.norm
tensor = np.kron
inner = np.vdot


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def unit(x):
    return x / norm(x)


def noise(shape):
    return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)


def f(x, p):
    return float(np.sum(np.linalg.svd(x, compute_uv=False) ** p))


def j(x, p):
    u, s, vh = np.linalg.svd(x, full_matrices=False)
    return (u * (s ** (p - 1))) @ vh


def coeff(s, t, p):
    if s == t == 0:
        return 0., 0., 0., 0.
    m = ((p - 1) * s ** (p - 2) if s == t else
         (s ** (p - 1) - t ** (p - 1)) / (s - t))
    a = (s ** (p - 1) + t ** (p - 1)) / (s + t)
    return m, a, (a + m) / 2, (a - m) / 2


def comparison(p):
    # Compute gaps from divided differences and independently from hyperbolic functions.
    beta = p - 1

    def m(x):
        return sinh(beta * x) / sinh(x) if x else beta

    def a(x):
        return cosh(beta * x) / cosh(x)

    for _ in range(96):
        x, y = rng.uniform(-2, 2, 2)
        s, u, t, v = np.exp([x, -x, y, -y])
        _, _, g1, e1 = coeff(s, u, p)
        _, _, g2, e2 = coeff(t, v, p)
        mm, aa, _, _ = coeff(s*t, u*v, p)
        gaps = (mm - g1*g2 + e1*e2, aa - g1*g2 - e1*e2)
        first = (sinh(x-y)**2 * (m(x-y)-m(x+y)) / (sinh(2*x)*sinh(2*y)))
        second = (cosh(x-y) * (a(x)*a(y)-m(x)*m(y)) / (2*cosh(x+y)))
        require(np.allclose(gaps, [first, second], atol=2e-10, rtol=1e-9),
                "gap formulas")
        require(gaps[0] > -2e-10 and gaps[1] > 0, "gap signs")
    for u, v in [(0., 0.), (0., 1.), (0., 0.6), (0.4, 0.)]:
        gap = coeff(0.24, 0, p)[0] - coeff(0.4, u, p)[2]*coeff(0.6, v, p)[2]
        require(abs(gap) < 1e-12 if u == v == 0 else gap > 1e-6,
                "single-zero equality case")


def e(row, col):
    ans = np.zeros((4, 3), complex)
    ans[row-1, col-1] = 1
    return ans


x1 = unit(e(1, 1) + e(2, 2))
a1 = unit(e(3, 1) + e(4, 2))
y = unit(e(4, 1) + e(1, 3))
x2 = 0.8*e(1, 1) + 0.6*e(2, 2)
a2 = 0.8*e(3, 1) + 0.6*e(4, 2)
b = unit(e(1, 3) + e(4, 3))
c = e(3, 2)
left = [x1, a1, y]
right = [x2, a2, b, c]
base = tensor(x1, x2)


def mixture(weights, basis):
    return sum(x*t for x, t in zip(weights, basis))


def gram(x):
    return x.conj().T @ x


def frames():
    # Three orthonormal bases, oriented so each tests a nonzero first coefficient.
    z = (1 + 1j) / sqrt(2)
    u = np.array([[0.8, 0.6*z], [-0.6*z.conjugate(), 0.8]])
    return [u @ v for v in [np.eye(2),
                             np.array([[1, 1], [1, -1]])/sqrt(2),
                             np.array([[1, 1], [1j, -1j]])/sqrt(2)]]


frame = np.concatenate(frames(), axis=1).T
require(min(abs(frame[:, 0])) > 0.1, "nonzero frame coefficients")
require(norm(frame.conj().T @ frame / 3 - np.eye(2)) < 1e-14, "frame normalization")
projectors = np.stack([np.outer(h, h.conj()).ravel() for h in frame])
require(np.linalg.matrix_rank(projectors) == 4, "projectors must span")
for x, a, h in [(x1, a1, y), (x2, a2, b)]:
    require(norm(gram(x)-gram(a)) < 1e-14 and norm(x.conj().T @ a) == 0,
            "left copy")
    require(np.linalg.matrix_rank(x) == 2 and
            np.linalg.matrix_rank(x + 0.01j*h) == 3, "variable support")
    pairs = np.stack([(v.conj().T @ h).ravel() for v in (x, a)])
    require(np.linalg.matrix_rank(pairs) == 2, "independent overlaps")
require(norm(c.conj().T @ b) == 0 and norm(a2.conj().T @ c) > 0, "fourth direction")


def varying_support(p):
    from itertools import combinations
    q1, q2 = f(x1, p), f(x2, p)
    alpha = p/2
    for _ in range(48):
        z, t = noise(2)*0.03
        m = sqrt(2)*(x1 + z*a1 + t*y)
        total = sum(abs(np.linalg.det(m[list(rows)]))**2
                    for rows in combinations(range(4), 3))
        exact = abs(t*z)**2 + abs(t)**4 + abs(t*z*z)**2
        require(abs(total-exact) < 1e-13, "Gram determinant")
        require(f(unit(m), p) >= q1-2e-13, "factor increment")

    mixed = tensor(a1, c)
    predicted = alpha*q1*(0.6**(p-2)-q2)
    t = 0.001
    ratio = (f(unit(base + t*mixed), p) - q1*q2) / t**2
    require(predicted > 0 and abs(ratio-predicted) < 3e-6, "sharp coefficient")

    # Kernel of the product null block on the six-dimensional complement.
    rows = np.flatnonzero(norm(base, axis=1) == 0)
    cols = np.flatnonzero(norm(base, axis=0) == 0)
    maps = [tensor(l, r)[np.ix_(rows, cols)].ravel()
            for l in left for r in (b, c)]
    require(np.linalg.matrix_rank(np.stack(maps)) == 4 and
            norm(maps[1]) + norm(maps[3]) == 0, "kernel dimension")

    for _ in range(48):
        coeffs = noise((3, 2))*0.015
        coeffs[0, 0] += 1
        coeffs = unit(coeffs)
        us = [mixture(w, left) for w in coeffs.T]
        g = sum(gram(u) for u in us)
        z0 = tensor(us[0], x2) + tensor(us[1], a2)
        require(norm(gram(z0) - tensor(g, gram(x2))) < 1e-13, "product Gram")
        increment = f(z0, p)/q2 - q1
        frame_loss = 0.
        for h in frame:
            vh = mixture(h, us)
            gh = gram(unit(vh))
            frame_loss += norm(vh)**2/3 * (
                f(unit(vh), p)-q1 + alpha*(1-alpha)/2*norm(gh-g)**2)
        require(increment >= frame_loss - 1e-12 and frame_loss >= -1e-12,
                "quantitative concavity")
        w = unit(mixture(noise(6), [tensor(l, r) for l in left for r in (b, c)]))
        # All columns with second index three in z0 are exactly zero. Compute J
        # on the other columns to avoid taking tiny powers of SVD roundoff.
        keep = np.arange(9) % 3 != 2
        require(abs(inner(j(z0[:, keep], p), w[:, keep])) < 1e-11,
                "vanishing first variation")
        perturbed = unit(z0 + 0.003*w)
        require(f(perturbed, p) >= f(z0, p)-1e-12, "transverse increase")

    atoms = [tensor(l, r) for l in left for r in right]
    for _ in range(192):
        direction = unit(mixture(noise(len(atoms)-1), atoms[1:]))
        h = direction * 10**rng.uniform(-4, -1.4)
        require(f(unit(base+h), p) >= q1*q2 - 3e-12, "complex joint probe")


def moving_limit(power):
    # Independent of the SVD library. Evaluate two rank-changing paths by roots.
    from decimal import Decimal as D, localcontext
    with localcontext() as ctx:
        ctx.prec = 110
        p = D(str(power))
        for beta in (D("0.5"), D("2")):
            diagonal = []
            for t in (D("1e-8"), D("1e-20")):
                u = t**beta
                # Base diag(1,u) and real perturbation t E12.
                tr = 1 + u*u + t*t
                hi = (tr + (tr*tr - 4*u*u).sqrt()) / 2
                lo = u*u/hi
                ratio = (hi**(p/2) + lo**(p/2) - 1 - u**p) / t**2
                # For the same base, t E22 points into the limiting null block.
                diagonal.append(((u+t)**p - u**p - t*p*u**(p-1)) / t**2)
            require(abs(ratio-p/2) < D("1e-9"), "moving support-kernel limit")
            require(diagonal[1] > diagonal[0] > 0, "moving null-null growth")
        # Coefficient of t^(2p) in the first factor along z=0, with finite-t error.
        # Relative correction scales as t^(4-2p), which decays slowly near p=2.
        ctx.prec = 930 if p > D("1.9") else 110
        exponents = [20, 100, 200] if p > D("1.9") else [20]
        for exponent in exponents:
            t = D(10)**(-exponent)
            a = ((1+4*t*t).sqrt()+1)/2
            delta = (1+a**p+(t*t/a)**p)/(2*(1+t*t))**(p/2) - 2**(1-p/2)
            error = abs(delta/t**(2*p) - 2**(-p/2))
            if len(exponents) > 1:
                print(f"p={p}  t=1e-{exponent}  coefficient error {error:.9f}")
        require(error < D("0.004"),
                "small singular value coefficient")


def negative_controls(p):
    # A strictly positive penalty on the full mixed space would be false.
    eq = unit(base + 0.07j*tensor(a1, a2))
    require(abs(f(eq, p)-f(base, p)) < 3e-13, "entangled equality")
    # Merely lying inside the copy subspace on the second side is insufficient
    # for equality. A slice can change its normalized Gram matrix.
    other = unit(base + 0.08*tensor(y, a2))
    require(f(other, p) > f(base, p)+1e-8, "strict interior increase")
    # Stationarity cannot replace the local-minimum assumption.
    bad = unit(e(1, 1)-e(2, 2))
    require(abs(inner(j(x1, p), bad)) < 1e-13 and
            f(unit(x1+0.04*bad), p) < f(x1, p), "stationary descent")


for power in powers:
    comparison(power)
    moving_limit(power)
    varying_support(power)
    negative_controls(power)
    print(f"p={power:.2f}  gaps, limits, variable supports, equality and controls  PASS")
print("1344 dense complex joint probes, 336 transverse and conditional tests.")
print("Controls detected entangled equality, strict increase within the copy span and stationary descent.")
print("Numerical diagnostics only. See proof.md for the theorem and remaining case.")
