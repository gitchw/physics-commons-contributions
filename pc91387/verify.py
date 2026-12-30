"""Deterministic cross-checks for proof.md. No external inputs or network."""
import os
from itertools import combinations
from math import comb, sqrt

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import sympy as sp


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def exact():
    u, a, d, r, e, n, x = sp.symbols("u a d r e n x")
    w = (1+u)*r + u*(1+u)*a - u*e
    raw = r + u*(2-u)*d - u**2*a - (1-u)/(1+u)*w
    transfer = (1-u)*e + (1+u)*r + (1+u)*(2-u)*d - (1+u)*a
    coef = 1 + (1+u)*(2-u)/(2*(n-1))
    poly = coef*x**2 + (1-u)*x - u
    plug = transfer.subs({e: (1+x)**2*a, r: x**2*a, d: x**2*a/(n-1)})
    h, b, g, j = sp.symbols("h b g j")
    rr = h**2*(1-b) - g*(1-h**2)
    vv = 1 + rr/h**2 + 2*j/h
    deficit = (1+h)**2 - (1+rr-2*j)
    for identity in (
        (1+u)*raw-u*transfer, plug-2*a*poly,
        coef-n/(n-1)-u*(1-u)/(2*(n-1)),
        deficit-((1+h)*h*b+(1+h)*(1-h**2)*g/h+h*vv),
        x**4+3-4*x-(x-1)**2*(x**2+2*x+3),
    ):
        check(sp.cancel(identity) == 0, "algebra")
    for test in (
        (1/sp.sqrt(96)+sp.Rational(1, 4))**2 < sp.Rational(1, 6),
        (sp.sqrt(2)+1/sp.sqrt(48))**2 < sp.Rational(5, 2),
        sp.Rational(81, 128) < sp.Rational(2, 3),
        4/sp.sqrt(32) < sp.Rational(3, 4),
        sp.Rational(7, 32) > sp.Rational(1, 6),
    ):
        check(bool(test), "scalar margins")
    print("PASS  exact symbolic identities and scalar margins")


def adj(a):
    return a.conj().T


def power(a, exponent):
    val, vec = np.linalg.eigh((a+adj(a))/2)
    tol = 1e-12*max(1., max(abs(val)))
    check(min(val) >= -tol, "positivity")
    use = val > tol
    return (vec[:, use] * val[use]**exponent) @ adj(vec[:, use])


def norm2(a):
    return np.vdot(a, a).real


def trace(a):
    return np.trace(a).real


def same(x, y, name):
    check(np.allclose(x, y, atol=2e-8, rtol=2e-8), name)


def le(x, y, name):
    check(x <= y+2e-8*(1+abs(y)), name)


def physical_error(states, subset):
    total = sum(states[i] for i in subset)
    inv = power(total, -0.5)
    return sum(trace(states[i])-trace(states[i] @ inv @ states[i] @ inv)
               for i in subset)


def energy(g, labels, subset):
    keep = np.isin(labels, subset)
    local = labels[keep]
    square_root = power(g[np.ix_(keep, keep)], 0.5)
    return norm2(square_root[local[:, None] != local[None, :]])


def bound(n, k):
    if k == 2:
        prev = (1+sqrt(1-1/n))**2
        return prev-1/(64*n*n), prev
    u = sqrt((n-k)/(n-2))

    def squared(c):
        z = 2*u/(1-u+sqrt((1-u)**2+4*c*u))
        return (1+z)**2

    return squared(1+(1+u)*(2-u)/(2*(n-1))), squared(n/(n-1))


def audit_transfer(g, labels, n, k, bk):
    mask = labels[:, None] == labels[None, :]
    diag = lambda a: a*mask
    off = lambda a: a*(~mask)
    h = power(diag(g), 0.5)
    f = power(g, 0.5)
    val, vec = np.linalg.eigh(h)
    check(min(val) > 1e-10, "label supports")

    def inverse(a):
        return vec @ ((2*adj(vec) @ a @ vec)/(val[:, None]+val[None, :])) @ adj(vec)

    t = (k-2)/(n-2)
    z = (power(diag(g)+t*off(g), 0.5)-h)/t if t else inverse(off(g))/2
    y = h+z-f
    m = diag(y)
    a = norm2(off(z))
    le(a, bk, "compression")
    same((f+y) @ (f+y), g+(1-t)*(z @ z), "eq. 7")
    if a < 1e-14:
        return
    if k > 2:
        u = sqrt(1-t)
        l = -diag(z)
        weight = inverse(l)
        w = y+u*z
        costs = (1+u)*trace(weight @ y @ y)+trace((np.eye(len(g))-weight) @ w @ w)
        same(norm2(m)+norm2(off(w)), costs+u*u*(1+u)/(1-u)*norm2(l), "eq. 8")
        le(u*norm2(m)-u**3/(1-u)*norm2(l)+u/(1+u)*norm2(off(w)), costs, "eq. 9")
        le((1-u)*norm2(off(f))+(1+u)*norm2(off(y))+(1+u)*(2-u)*norm2(m),
           (1+u)*a, "eq. 10")
        return
    weight, big = inverse(m), inverse(f)
    diff = h-f
    same(trace(weight @ diff @ diff), 2*norm2(m), "eq. 11a")
    b = trace(big @ diff @ diff)
    same(b, a-norm2(y), "eq. 11b")
    hh = sqrt(1-1/n)
    gap = n*norm2(m)-norm2(y)
    v = norm2(z+off(y)/hh)
    same((1+hh)**2*a-norm2(off(f)), (1+hh)*hh*b+(1+hh)*gap/(n*hh)+hh*v, "eq. 12")
    le(abs(trace(weight @ (y @ y-n*m @ m))), sqrt(max(0., n*norm2(m)*gap)), "eq. 16")
    p, mass = trace(big @ y @ y), trace(big @ m @ m)
    le(abs(np.trace(big @ y @ m)-p/n), sqrt(max(0., gap))*max(0., p*mass)**0.25, "eq. 18")
    le(norm2(off(f)), bound(n, 2)[0]*a, "pair transfer")


def audit(name, rows, theta=None, sharp=False):
    n = len(rows)
    v = np.vstack(rows)
    v = v/sqrt(norm2(v))
    labels = np.repeat(np.arange(n), [len(row) for row in rows])
    g = v @ adj(v)
    states = [adj(v[labels == i]) @ v[labels == i] for i in range(n)]
    same(sum(map(trace, states)), 1., "total mass")
    all_labels = tuple(range(n))
    e = physical_error(states, all_labels)
    same(e, energy(g, labels, all_labels), "global PGM")
    if "mixed" in name:
        check(max(norm2(a @ b-b @ a) for a, b in combinations(states, 2)) > 1e-10,
              "noncommuting fixture")
        check(np.ptp(list(map(trace, states))) > 1e-5, "unequal masses")
    for k in range(2, n):
        total = 0.
        for subset in combinations(all_labels, k):
            err = physical_error(states, subset)
            same(err, energy(g, labels, subset), "list PGM")
            total += err
        bk = total/comb(n-2, k-2)
        audit_transfer(g, labels, n, k, bk)
        new, old = bound(n, k)
        check((1+sqrt(1-k/n))**2 < new < old, "envelopes")
        le(e, new*bk, "Theorem 2")
        if theta is not None:
            coeff = ((1+sqrt(1-theta*k/n))/(1+sqrt(1-theta)))**2
            le(e, coeff*bk, "Theorem 1")
            if sharp:
                same(e, coeff*bk, "equality")
    print("PASS ", name, "N =", n, "all proper list sizes")


def controls():
    n = 4
    g = (np.eye(n)-np.ones((n, n))/n)/(n-1)
    f = power(g, 0.5)
    subset = (0, 1, 2)
    true_error = energy(g, np.arange(n), subset)
    wrong = f[:3, :3].copy()
    np.fill_diagonal(wrong, 0.)
    check(abs(norm2(wrong)-true_error) > 1e-3, "root before restriction undetected")
    check(abs(true_error*n/3-true_error) > 1e-3, "renormalization undetected")
    pair = [np.array([[.75]]), np.array([[.25]])]
    check(abs(physical_error(pair, (0, 1))-.25) > .1, "optimal pair substitution undetected")
    e = energy(g, np.arange(n), range(n))
    check(e > ((1+sqrt(1-3/n))**2-.01)*2*true_error, "smaller coefficient undetected")
    print("PASS  negative controls: root order, mass, optimal pair swap, reduced sharp bound")


def run():
    exact()
    for n in (3, 5):
        for theta in (1., .75):
            g = np.eye(n)-theta*np.ones((n, n))/n
            audit("equality theta="+str(theta), np.split(power(g, .5), n), theta, True)
    eye = np.eye(2)
    x, z = np.array([[0., 1.], [1., 0.]]), np.diag([1., -1.])
    qubit = [(eye+x/2)/8, (eye+z/2)/8, (2*eye-(x+z)/2)/8]
    same(sum(qubit), eye/2, "qubit total")
    audit("mixed qubit", [power(a, .5) for a in qubit], 1.)
    rng = np.random.default_rng(91387)

    def complex_array(shape):
        return rng.standard_normal(shape)+1j*rng.standard_normal(shape)

    v, _ = np.linalg.qr(complex_array((8, 5)))
    audit("mixed flat spectrum", np.split(v, 4), 1.)
    audit("mixed two positive eigenvalues", np.split(power(np.eye(8)-.8*v @ adj(v), .5), 4), .8)
    audit("mixed unequal ranks", [complex_array((j, 5)) for j in (1, 2, 3, 2, 1)])
    audit("orthogonal zero error", np.split(np.eye(4), 4))
    for n, k in ((3, 2), (6, 3), (8, 7), (1000, 2), (1000, 999)):
        new, old = bound(n, k)
        target = (1+sqrt(1-k/n))**2
        check(target < new < old, "edge comparisons")
        print(f"N={n} k={k}  simplex={target:.12f}  new={new:.12f}  prior={old:.12f}")
    controls()
    print("PASS  supplementary checks only. The proofs are analytical.")


if __name__ == "__main__":
    run()
