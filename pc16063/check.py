"""Exact finite algebra checks for proof.md. No PDE simulation or external packages."""

from collections import defaultdict
from fractions import Fraction as F
from math import factorial

MODES = ((1, 0), (0, 1), (-1, 0), (0, -1), (1, 1))
# A letter +/-i denotes z_i or its complex conjugate, with i one-based.
# Only two radii occur. This spectrum has no unbalanced phase zeros through degree 5.
OMEGA = (F(1),) * 4 + (F(7, 5),)
DEG = 5


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def add(*parts):
    out = defaultdict(F)
    for part in parts:
        for key, value in part.items():
            out[key] += value
    return {k: v for k, v in out.items() if v}


def scale(p, c):
    return {k: v * c for k, v in p.items() if v * c}


def pair(*letters):
    return add({tuple(sorted(letters)): F(1)},
               {tuple(sorted(-i for i in letters)): F(1)})


def action(weights):
    return {(-i, i): F(w) for i, w in enumerate(weights, 1)}


def phase(key):
    return sum((1 if i > 0 else -1) * OMEGA[abs(i) - 1] for i in key)


def momentum(key):
    return tuple(sum((1 if i > 0 else -1) * MODES[abs(i) - 1][a]
                     for i in key) for a in range(2))


def contraction(f, g):
    """i times the Poisson bracket, so also {f, i*g}."""
    out = defaultdict(F)
    for a, ca in f.items():
        for b, cb in g.items():
            if len(a) + len(b) - 2 > DEG:
                continue
            for j, x in enumerate(a):
                for k, y in enumerate(b):
                    if x == -y:
                        rem = a[:j] + a[j+1:] + b[:k] + b[k+1:]
                        out[tuple(sorted(rem))] += (1 if x > 0 else -1) * ca * cb
    return {k: v for k, v in out.items() if v}


def lie(f, generator_over_i, sign):
    out = term = f
    for power in range(1, DEG - 1):
        term = contraction(term, generator_over_i)
        out = add(out, scale(term, F(sign**power, factorial(power))))
    return out


def pullback(q, generators):
    for gen in reversed(generators):
        q = lie(q, gen, -1)
    return q


def check_brackets():
    # This is a test polynomial with translation symmetry, not the fluid Hamiltonian.
    h2 = action(OMEGA)
    h3 = add(pair(1, -4, -5), pair(2, -3, -5), pair(1, 2, -5))
    h4 = pair(1, 3, 2, 4)
    h5 = pair(1, 2, -5, 1, -1)
    h = add(h2, h3, h4, h5)
    require(all(momentum(key) == (0, 0) for key in h), "input momentum")
    normal = h
    generators = []
    for deg in range(3, DEG + 1):
        gen = {k: v / phase(k) for k, v in normal.items()
               if len(k) == deg and phase(k)}
        generators.append(gen)
        normal = lie(normal, gen, 1)
        require(all(not phase(k) for k in normal if len(k) <= deg), "phase")
        require(all(momentum(k) == (0, 0) for k in normal), "output momentum")
    exchange = tuple(sorted((1, 3, -2, -4)))
    require(normal.get(exchange), "missing angular exchange")
    expected4 = add(h4, scale(contraction(h3, generators[0]), F(1, 2)))
    expected4 = {k: v for k, v in expected4.items() if not phase(k)}
    require({k: v for k, v in normal.items() if len(k) == 4} == expected4,
            "quartic coefficient")
    q = action((2, 2, 2, 2, 11))
    require(not contraction(q, normal), "shell commutation")
    require(not contraction(pullback(q, generators), h), "pullback identity")
    print("PASS  degree-5 pullback and quartic half factor")
    print("PASS  nonzero resonant angular exchange with shell commutation")
    require(contraction(q, h), "negative control missed omitted correction")
    bad_sign = lie(h, generators[0], -1)
    require(any(len(k) == 3 for k in bad_sign), "negative control missed wrong sign")
    anisotropic = action((3, 2, 2, 2, 11))
    require(contraction(anisotropic, normal), "negative control missed nonradial weight")
    print("PASS  negative controls detect omitted correction, sign reversal and nonradial weight")


def check_exponents():
    def allowance(m):
        a = 4 * (m - 1)
        b = a + (m - 1) * (2 * m + a + 4)
        require(2*m + a + 2 - F(b-a, m-1) == -2, "sublevel exponent")
        return b, m-2, F((m-2)**2 * (b+2), 2) + 3

    b4, c4, k4 = allowance(4)
    b5, c5, k5 = allowance(5)
    require((b4, b5, c4 + c5, k4 + k5) == (84, 136, 5, 799), "derivative loss")
    d = F(1, 12)
    require(3*(1-d) == F(11, 4) and 5*(1-d) - 2 == F(31, 12), "time exponents")
    require(5*(1-F(1, 5))-2 == 2, "borderline control")
    print("PASS  divisor exponents 84, 136 and sufficient shift 5v+799")
    print("PASS  endpoint exponents 11/4, 31/12 and failure of strict gain at d=1/5")
    # At g=2, kappa=1, test the collinear waves e, e, 2e after squaring.
    def squared(r, g):
        return r*(g+r*r)

    require(squared(2, 2) == 4*squared(1, 2), "excluded three-wave resonance")
    require(squared(2, 3) != 4*squared(1, 3), "nonresonant comparison for same triad")
    print("PASS  collinear triad is resonant at g/kappa=2 and detuned at 3")


if __name__ == "__main__":
    check_brackets()
    check_exponents()
