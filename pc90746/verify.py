"""Exact checks for selected identities in proof.md. No PDE solver is used."""
from fractions import Fraction as Q


def check(condition, message):
    if not condition:
        raise ValueError(message)


def reject(label, predicate):
    check(not predicate, "negative control accepted " + label)
    print("REJECT", label)


def wave_exponents():
    # Work with exponents of nu, factoring out delta_n.
    s, step, theta = Q(15, 8), Q(1, 3), Q(3, 5)
    h1 = -Q(1, 2)
    hs = h1 - (1 + step) * (s - 1) / 2
    linf = theta * hs
    kernel = step - (1 + step) * s / 2
    x, z = Q(81, 80), Q(41, 80)

    def embeds(i, j):
        return i > 1 and j > Q(1, 2) and i + max(0, j - (1 - theta)) <= theta * s

    check(embeds(x, z) and s < 2 and s - 1 > Q(3, 4), "embedding")
    check((hs, linf, kernel) == (-Q(13, 12), -Q(13, 20), -Q(11, 12)), "restart")
    forcing = (0, 1 + hs, 1 + h1 + linf)
    margins = tuple(kernel + e - hs for e in forcing)
    check(margins == (Q(1, 6), Q(1, 12), Q(1, 60)), "absorption")
    print("PASS wave Hs, sup, integrated kernel", hs, linf, kernel)
    print("PASS normalized margins", *margins)
    reject("axial endpoint embedding", embeds(x, Q(1, 2)))
    reject("isotropic sup estimate closes the same restart",
           kernel + 1 + h1 + hs - hs >= 0)
    reject("replace axial derivative control by full H1 cost", kernel + h1 - hs >= 0)
    return linf, h1


def slow_scales(linf, grad):
    # delta_n = nu q. F in L2_t carries two delta_n and nu^(-1/2).
    # If h(s) = F(s/nu)/nu^k, ds = nu dt.
    def scale(k, jacobian):
        l2 = 2 - Q(1, 2) - k + jacobian / 2
        l1 = l2 + Q(1, 4)
        sup = 2 + linf + grad - k
        return l1, l2, sup

    h = scale(2, Q(1))
    b = scale(1, Q(1))
    check(h == (Q(1, 4), 0, -Q(23, 20)), "horizontal")
    check(b == (Q(5, 4), 1, -Q(3, 20)), "axial")
    p = 5
    stokes = 1 + Q(2, p) * h[1] + (1 - Q(2, p)) * h[2]
    heat = (b[0] + b[2]) / 2
    check((stokes, heat) == (Q(31, 100), Q(11, 20)), "smoothing")
    check(Q(3, 4) * Q(p, p-1) < 1 and min(stokes, heat) >= h[0] > 0, "kernel")
    print("PASS horizontal L1, L2, sup", *h)
    print("PASS axial L1, L2, sup", *b)
    print("PASS horizontal and axial smoothing powers", stokes, heat)
    reject("missing ds Jacobian still gives small transverse L1", scale(2, Q(0))[0] > 0)
    reject("endpoint L4 time for the Stokes kernel", Q(3, 4) * Q(4, 3) < 1)


# Bivariate polynomials are maps from monomial exponents to coefficients.
def add(*terms):
    out = {}
    for poly in terms:
        for key, c in poly.items():
            out[key] = out.get(key, 0) + c
    return {key: c for key, c in out.items() if c}


def mul(*terms):
    out = {(0, 0): 1}
    for poly in terms:
        out = add(*({(i+k, j+l): a*b} for (i, j), a in out.items()
                    for (k, l), b in poly.items()))
    return out


def diff(poly, axis):
    return {(i-int(axis == 0), j-int(axis == 1)): c * (i, j)[axis]
            for (i, j), c in poly.items() if (i, j)[axis]}


def value(poly, x, y):
    return sum(c * x**i * y**j for (i, j), c in poly.items())


def disk_example():
    x, y, one, neg = ({(1, 0): 1}, {(0, 1): 1}, {(0, 0): 1}, {(0, 0): -1})
    radius2 = add(mul(x, x), mul(y, y))
    W = add(one, mul(neg, radius2))
    phi = mul(W, W)
    psi = mul(y, phi)
    f = diff(psi, 1), mul(neg, diff(psi, 0))
    div = add(diff(f[0], 0), diff(f[1], 1))
    dot = add(mul(x, f[0]), mul(y, f[1]))
    check(not div and dot == mul(x, phi), "roll")
    check(f == (mul(W, add(W, mul({(0, 0): -4}, y, y))),
                mul({(0, 0): 4}, W, x, y)), "wall factor")
    lap = add(diff(diff(phi, 0), 0), diff(diff(phi, 1), 1))
    check(lap == add({(0, 0): -8}, mul({(0, 0): 16}, radius2)), "wall Laplacian")
    print("PASS polynomial roll div=0, no-slip factor, nonzero lift-up, Laplacian")
    bad = mul(y, W)
    reject("single wall factor stream function gives no slip",
           value(diff(bad, 1), 0, 1) == 0)

    # (cos Nz + cos (N+1)z)^2 has coefficient 1 at cos z for N >= 2.
    # Check a non-gradient component so pressure cannot cancel this example.
    def transport(poly):
        return add(*(mul(f[i], diff(poly, i)) for i in (0, 1)))

    curl = add(diff(transport(f[1]), 0), mul(neg, diff(transport(f[0]), 1)))
    point = value(curl, Q(1, 4), Q(1, 4))
    n = 41
    modes = (n, -n, n+1, -n-1)
    beat = sum(Q(1, 4) for i in modes for j in modes if abs(i+j) == 1)
    check(beat == 1 and point == Q(35, 64), "beat example")
    print("PASS coefficient of fundamental cosine in transverse curl at (1/4,1/4)", point)
    reject("high-pass data alone preserve an axial gap", beat * point == 0)


def budget():
    # Exact Pythagorean parametrizations, including both endpoint allocations.
    count = 0
    for j in range(11):
        p = Q(j, 10)
        r = Q(1, 8)
        mean = r * (1-p*p) / (1+p*p)
        wave = r * 2*p / (1+p*p)
        check(mean**2 + wave**2 == r**2, "orthogonality")
        check(r - mean >= wave**2 / (2*r), "budget loss")
        for nu in [Q(1, 4), Q(1, 16), Q(1, 256)]:
            kappa = Q(1, 3)
            excess = nu * wave - kappa * wave**2 / (4*r)
            check(excess <= r * nu**2 / kappa, "quadratic optimization")
            count += 1
    print("PASS budget and square-completion cases", count)
    reject("size r in both orthogonal sectors is in the ball", 2*r*r <= r*r)


if __name__ == "__main__":
    slow_scales(*wave_exponents())
    disk_example()
    budget()
    print("PASS selected analytic identities only. No official checker or PDE certification.")
