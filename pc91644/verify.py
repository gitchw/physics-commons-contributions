"""Exact supporting checks for PC-91644. Run with python -B verify.py."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial


def require(ok, message):
    if not ok:
        raise ValueError(message)


def constants():
    x = F(22, 25)
    bound = sum(x**r / factorial(r) for r in (1, 3, 5, 7))
    bound += F(100, 99) * x**9 / factorial(9)
    require(x**2 / 110 < F(1, 100) and bound < 1, "sign series")
    m = 1 - F(1, 1500000)
    require(4000 / m**2 < 4001, "occupation coefficient")
    print("PASS  sign series and likelihood coefficient")
    rows = (
        ("general", 4001, F(13, 10**6), F(2, 10**6), F(87, 10**7), F(9, 4000000)),
        ("projective", 1, F(1, 20), F(0), F(33, 1000), F(1, 60)),
    )
    for label, L, t, s, r, g in rows:
        factor = F(25, 14)**2 * F(8, 3) * t**3
        margin1 = r**2 - factor * L
        margin2 = (1 - s/3) * (1 + t/3) - (1 + r/3) * (1 + g/3)
        require(margin1 > 0 and margin2 > 0 and min(s, r, g) >= 0, label)
        print(f"PASS  {label}   squared slack {margin1}   d=3 slack {margin2}")
        print(f"      guaranteed fraction {F(2, 3) * g}")
        if label == "general":
            require(F(2, 9) * g > F(44, 10**8), "qutrit comparison")
            require(g > F(1, 81920 * 3**6), "dimension comparison")
            require(factor * 250000 > r**2, "crude likelihood control")
        else:
            require(g > F(1, 588), "mixed comparison")
    print("REJECT  crude L=250000 in the general-row repair budget")


def disk_test():
    # Radius one by scaling. The bad increment in the witness is collinear.
    def value(r, slope):
        return r*r if r <= 1 else 1 + slope*(r - 1)

    for n in range(201):
        r = F(n, 100)
        require(value(r, 3) >= r*r, "disk majorization")
    u = F(99, 100)
    lower = (value(u+1, 2) + value(abs(u-1), 2)) / 2 - value(u, 2)
    require(lower < 1, "wrong-slope witness")
    print("PASS  disk majorant on 201 radii")
    print("REJECT  slope 2 at start 99/100 with a fair unit step")


def geometric_walk():
    # Prescribe a rational decaying root and solve for the geometric clock.
    for d in (3, 5, 100):
        for lam in (F(1, 2), F(9, 10), F(9999, 10000)):
            odds = (lam + 1/lam - 2) / (2*d)
            q = 1/(1 + odds)
            a = 1 - q
            p0 = a/(a + (1-lam)*q/d)
            require(p0**2 == a/(a + 2*q/d), "geometric walk")
            require(p0**2 <= 9*d*odds, "occupation")
            for k in range(1, 8):
                lhs = (a+q/d)*p0*lam**k
                rhs = q*p0*(lam**(k-1) + lam**(k+1))/(2*d)
                require(lhs == rhs, "geometric recurrence")
    print("PASS  exact lazy walk checks for nine parameter pairs")


def reverse_test():
    # Coordinate PVM, d=3, h=log(2). Exponential energies in bins of
    # width h have independent geometric indices. One update adds one
    # to a uniform coordinate. K is the incoming substochastic average.
    d, q = 3, F(1, 2)
    bins = list(product(range(6), repeat=d))

    def back(z, g):
        return sum((g(z[:k] + (m-1,) + z[k+1:]) for k, m in enumerate(z) if m), F(0))/d

    @lru_cache(None)
    def likelihood(z, i):
        return int(z[i] == 0) + back(z, lambda y: likelihood(y, i))

    def mass(z):
        return (1-q)**d * q**sum(z)

    def weight(z):
        # Coefficient of h in E[W | z] = 1 + h (sum(z)/d - 1).
        return F(sum(z), d) - 1

    origin = (0,)*d
    plain, weighted = F(0), F(0)
    for z in bins:
        require(sum(likelihood(z, i) for i in range(d)) == d, "mixture")
        for i in range(d):
            H = likelihood(z, i)
            S = int(z[i] == 0)
            upper = 2*S*H - S + back(z, lambda y: likelihood(y, i)**2)
            require(H**2 <= upper, "reverse Jensen")
        # K applied to a point mass at the origin has support in this box.
        incoming = mass(z) * back(z, lambda y: int(y == origin))
        plain += incoming
        weighted += incoming * weight(z)
    require(plain == q*mass(origin), "mass shift")
    require(weighted == plain*(weight(origin) + F(1, d)), "length shift")
    require(weighted != plain*weight(origin), "missing shift witness")
    print(f"PASS  reverse recurrence on {len(bins)} bins and weighted adjoint")
    print("REJECT  dropping the squared-length increment")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def frame_test():
    # A tetrahedral frame with a split outcome, then a nonsymmetric
    # mixture of it and a basis. Directions need not be normalized.
    d, tiny = 3, F(1, 10**16)
    rays = [(1, s, t) for s, t in product((-1, 1), repeat=2)]
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    split = [tiny, F(1, 4)-tiny, F(1, 4), F(1, 4), F(1, 4)]
    rays = rays[:1] + rays
    frames = [(rays, split), (rays+basis, [p*F(3, 5) for p in split]+[F(2, 15)]*3)]
    states = [x for x in product(range(-2, 3), repeat=d) if any(x)]
    count = 0
    for directions, b in frames:
        for r, s in product(range(d), repeat=2):
            term = sum(p*F(u[r]*u[s], dot(u, u)) for u, p in zip(directions, b))
            require(term == F(int(r == s), d), "frame")
        for x in states:
            y = [F(d*dot(x, u)**2, dot(x, x)*dot(u, u)) for u in directions]
            require(dot(b, y) == 1, "Born normalization")
            for eps in (F(13, 3000000), F(1, 60), F(9, 10)):
                n = [max(eps-v, 0) for v in y]
                z = dot(b, n)
                e = [sum(b[k]*(n[j]*y[k]-n[k]*v) for k in range(len(b)))
                     for j, v in enumerate(y)]
                require(e == [t-z*v for t, v in zip(n, y)], "flow")
                p = [bj*((1+eps)*v-eps+t) for bj, v, t in zip(b, y, e)]
                require(min(p) >= 0 and sum(p) == 1, "corrected law")
                count += 1
    print(f"PASS  {count} exact flow tests including split and tiny effects")
    # Wrong rule: clipping at the negative part of Q while subtracting ZY.
    eps = F(1, 10)
    y = [F(0), F(1, 20), F(59, 20)]
    signed = [(1+eps)*v-eps for v in y]
    n = [max(-v, 0) for v in signed]
    wrong = [v+t-u*sum(n)/3 for v, t, u in zip(signed, n, y)]
    require(min(wrong) < 0 and sum(wrong) == 3, "wrong clipping witness")
    print("REJECT  replacing the flow source by the negative part of Q")


def pair_test():
    # Independent finite algebra check. Four hidden atoms cycle Bob's
    # coordinates. The error is centered even though Alice is correlated.
    a = [F(1, 17), F(5, 17), F(11, 17)]
    b = [F(1, 4)]*4
    H = [[0, 1, F(12, 11)], [2, 0, F(15, 11)],
         [1, 2, F(6, 11)], [1, 1, 1]]
    require(all(dot(a, row) == 1 for row in H), "Alice atom")
    require(all(sum(col) == 4 for col in zip(*H)), "Alice marginal")
    y0 = [F(0), F(1, 7), F(6, 7), F(3)]
    eps = F(1, 5)
    direct = [[F(0)]*4 for _ in a]
    paired = [[F(0)]*4 for _ in a]
    for m, h in enumerate(H):
        y = y0[m:]+y0[:m]
        n = [max(eps-v, 0) for v in y]
        for i, j in product(range(3), range(4)):
            direct[i][j] += h[i]*(n[j]-dot(b, n)*y[j])/4
            paired[i][j] += sum(
                a[l]*b[k]*(h[i]-h[l])*(n[j]*y[k]-n[k]*y[j])
                for l, k in product(range(3), range(4)))/4
    require(direct == paired and any(any(row) for row in direct), "pair identity")
    require(all(dot(a, col) == 0 for col in zip(*paired)), "center Alice")
    require(all(dot(b, row) == 0 for row in paired), "center Bob")
    for i, j in product(range(3), range(4)):
        # Compare the signed target to a mix of corrected and repair laws.
        signed = sum(h[i]*((1+eps)*y0[(j+m) % 4]-eps) for m, h in enumerate(H))/4
        clipped = signed + direct[i][j]
        T = F(7, 5)
        repair = 1 - paired[i][j]/T
        require((clipped + T*repair)/(1+T) == 1 + (signed-1)/(1+T), "mix")
    require(any(x+y for row, row2 in zip(direct, paired) for x, y in zip(row, row2)),
            "reversed repair sign witness")
    print("PASS  centered cross-error identity and cancellation")
    print("REJECT  adding the pair correlation with the opposite sign")


def complex_update():
    # This separate diagnostic uses floating point, unlike the tests above.
    import cmath
    import random
    from math import sqrt

    rng = random.Random(91644)
    runs = 0
    err = 0
    for d in (3, 4, 9):
        rays = [[float(i == k) for k in range(d)] for i in range(d)]
        rays += [[cmath.exp(2j*cmath.pi*k*i/d)/sqrt(d) for k in range(d)]
                 for i in range(d)]
        weights = [0.63/d]*d + [0.37/d]*d
        weights[0] -= 1e-14
        weights.append(1e-14)
        rays.append(rays[0])
        for h in (4e-6/d, 0.7):
            for _ in range(12):
                z = [rng.gauss(0, 1)+1j*rng.gauss(0, 1) for _ in range(d)]
                old = sum(abs(x)**2 for x in z)
                cov = [[0j]*d for _ in range(d)]
                for w, ray in zip(weights, rays):
                    p = sum(x.conjugate()*v for x, v in zip(ray, z))
                    for sign in (-1, 1):
                        y = [v+sign*1j*sqrt(h)*x*p/abs(p) for v, x in zip(z, ray)]
                        err = max(err, abs(sum(abs(x)**2 for x in y)-old-h))
                        for k, l in product(range(d), repeat=2):
                            change = y[k]*y[l].conjugate() - z[k]*z[l].conjugate()
                            cov[k][l] += w/2 * change
                err = max(err, max(abs(cov[k][l]-int(k == l)*h/d)
                                   for k, l in product(range(d), repeat=2)))
                runs += 1
    require(err < 1e-12, "complex update")
    print(f"PASS  floating-point complex updates in {runs} cases, tolerance 1e-12")


if __name__ == "__main__":
    constants()
    disk_test()
    geometric_walk()
    reverse_test()
    frame_test()
    pair_test()
    complex_update()
    print("PASS  supporting checks only. The general argument is in proof.md.")
