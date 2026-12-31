"""Finite checks for PC-15238. Uses only the Python standard library."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, exp, factorial, fsum, pi, prod, sqrt


def require(condition, name):
    if not condition:
        raise AssertionError(name)


def gaussian(k):
    return 0 if k % 2 else prod(range(1, k, 2))


def mixture(k, b_moment):
    # Even k, expansion before scaling.
    return F(sum(comb(k, j) * b_moment(j) * gaussian(k - j)
                 for j in range(k + 1)), 2 ** (k // 2))


def atom(k):
    return 1 if k == 0 else (0 if k % 2 else 3 ** (k // 2 - 1))


def moment_checks():
    laws = [gaussian, atom, lambda j: int(j % 2 == 0)]
    values = [[mixture(k, f) for k in (2, 4, 6)] for f in laws]
    require(values[0] == [1, 3, 15], "normal")
    require(values[1] == [1, 3, F(57, 4)], "positive example")
    require(values[2][0:2] == [1, F(5, 2)], "negative example")
    print("PASS  real standardized moments (2,4,6)  normal 1,3,15  matched 1,3,57/4")
    print("PASS  negative control  smoothed signs give fourth moment 5/2")

    # Directly form the two complex eigenvalues for N=2. Three-point
    # quadrature integrates degree <= 5 in each independent variable.
    normal = [(0, 4), (-sqrt(3), 1), (sqrt(3), 1)]
    signs = [(-1, 3), (1, 3)]
    for law, expected in [(normal, 3), (signs, F(23, 8))]:
        def squares():
            for draw in product(normal, normal, normal, normal, law, normal, normal):
                (a, b, c, d, e, f, g), weights = zip(*draw)
                u, w = complex(a, b) / sqrt(2), complex(c, d) / sqrt(2)
                v = complex((e + f) / sqrt(2), g) / 2
                mid = (u + w) / 2
                gap = (((u - w) / 2) ** 2 + v * v) ** 0.5
                value = ((mid + gap) ** 2 + (mid - gap) ** 2).real
                yield prod(weights) * value ** 2 / 6 ** 7
        require(abs(fsum(squares()) - float(expected)) < 1e-12, "complex roots")
    print("PASS  N=2 direct roots  second moment of Re sum(lambda^2)  3 vs 23/8")


def evaluate(p, x):
    return sum((c * x**k for k, c in enumerate(p)), F(0))


def derivative(p):
    return [k * p[k] for k in range(1, len(p))]


def chebyshev(n):
    # T_n(x/2) via de Moivre's formula, independent of U recursion.
    p = [F(0)] * (n + 1)
    for j in range(n // 2 + 1):
        for l in range(j + 1):
            k = n - 2 * j + 2 * l
            p[k] += F((-1)**(j+l) * comb(n, 2*j) * comb(j, l), 2**k)
    return [2*c/n for c in p]


def semi(k):
    return 0 if k % 2 else comb(k, k // 2) // (k // 2 + 1)


def drift(x):
    n = len(x)
    return [sum(1/(a-b) for j, b in enumerate(x) if j != i)/n - a/2
            for i, a in enumerate(x)]


def flow_checks():
    x = list(map(F, [-2, -1, 0, F(1, 10**6), 1, 2]))
    y = list(map(F, [F(-19, 10), F(-4, 5), F(1, 10), F(2, 5), 1, F(9, 5)]))
    n = len(x)
    for k in range(1, 17):
        f = chebyshev(k)
        g, dg = derivative(f), derivative(derivative(f))
        # Polynomial identity using the exact semicircle moments.
        for a in range(-k, k + 1):
            linear = sum(c * sum(a**(j-l-1) * semi(l) for l in range(j))
                         for j, c in enumerate(g))
            require(2*linear - a*evaluate(g, a) == -k*evaluate(f, a), "linear drift")

        def check_drift(z):
            generator = sum(evaluate(g, a)*d + evaluate(dg, a)/n
                            for a, d in zip(z, drift(z)))
            centered = [sum(a**j for a in z)/n - semi(j) for j in range(k+1)]
            quad = sum(c * sum(centered[j-l-1]*centered[l] for l in range(j))
                       for j, c in enumerate(g))
            return (generator + F(k, 2)*sum(evaluate(f, a) for a in z)
                    - F(n, 2)*quad - sum(evaluate(dg, a) for a in z)/(2*n))
        require(isinstance(check_drift(x), F), "rational arithmetic")
        require(check_drift(x) == check_drift(y), "finite generator difference")
    print("PASS  exact rational drift and generator  k=1..16  including a 1e-6 gap")

    for z, w in [(x, y), (y, y), (x, [a+1 for a in x])]:
        v = [n*(a-b) for a, b in zip(z, w)]
        raw = 2*sum(d*(a-b) for d, a, b in zip(v, drift(z), drift(w)))
        energy = sum(d*d for d in v)/n
        loss = sum((v[i]-v[j])**2 / ((z[i]-z[j])*(w[i]-w[j]))
                   for i in range(n) for j in range(n) if i != j)/n**2
        require(raw == -energy-loss and loss >= 0, "energy derivative")
        if z == x and w == y:
            require(raw != -energy+loss, "wrong sign should fail")
    print("PASS  dissipation  ordinary, equal, shifted spectra  wrong sign rejected")


def determinant_square(m, delta, z):
    # Expand both determinants via signed permutations. A key is the full
    # monomial in the independent upper triangle of a symmetric matrix.
    coeff = defaultdict(F)
    for p in permutations(range(m)):
        inversions = sum(p[i] > p[j] for i in range(m) for j in range(i+1, m))
        fixed = [i for i, j in enumerate(p) if i == j]
        for mask in range(1 << len(fixed)):
            shifts = {i for b, i in enumerate(fixed) if (mask >> b) & 1}
            edges = tuple(sorted((min(i, j), max(i, j))
                                 for i, j in enumerate(p) if i not in shifts))
            coeff[edges] += (-1)**inversions * (-z)**len(shifts) * (delta if 0 in shifts else 1)
    return sum(c*c * prod(factorial(edges.count(e)) * (2 if e[0] == e[1] else 1)**edges.count(e)
                          for e in set(edges)) for edges, c in coeff.items())


def determinant_checks():
    for m in range(1, 7):
        for delta in (F(0), F(3, 5), F(1)):
            for z in (F(0), F(4, 3)):
                direct = determinant_square(m, delta, z)
                a = z*z
                target = factorial(m) * sum((m+1-l)*a**l / factorial(l) *
                         (1-(1-delta**2)*l/m) for l in range(m+1))
                require(direct == target, "shifted determinant")
                if m == 2 and delta == 1 and z == 0:
                    require(direct != factorial(m), "iid determinant control")
    print("PASS  determinant expansion  36 exact cases  iid normalization rejected")


def gamma_density(n, a):
    # Crumpton and Mezzadri, Eq. (2.8), at |z|^2 = a. Use the positive
    # power series for the lower incomplete gamma including its prefactor.
    upper = exp(-a) * fsum(a**l / factorial(l) for l in range(n))
    term = 2.0/(n+1)
    terms = [term]
    for j in range(1, 160):
        term *= a/(n+1+2*j)
        terms.append(term)
    bracket = (n-1-a)*upper + 2*exp(-a)*a**n/factorial(n-1)
    return upper/(2*pi) + fsum(terms)*bracket/(4*pi)


def beta_density(n, a):
    # Evaluate (11) via the exponential series and beta moments.
    def moment(m):
        return prod(2*j/(n-1+2*j) for j in range(1, m+1))
    q1, q2 = [fsum((a/2)**j / factorial(j) * moment(j+r) for j in range(130))
              for r in (1, 2)]
    return exp(-a)/(2*pi)*fsum(
        a**l/factorial(l)*(n-l)*((1-l/(n-1))*q1 + l/(n-1)*q2) for l in range(n))


def density_checks():
    for n in (2, 3, 5, 8, 13, 20):
        for a in (0., 0.1, n/2., float(n), n+sqrt(n), n*1.5):
            rho = beta_density(n, a)
            require(abs(rho - gamma_density(n, a)) < 2e-12, "Gaussian density")
            require(rho > 0, "positive density")
            if a == 0:
                require(abs(rho - n/((n+1)*pi)) < 1e-13, "origin")
                require(abs(rho - 1/pi) > 1e-3, "finite-size origin")
    print("PASS  Poisson-beta vs published gamma density  36 bulk, edge and control points")


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def inverse(a):
    n = len(a)
    rows = [list(row) + [int(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        j = max(range(i, n), key=lambda k: abs(rows[k][i]))
        rows[i], rows[j] = rows[j], rows[i]
        pivot = rows[i][i]
        rows[i] = [x/pivot for x in rows[i]]
        for r in range(n):
            if r != i:
                rows[r] = [x-rows[r][i]*y for x, y in zip(rows[r], rows[i])]
    return [row[n:] for row in rows]


def convolve(a, b):
    c = [0j]*(len(a)+len(b)-1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            c[j+k] += x*y
    return c


def squared(a):
    return [x.real for x in convolve(a, [z.conjugate() for z in a])]


def edge_checks():
    # For each trace, connect the exit of each insertion to the entry of
    # the next one. Enumerate the two possible labels at each entrance.
    for sizes in [(3,), (2, 1), (1, 1, 1), (4,), (3, 1), (2, 2), (2, 1, 1), (1,)*4]:
        n = sum(sizes)
        for labels in product([0, 1], repeat=n):
            edges = []
            start = 0
            for size in sizes:
                word = labels[start:start+size]
                edges.extend(zip([1-i for i in word], word[1:]+word[:1]))
                start += size
            mixed = sum(i != j for i, j in edges)
            require(mixed % 2 == n % 2, "cycle parity")
            if n == 3 and mixed == 1:
                require((0, 0) in edges and (1, 1) in edges, "residual indices")
    print("PASS  all label orientations and derivative partitions of orders 3 and 4")

    # Joint nonlinear chain rule at two distinct points. Compare the raw
    # polynomial product det(Y*Y+eta^2) with the full resolvent expansion.
    eta = 2**(-13/16)
    for direction in [1, 1j, 1+2j]:
        raw = [1]
        series = [0j]*6
        for z in [0.6+0.8j, -0.8+0.6j]:
            a, b, c = 0.7+0.3j-z, -0.2+0.4j, 0.3-0.1j-z
            poly = squared([a*c-b*b, -2*b*direction, -direction**2])
            poly[0] += eta**4 + eta**2*(abs(a)**2+abs(c)**2)
            for j, v in enumerate(squared([b, direction])):
                poly[j] += 2*eta**2*v
            raw = convolve(raw, poly)
            h = [[-1j*eta, 0, a, b], [0, -1j*eta, b, c],
                 [a.conjugate(), b.conjugate(), -1j*eta, 0],
                 [b.conjugate(), c.conjugate(), 0, -1j*eta]]
            d = [[0j]*4 for _ in range(4)]
            d[0][3] = d[1][2] = direction
            d[2][1] = d[3][0] = direction.conjugate()
            block = multiply(inverse(h), d)
            power = block
            for j in range(1, 6):
                series[j] += (-1)**(j-1)*sum(power[k][k] for k in range(4))/j
                power = multiply(power, block)
        full = [1]
        for j in range(1, 6):
            full.append(sum(k*series[k]*full[j-k] for k in range(1, j+1))/j)
            require(abs(raw[j]/raw[0]-full[j]) < 1e-9, "joint chain rule")
        require(abs(raw[3]/raw[0]-series[3]) > 1e-3, "missing split terms")
    print("PASS  two-window nonlinear derivatives to order 5  missing splits rejected")

    # Test all branches of the Schur small-ball covering, using inverse
    # entries computed by elimination at ordinary and nearly singular inputs.
    values = [F(0), F(-1), F(1), F(1, 1000), F(1001, 1000), F(5)]
    seen = set()
    for p, q, b in product(values, repeat=3):
        if p*q == b*b or not b:
            continue
        v = inverse([[p, b], [b, q]])[0][1]
        for r in (2, 10, 100):
            if abs(v) <= r:
                continue
            if abs(p)*2 >= abs(b):
                seen.add(1)
                require(abs(q-b*b/p) < F(2, r), "first Schur pivot")
            elif abs(q)*2 >= abs(b):
                seen.add(2)
                require(abs(p-b*b/q) < F(2, r), "second Schur pivot")
            else:
                seen.add(3)
                require(abs(p) < F(2, 3*r), "small pivots")
    require(seen == {1, 2, 3}, "Schur branch coverage")
    print("PASS  Schur complement small-ball cover  all three branches")


if __name__ == "__main__":
    moment_checks()
    flow_checks()
    determinant_checks()
    density_checks()
    edge_checks()
    print("Finite consistency checks only. No asymptotic or official verdict.")
