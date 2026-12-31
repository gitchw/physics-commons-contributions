"""Finite checks of identities and failure modes in proof.md. Standard library only."""
from fractions import Fraction as F
from itertools import product
from math import acosh, atanh, cosh, exp, isclose, log, sqrt


def require(ok, description):
    if not ok:
        raise AssertionError(description)


def close(x, y, tol=2e-10):
    require(isclose(x, y, abs_tol=tol, rel_tol=tol), (x, y))


def build(n, edges):
    q = [[F(0)] * n for _ in range(n)]
    for x, y in edges:
        require(x != y and not q[x][y], "loop or duplicate")
        q[x][y] = q[y][x] = F(1, 3)
    require(all(sum(r) == 1 for r in q), "degree")
    return q


def step(row, q):
    return [sum(x * y for x, y in zip(row, col)) for col in zip(*q)]


def heat(f, t, q):
    # Uniformize the continuous-time semigroup, t near 0.35.
    g = list(f)
    w = exp(-t)
    out = [w * x for x in g]
    for k in range(1, 31):
        g = step(g, q)
        w *= t / k
        out = [x + w * y for x, y in zip(out, g)]
    return out


def psi(p, r):
    return 1 - r * cosh((2 / p - 1) * acosh(1 / min(1, r))) if r else 1.0


def moments(q):
    n, t = len(q), 0.35
    f = [float(n)] + [0.0] * (n - 1)
    y = heat(f, t, q)
    close(sum(y), n)
    for p in (1.02, 1.25, 1.5, 1.95):
        m = sum(x**p for x in y) / n
        deriv = p * sum(x**(p - 1) * (z - x) for x, z in zip(y, step(y, q))) / n
        def moment(s):
            return sum(x**p for x in heat(f, s, q)) / n
        dt = 1e-5
        close(deriv, (moment(t + dt) - moment(t - dt)) / (2 * dt), 2e-8)
        g = [x**(p/2) for x in y]
        ray = sum(x * z for x, z in zip(g, step(g, q))) / (n * m)
        weights = avg = avg_psi = 0.0
        for i, j in product(range(n), repeat=2):
            den = y[i]**p + y[j]**p
            w = q[i][j] * den / (2*n*m)
            r = 2*g[i]*g[j] / den
            weights += w
            avg += w*r
            avg_psi += w*psi(p, r)
        close(weights, 1)
        close(avg, ray)
        close(-deriv / (p*m), avg_psi)
        require(avg_psi + 1e-12 >= psi(p, ray), "Jensen direction")


def bridges(q, bipartite):
    n = len(q)
    p = [[(v + int(i == j))/2 for j, v in enumerate(row)] for i, row in enumerate(q)]
    p2 = [step(r, p) for r in p]
    p3 = [step(r, p) for r in p2]
    p4 = [step(r, p) for r in p3]
    # Finite sliding argument with t=1, lag=1, arbitrary threshold.
    # Use actual variation of the propagated sublaw as the smoothing error.
    for threshold in (F(6,5), F(3,2), F(2)):
        def event(kernel, i, j):
            return n*kernel[i][j] > threshold
        def tv(row):
            return sum(abs(v-sum(row)/n) for v in row) / 2
        def low(row):
            return [v if n*v <= threshold else F(0) for v in row]
        q1 = sum(v for j, v in enumerate(p[0]) if event(p, 0, j))
        q2 = sum(v for j, v in enumerate(p2[0]) if event(p2, 0, j))
        err = max(tv(step(low(row), p)) for row in p+p2)
        loss = gain = F(0)
        for i, j, k in product(range(n), repeat=3):
            mass = p[i][j]*p[j][k]/n
            loss += mass*(event(p, i, j) and not event(p, j, k))
            gain += mass*(event(p2, i, k) and not event(p, i, j))
        require(loss == q1*(1-q1), "touching intervals")
        require(gain <= err+1/threshold and loss <= q1-q2+2*gain, "finite shift")
        require(tv(p[0])-tv(p3[0]) >= loss-3*(err+1/threshold), "TV cost")
    print("Finite sliding and low-density propagation: PASS")
    # The four observation times are 0, 1, 3, 4.
    total = reciprocal = direct = wrong = F(0)
    for i, j, k, l in product(range(n), repeat=4):
        mass = p[i][j] * p2[j][k] * p[k][l] / n
        if not mass:
            continue
        ratio = p2[j][k] * p4[i][l] / (p3[i][k] * p3[j][l])
        total += mass
        reciprocal += mass / ratio
        direct += mass * ratio
        wrong += mass * (ratio < 1)
    require(total == 1 and reciprocal <= 1, "likelihood-ratio tail")
    require(direct > 1 and wrong > 0, "reject reversed ratio and pointwise sign")
    if bipartite:
        require(p[0][3] == F(1,n) and p[3][0] > 0 and p2[0][0] > F(1,n),
                "reject finite-time nesting at density one")
    print(f"Exact bridge: E[1/ratio]={reciprocal}, E[ratio]={direct}, P(ratio<1)={wrong}")


def cones():
    # Integrate a speed in {1,3} on a 1/10 mesh. Test all 29 interior cuts
    # plus both constant cases in each orientation. A shorter cost no larger
    # than the central cost proves the event inclusion for every budget.
    for speed in (1, 3):
        for cut in range(31):
            costs = [speed if j < cut else 4-speed for j in range(30)]
            short = max(sum(costs[:20]), sum(costs[10:]))
            # t=2, u=1, kappa=1/2. Symmetric margins are 2.5 cells.
            center = sum(costs[3:27]) + F(costs[2]+costs[27], 2)
            require(short <= center, "centered inclusion")
    bad = [3]*3 + [1]*27
    require(sum(bad[3:27]) < 25 < sum(bad[:20]), "reject kappa=2/5")
    # Exact union bound for shifts of overlapping windows of independent bits.
    for t, u in ((5, 2), (4, 1), (3, 3)):
        m = (t+u-1)//u
        size = 2**(t+m*u)
        first = changed = end = 0
        for w in product((0, 1), repeat=t+m*u):
            flags = [sum(w[j*u:j*u+t]) > t//2 for j in range(m+1)]
            first += flags[0]
            changed += flags[0] and not flags[1]
            end += flags[0] and not flags[-1]
        require(end*size == first*(size-first) and end <= m*changed, "sliding")


def main():
    for d in (3, 4, 7, 14, 31):
        r = 2*sqrt(d-1)/d
        v = sqrt(1-r*r)
        b = 2*v*atanh(v)
        close(b, (d-2)*log(d-1)/d)
        p = 1.000001
        close(p*psi(p, r)/(p-1), b, 1e-5)
    print("Tree normalization and moment limit: PASS")
    graphs = [
        ("K3,3", list(product(range(3), range(3, 6)))),
        ("triangular prism", [(j, (j+1)%3) for j in range(3)]
         + [(j+3, (j+1)%3+3) for j in range(3)] + [(j,j+3) for j in range(3)]),
    ]
    for name, edges in graphs:
        q = build(6, edges)
        moments(q)
        print(name, "rate-one heat derivative, edge weights and Jensen: PASS")
        bridges(q, name == "K3,3")
    cones()
    print("Centered interval costs and sliding independent bits: PASS")
    print("Negative controls: reversed ratio, finite pointwise sign, finite nesting, too small kappa rejected")
    print("PASS: finite checks only. No official checker or asymptotic verdict.")


if __name__ == "__main__":
    main()
