"""Finite cross-checks for PC-13479. Standard library, no ECH computation."""
from fractions import Fraction as F
from math import gcd, hypot, pi, sin, sqrt

if not __debug__:
    raise SystemExit("Run without -O")


def close(a, b, tol=2e-9):
    assert abs(a-b) <= tol * max(1, abs(a), abs(b)), (a, b)


def profile(e, d):
    # k = sqrt(e^2+(1-e^2)x^2)+dx. No fast-axis approximation.
    def data(x):
        s = hypot(e, sqrt(1-e*e)*x)
        return s+d*x, (1-e*e)*x/s+d
    return data


def coefficients(h, x):
    y, v = h(x)
    f, g = (1+x)/y, (1-x)/y
    return f, g, (1-f*v)/y, (-1-g*v)/y


def root(fun):
    a, b = -1., 1.
    fa = fun(a)
    for _ in range(64):
        x = (a+b)/2
        fx = fun(x)
        if not fx:
            return x
        if fa*fx > 0:
            a, fa = x, fx
        else:
            b = x
    return (a+b)/2


def orbits(h, limit):
    # Directly solve p f' + q g' = 0 with the full quotient angle lattice.
    # Only the finite box |2p|, |2q| <= limit is sampled.
    values = [(1, 0, 1/h(1)[0]), (0, 1, 1/h(-1)[0])]
    for i in range(-limit, limit+1):
        for j in range(-limit, limit+1):
            if (i-j) % 2 or gcd((i+j)//2, (i-j)//2) != 1:
                continue

            def stationary(x):
                _, _, df, dg = coefficients(h, x)
                return i*df+j*dg

            if stationary(-1)*stationary(1) >= -1e-12:
                continue
            x = root(stationary)
            f, g, df, dg = coefficients(h, x)
            period = (i*f + j*g)/2
            if period <= 0:
                continue
            # Recover both velocities from the defining Reeb equations.
            det = f*dg - g*df
            close(period*dg/det, i/2)
            close(-period*df/det, j/2)
            values.append((i, j, period))
    return sorted(values, key=lambda r: r[2])


def sample(e, d, expected):
    h = profile(e, d)
    data = orbits(h, 30)
    # A closed lift has both turns integral. Otherwise two entries are needed.
    costs = [t for i, j, t in data if (i | j) % 2 == 0]
    odd = [t for i, j, t in data if (i | j) % 2]
    costs.extend(a+b for a in odd for b in odd)
    least = min(costs)
    close(least, 2/(1+d))
    # A mesh independently locates the candidate support value.
    X = max(coefficients(h, k/20000)[0] for k in range(-20000, 20001))
    D = 1/h(1)[0] + 1/h(-1)[0]
    predicted = min(X, D)
    branch = ("tie" if d == 0 else "equal" if predicted <= least+1e-9
              else "support" if X < D else "sum")
    assert branch == expected, (e, d, X, D, branch)
    if branch == "support":
        t = next(t for i, j, t in data if (i, j) == (2, 0))
        close(t, X, 2e-6)
    # Check every sampled individual entry below the predicted level that
    # is null or can be combined with a shortest noncontractible entry.
    cheap = []
    for i, j, t in data:
        if (i, j) == (1, 0):
            continue
        if t + ((i | j) % 2)*min(odd) < predicted-1e-7:
            assert i >= 3 and j <= -1, (i, j, t, predicted)
            cheap.append((i, j, t))
    print(f"e={e:.6f} d={d:.6f} {branch:7} sampled_min={least:.6f} "
          f"predicted_c1={predicted:.6f} extra_short={len(cheap)}")
    return cheap


def grades():
    # Twice each framed self-linking is calculated by lifting onto S^3.
    # A connected lift winds (i,j). Disconnected lifts use both copies.
    nchecks = 0
    for m in range(1, 11):
        for n in range(m+1, 16):
            if gcd(m, n) != 1:
                continue
            i, j = m+n, m-n
            parallel_up = i*j
            frame_up = i+j
            for k in range(1, 9):
                for sign in (-1, 1):
                    cz = [2*((a*(100*m+sign))//100)+1 for a in range(1, k+1)]
                    deg = F((parallel_up-frame_up)*k*k, 2)+sum(cz)
                    assert deg <= F(1, 2)
                    nchecks += 1
    for rho in [F(1, 101), F(49, 101), F(50, 101)]:
        for k in range(1, 41):
            deg = -F(k*k, 2) + sum(2*int(rho*j)+1 for j in range(1, k+1))
            assert deg <= F(k % 2, 2)
            nchecks += 1
    print(f"finite self contributions checked={nchecks}")


def links():
    # Compute directed crossings of a meridional disk after moving the two
    # lifted cycles to opposite solid tori. Count over all lift components.
    def turns(i, j, coord):
        components = 1 if i % 2 else 2
        # A connected preimage follows the simple orbit twice.
        w = (i, j)[coord] // components
        result = 0
        for c in range(components):
            phase = F(1, 7) + F(c, 2)
            last = int(phase // 1)
            for step in range(1, 65):
                winding = int((phase + F(w*step, 64)) // 1)
                result += winding-last
                last = winding
        return result

    knots = [(m+n, m-n) for m in range(1, 6) for n in range(m+1, 10)
             if gcd(m, n) == 1]
    checked = 0
    for i, j in knots:
        for u, v in knots:
            # n/m increases with latitude. Larger latitude retracts to z1.
            if F(i-j, i+j) < F(u-v, u+v):
                continue
            double_linking = turns(i, j, 0)*turns(u, v, 1)
            assert double_linking == i*v <= -3
            checked += 1
    print(f"ordered inter-orbit linking checks={checked}")


def metric():
    # Pull back the inverse-metric expression with a numerical derivative.
    for e in (.1, .4, .9, 1.):
        for v in (-.95, -.6, -.01, 0., .5, .92):
            def u(z):
                return z/hypot(e, sqrt(1-e*e)*z)
            du = (u(v+1e-6)-u(v-1e-6))/2e-6
            height = du*du/(e*e*(1-u(v)**2))
            angle = 1/(e*e/(1-u(v)**2)+1-e*e)
            close(angle, 1-v*v)
            close(height*(1-v*v), (e**2+(1-e**2)*v*v)**-2, 3e-7)
            assert height <= (1+4e-7)*(e**-4+v*v/(1-v*v))
    print("24 metric pullbacks and prolate comparisons passed")


def navigation():
    # w(v)=1+b(1-v^2)+l v(1-v^2). Integrate both legs in the
    # original variable. Compare to the closed reduced quadratic y(j).
    nodes = 2048
    for b, ell in [(0., 0.), (.5, .2), (2., -.3)]:
        for j in [.1, .4, .75, .99]:
            T = Q = 0.
            for k in range(nodes):
                v = sqrt(1-j*j)*sin(2*pi*(k+.5)/nodes)
                w = 1+(b+ell*v)*(1-v*v)
                T += w/nodes
                Q += j*w/(1-v*v)/nodes
            close(T, 1+b*(1+j*j)/2)
            close(Q, 1+b*j)
            close(T-j*(Q-1), 1+b*(1-j*j)/2)
    # Exact wind threshold from the derivative of the positive-axis
    # candidate with respect to j at j=1.
    for b, a, equality in [(F(1,2), F(1,4), True), (F(1,2), F(1,3), True),
                           (F(1,2), F(2,5), False), (F(2), F(0), True),
                           (F(2), F(1,20), False)]:
        endpoint_sign = (1-b)*(1+a) - 2*a
        assert (a == 0 or endpoint_sign >= 0) == equality
    print("12 two-leg quadratures and 5 exact wind tests passed")


def negative():
    # Outside (12), the axial minimum formula fails. At x=0 there
    # is an interior round fiber with period 1/2 and class one.
    h = lambda x: (2-x*x, -2*x)
    f, g, df, dg = coefficients(h, 0)
    assert df+dg == 0 and f+g == 1 < 2/h(1)[0]
    # Keeping the larger axis derivative test but forgetting the tie
    # would wrongly predict strictness.
    h = profile(.4, 0.)
    assert 2*h(1)[1] > h(1)[0] == h(-1)[0]
    print("negative controls: interior faster fiber, low tied axes")


if __name__ == "__main__":
    sample(.8, .1, "equal")
    sample(sqrt(.625), .25, "equal")
    sample(.72, .25, "support")
    sample(.4, 0., "tie")
    sample(.4, .1, "sum")
    sample(.3, .5, "sum")
    wide = sample(.1, .94, "sum")
    assert wide
    i, j, t = wide[0]
    print(f"wide case example: turns=({i}/2,{j}/2) period={t:.6f}")
    grades()
    links()
    metric()
    navigation()
    negative()
    print("PASS finite checks only. No ECH differential or U-map computed.")
