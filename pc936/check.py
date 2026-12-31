"""Finite cross-checks for the proof. Run with python -B check.py.
These tests do not prove any infinite-volume or asymptotic assertion.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, exp, factorial, isclose, sqrt

if not __debug__:
    raise RuntimeError("Run without -O")


def close(x, y, tol=1e-11):
    return isclose(float(x), float(y), abs_tol=tol, rel_tol=tol)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def partitions(n):
    if not n:
        yield ()
        return
    for p in partitions(n-1):
        for i in range(max(p, default=-1)+2):
            yield p+(i,)


def rates(u, v):
    return (0, u, v, 1-v, 1-u, 1)


A = rates(F(6, 25), F(8, 25))
# The numerical tests below use the independent-input polynomial as a test
# potential only. They do not set the finite-range reaction equal to it.
b1 = 4*A[1]-A[4]
b2 = 6*A[2]-4*A[3]
assert b1 > 0 > 3*b1+b2 and 6*b1+b2 > 0
assert all(x <= y for x, y in zip(A, A[1:]))


def phi(p):
    return p*(1-p)*(1-2*p)*(b1+(b2-b1)*p*(1-p))


def power_coeff(labels, prob):
    # Direct coloring of the classes and binomial expansion.
    n = max(labels)+1
    c = [F(0)]*6
    for z in product((0, 1), repeat=n):
        m = sum(z)
        a = prob[sum(z[i] for i in labels)]
        for k in range(n-m+1):
            c[m+k] += a*(-1)**k*comb(n-m, k)
    return c


def pivotal(labels, prob, p):
    n = max(labels)+1
    result = 0
    for i in range(n):
        for bits in product((0, 1), repeat=n-1):
            z = bits[:i]+(0,)+bits[i:]
            k = sum(z[j] for j in labels)
            m = sum(bits)
            diff = prob[k+labels.count(i)]-prob[k]
            assert diff >= 0
            result += diff*p**m*(1-p)**(n-1-m)
    return result


ps = (F(0), F(1, 7), F(1, 2), F(4, 5), F(1))
for i, labels in enumerate(partitions(5), 1):
    c = power_coeff(labels, A)
    for p in ps:
        assert sum(j*c[j]*p**(j-1) for j in range(1, 6)) == pivotal(labels, A, p)
        assert sum(c[j]*(p**j+(1-p)**j) for j in range(6)) == 1
assert i == 52
c = power_coeff(tuple(range(5)), A)
c[1] -= 1
for p in ps:
    assert sum(p**j*c[j] for j in range(6)) == phi(p)
    assert pivotal((0,)*5, A, p) == 1
assert power_coeff(tuple(range(5)), rates(F(1, 5), F(2, 5))) == [0, 1, 0, 0, 0, 0]
assert pivotal((0,)*5, A, F(1, 7)) != pivotal(tuple(range(5)), A, F(1, 7))
print("PASS drift and derivatives | 52 partitions, 5 densities, full merger and linear voter")
print("REJECT ignoring repeated labels in a pivotal difference")


# Four-cycle heat kernels at rate 1, with time chosen by x = exp(-t).
def heat(x):
    return ((1+x)**2/4, (1-x*x)/4, (1-x)**2/4, (1-x*x)/4)


def conv(k, z):
    return [sum(k[(y-x) % 4]*z[y] for y in range(4)) for x in range(4)]


def lap(z):
    return [(z[x-1]+z[(x+1) % 4])/F(2)-z[x] for x in range(4)]


def change(z, i, value):
    return z[:i]+(value,)+z[i+1:]


def pot(u):
    return -sum(c[j]*u**(j+1)/(j+1) for j in range(6))


k = heat(F(1, 2))
configs = list(product((0, 1), repeat=4))


def energy(z):
    u = conv(k, z)
    return -dot(u, lap(u))/2 + sum(map(pot, u))


def flip(z, x):
    # Explicitly enumerate all 4 draws in a 3-site sampling window.
    voter = sum(z[(x+j) % 4] != z[x] for j in (-1, 1))/F(2)
    total = 0
    for offsets in product((-1, 0, 1), repeat=4):
        m = z[x]+sum(z[(x+j) % 4] for j in offsets)
        total += 1-A[m] if z[x] else A[m]
    return voter+total/F(81)


nonzero = 0
for z in configs:
    u = conv(k, z)
    Lu = lap(u)
    H = [a+phi(b) for a, b in zip(Lu, u)]
    rates_z = [flip(z, x) for x in range(4)]
    drift = conv(k, [(1-2*z[x])*rates_z[x] for x in range(4)])
    raw = rem = var = 0
    for x, rate in enumerate(rates_z):
        zz = change(z, x, 1-z[x])
        raw += rate*(energy(zz)-energy(z))
        var += rate*(conv(k, zz)[0]-u[0])**2
        du = [(1-2*z[x])*k[(y-x) % 4] for y in range(4)]
        rem += rate*(-dot(k, lap(k))/2 + sum(
            pot(a+b)-pot(a)+phi(a)*b for a, b in zip(u, du)))
    assert raw == -dot(H, drift)+rem
    assert var == sum(rate*k[x]**2 for x, rate in enumerate(rates_z))
    assert var <= 2*dot(k, k)
    if len(set(z)) == 1:
        assert raw == rem == var == 0
    elif rem:
        nonzero += 1
assert nonzero > 0
print("PASS energy and quadratic variation | all 16 configurations, two absorbing")
print("REJECT dropping the generator remainder | mismatches", nonzero)


# Ordered voter paths and one-mark response. All probabilities below
# are unnormalized integer counts, with the same normalization on both sides.
weight = (7, 0, 2, 4)
stencil = (0, 1, 1, 2, 0)
jump = (-1, 0, 0, 1)
tree_counts = {}
for a, b, d in product(jump, repeat=3):
    end = tuple((j+(a, b, d)[j]) % 4 for j in stencil)
    tree_counts[end] = 1+tree_counts.get(end, 0)


def one_mark(z):
    # Sum over roots, first path steps, then coalescing descendants.
    total = 0
    for root, w in enumerate(weight):
        for step in jump:
            for end, count in tree_counts.items():
                total += count*w*A[sum(z[(root+step+j) % 4] for j in end)]
    return total


vals = {z: one_mark(z) for z in configs}
wrong = 0
for z in configs:
    for y in range(4):
        direct = vals[change(z, y, 1)]-vals[change(z, y, 0)]
        anchored = bad = 0
        for end, count in tree_counts.items():
            for i in set(end):
                m = sum(z[(y+j-i) % 4] for j in end if j != i)
                delta = count*(A[m+end.count(i)]-A[m])
                anchored += delta*sum(weight[(y-i-j) % 4] for j in jump)
                bad += delta*sum(weight[(y+i-j) % 4] for j in jump)
        assert anchored == direct >= 0
        wrong += bad != direct
assert wrong > 0
print("PASS one-mark identity | 64 direct root sums vs shifted endpoint sums")
print("REJECT reversing the endpoint shift | mismatches", wrong)


# A finite independent continuation after a cut. Compare averaging
# over all endpoints with averaging colors separately, even on repeats.
ker = heat(F(1, 2))
for z in configs:
    for start in ((0, 0), (0, 1)):
        a, b = start
        exact = sum(ker[(i-a) % 4]*ker[(j-b) % 4]*(1-z[i])*z[j]
                    for i, j in product(range(4), repeat=2))
        p = conv(ker, z)
        assert exact == (1-p[a])*p[b]
        if start == (0, 0) and len(set(z)) == 2:
            assert exact > 0  # A coalesced continuation instead gives zero.
print("PASS independent continuation and OR gain | 32 cases including consensus")
print("REJECT merging independent continuations after a cut")


# Check spatial variance scale, drift, smoothing and time exponents.
for d in (3, 4, 7, 30):
    noise = d-2-F(d, 10)
    assert noise-F(1, 5) >= F(1, 2)
    assert noise-F(1, 40) > 0 and F(1, 10)-2*F(1, 40) > 0
    for h in (F(1, 2), F(1, 5)):
        assert h**(-d)*h**(d-2)/h**(-2) == 1
assert (2-2-F(2, 10)-F(1, 5)) < 0
assert F(1, 10)-2*F(1, 10) < 0
print("PASS power budgets | d = 3, 4, 7, 30")
print("REJECT d = 2 noise budget and time exponent 1/10 in estimate (7)")


# Likelihood: sum over raw Poisson counts, including zero tilt.
for R, beta in ((3, 0), (3, .4), (7, .15)):
    L2 = sum((exp(-R)*R**n/factorial(n))*(exp(-beta)*(1+beta/R)**n)**2
             for n in range(90))
    assert close(L2, exp(beta**2/R))
    if beta:
        assert not close(L2, exp(beta**2*R))
print("PASS Poisson second moments | zero tilt and two nonzero tilts")
print("REJECT using rate instead of inverse rate for the squared tilt")


# Constant profiles on the four-cycle. Mark-free plus a single mark
# integrated over its time, compared with the symmetric lower kernel.
for p in (0., .5, (1-sqrt(1-4*float(b1/(b1-b2))))/2):
    gp = float(pivotal(tuple(range(5)), A, p))
    fp = gp-1
    assert abs(float(phi(p))) < 1e-12
    for v in ((1.,)*4, (2., -1., 3., 0.)):
        q = dot(v, lap(v))+fp*dot(v, v)
        t = 1e-6
        exact = exp(-t)*(1+gp*(1-exp(-4*t))/4)
        lower = exp(-t)+t*gp*exp(-5*t)
        assert lower <= exact+1e-14
        Tv = [lower*x for x in conv(heat(exp(-t)), v)]
        assert close((dot(v, Tv)-dot(v, v))/t, q, 4e-4)
    if p == .5:
        assert fp > 0
    elif p:
        assert fp < 0
print("PASS stability derivative | endpoint, middle and stable root, two test vectors")
print("REJECT treating the middle constant as stable")


# Check sign test, compression and geometric first-failure sum.
for v in ((1, 1, 1), (1, 3, 2)):
    K = [[F(x*y, dot(v, v)) for y in v] for x in v]
    assert [dot(row, v) for row in K] == list(v)
    for n in (1, 2, 3):
        inner = sum(K[i][j]*v[i]*v[j] for i in range(n) for j in range(n))
        edge = sum(K[i][j]*v[i]*v[j] for i in range(n) for j in range(n, 3))
        assert inner+edge == dot(v[:n], v[:n]) and edge >= 0
K = ((2, 1), (1, 2))
assert [dot(row, (1, -1)) for row in K] == [1, -1]
assert dot((1, 1), [sum(row) for row in K]) > 2
for q in (F(5, 4), F(2)):
    assert sum(q**(-2*j) for j in range(15)) == (1-q**(-30))/(1-q**(-2))
assert sum(1**j for j in range(15)) == 15
for a in (F(1, 4), F(49, 100)):
    for t in (F(0), F(1, 2), F(4, 5), F(1)):
        rho = (1-t)*a+t*(1-a)
        assert (rho-a)/(1-2*a) == t
        if t == F(1, 2):
            assert (a*a+(1-a)**2)/2-rho**2 == (F(1, 2)-a)**2
print("PASS positive kernel, iteration and mixture | pure, biased and equal weights")
print("REJECT inferring contraction from a fixed signed vector, or using q = 1")
# A discrete voter diagnostic for (2), (3), (7) and (16). Four spins,
# a single uniformly chosen directed copy per tick. Start with a random
# phase, then draw conditionally iid spins. The analogue of Gamma uses
# meetings up to the initial time, not infinite-time meetings on a ring.
arrows = [(x, (x+j) % 4) for x in range(4) for j in (-1, 1)]


def apply(z, arrow):
    x, y = arrow
    return change(z, x, z[y])


def step(dist):
    ans = {}
    for z, mass in dist.items():
        for e in arrows:
            zz = apply(z, e)
            ans[zz] = ans.get(zz, 0)+mass/8
    return ans


def back_pair(n, lag, common):
    # Walk backward on each single arrow, tracking only positions.
    dist = {n: F(1)}
    for _ in range(lag):
        dst = {}
        for x, prob in dist.items():
            for i, j in arrows:
                y = j if x == i else x
                dst[y] = dst.get(y, 0)+prob/8
        dist = dst
    pair = {(0, x): prob for x, prob in dist.items()}
    for _ in range(common):
        dst = {}
        for (x, y), prob in pair.items():
            for i, j in arrows:
                u = (j if x == i else x, j if y == i else y)
                dst[u] = dst.get(u, 0)+prob/8
        pair = dst
    return sum(p for (x, y), p in pair.items() if x == y)


def mean(z):
    return F(sum(z), 4)


for z in configs:
    # The mean is a martingale for this chain. Evaluate all length-two
    # paths and compare the maximal displacement to terminal variance.
    peak = end2 = predictable = F(0)
    for e in arrows:
        zz = apply(z, e)
        for e2 in arrows:
            last = apply(zz, e2)
            x, y = mean(zz)-mean(z), mean(last)-mean(z)
            peak += max(x*x, y*y)/64
            end2 += y*y/64
            predictable += (x*x+(y-x)**2)/64
    assert end2 == predictable and peak <= 4*end2
    assert end2 <= 2*F(1, 4)**2
    if len(set(z)) == 1:
        assert peak == 0
print("PASS two-step voter martingale | all paths from each initial configuration")


def iid(z, p):
    return p**sum(z)*(1-p)**(4-sum(z))


misses = cases = 0
for a, t in ((F(0), F(0)), (F(1, 2), F(1, 2)), (F(1, 4), F(2, 5)),
             (F(1, 4), F(1, 2)), (F(1, 4), F(1))):
    rho = a*(1-t)+(1-a)*t
    dist = {z: (1-t)*iid(z, a)+t*iid(z, 1-a) for z in configs}
    for common in range(3):
        joint = {z: p*z[0] for z, p in dist.items()}
        for lag in range(3):
            for n in range(4):
                observed = sum(p*z[n] for z, p in joint.items())-rho**2
                gamma = back_pair(n, lag, common)
                base = (rho-a)*(1-a-rho)
                assert observed == base+a*(1-a)*gamma
                misses += observed != base
                cases += 1
            joint = step(joint)
        dist = step(dist)
assert misses > 0 and cases == 180
print("PASS space-time covariance | 180 forward laws vs backward pair probabilities")
print("REJECT omitting the meeting correction | mismatches", misses)
print("Finite diagnostics only. The infinite-volume proof requires expert review.")
