"""Finite consistency checks for PC-91518. Run with python -B verify.py."""
from cmath import exp as cexp
from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from itertools import product
from math import exp, fsum, log, pi, prod, sqrt


def check(test):
    if not test:
        raise AssertionError("consistency check failed")


def near(a, b, eps=1e-11):
    return abs(a-b) <= eps


def negative(test, name):
    check(not test)
    print("REJECT", name)


def profile(u, x):
    # Direct (S146), (S165) in bits. Retain both entropy terms.
    p = x/(2*u)
    xi, nu = 1-2*p, u/(u-1)
    lo, hi = D(0), xi
    for _ in range(180):
        z = (lo+hi)/2
        if z**(nu-1) < (xi-z)/(1-xi*z):
            lo = z
        else:
            hi = z
    z = (lo+hi)/2
    check(abs(z**(nu-1) - (xi-z)/(1-xi*z)) < D('1e-34'))
    log2 = lambda a: a.ln()/D(2).ln()
    entropy = -p*log2(p)-(1-p)*log2(1-p)
    intercept = (1-entropy + 2/nu*log2(1+z**nu)
                 - 2*(1-p)*log2(1+z) - 2*p*log2(1-z))
    return u*D(2).ln()/2*(1-(entropy+intercept))


def limiting_value(x):
    # Independent stationary parametrization t*tanh(t/2) = x, z = exp(-t).
    lo, hi = D(0), x+3
    for _ in range(170):
        t = (lo+hi)/2
        z = (-t).exp()
        if t*(1-z)/(1+z) < x:
            lo = t
        else:
            hi = t
    t = (lo+hi)/2
    z = (-t).exp()
    return (1+z).ln()+t*z/(1+z)-x/2*((1+z)/(1-z)).ln()


def check_profiles():
    getcontext().prec = 70
    worst, count = D(0), 0
    for v in ("1e-12", "0.0005", "0.5", "1.999", "3", "9", "24"):
        x = D(v)
        phi = limiting_value(x)
        check((-2*x).exp()/5 <= phi <= (-x).exp())
        for k in ("2.01", "4", "32", "512", "1e5", "1e12"):
            u = D(k)
            if u <= x:
                continue
            gap = phi-profile(u, x)
            check(-D("1e-33") <= gap <= 2/((u-1)*D(2).exp()))
            worst = max(worst, gap*u)
            count += 1
    print("S146/S165 vs limit", count, "samples, max u*gap %.7f" % worst)
    negative(near(float(profile(D(10000), D(1))), float(limiting_value(D(2))), .001),
             "double the profile scale X")


def check_frequency():
    # Direct Fourier sums on a shifted log grid. Quadrature is diagnostic.
    T, n, k = 16, 10, 256
    step = 8*pi/T
    dt = T/(4*k)
    ts = [T/4+(j+.5)*dt for j in range(k)]
    xs = [3 + j*step for j in range(n)]
    waves = [[cexp(-1j*t*x) for x in xs] for t in ts]
    for i, j in product(range(n), repeat=2):
        value = sum(row[i].conjugate()*row[j] for row in waves)/k
        check(near(value, int(i == j)))
    negative(near(sum(cexp(-.5j*t*step) for t in ts)/k, 0),
             "half the required Fourier grid spacing")
    # Compute log-kernel Fourier samples using a scalar stationary solve.
    def g(v):
        x = exp(v)
        if x > 38:
            return 0.
        lo, hi = 0., x+3
        for _ in range(60):
            t = (lo+hi)/2
            z = exp(-t)
            if t*(1-z)/(1+z) < x:
                lo = t
            else:
                hi = t
        z = exp(-(lo+hi)/2)
        return x*(log(1+z)-z*log(z)/(1+z)-.5*x*log((1+z)/(1-z)))
    dv = step/64
    samples = [(j*dv, g(j*dv)) for j in range(-1408, 190)]
    masses = [abs(sum(a*cexp(-1j*t*v) for v, a in samples)*dv) for t in ts]
    keep = sorted(range(k), key=masses.__getitem__)[k//2:]
    gram = [[sum(waves[l][i].conjugate()*waves[l][j] for l in keep)/k
             for j in range(n)] for i in range(n)]
    check(near(sum(gram[i][i] for i in range(n)), n/2))
    # Test the dimension claim by exact arithmetic for the extremal trace budget.
    for d in range(1, 101):
        for high in range(d+1):
            if high + (d-high)*Q(1, 4) >= Q(d, 2):
                check(3*high >= d)
    print("Fourier grid", n, "columns,", k, "nodes, retained trace %.1f" % (n/2),
          "retained min modulus %.7f" % min(masses[l] for l in keep))


def state(x):
    u = [0j]*8
    u[0], u[6], u[5], u[3], u[7] = sqrt(1-sum(y*y for y in x)), *x[:3], complex(*x[3:])
    return u


def tensor(v, w):
    return [i*j for i in v for j in w]


def norm(v):
    return sqrt(fsum(abs(y)**2 for y in v))


def diff(v, w):
    return norm([a-b for a, b in zip(v, w)])


def swaps(v, mask):
    # Basis order ABC,ABC. Swap individual local bits, not array factors.
    result = [0j]*64
    for i, a in enumerate(v):
        exchange = (i ^ (i >> 3)) & mask
        result[i ^ exchange ^ (exchange << 3)] = a
    return result


def pair_data(x, d):
    parent = state(x)
    plus = state([a+b for a, b in zip(x, d)])
    minus = state([a-b for a, b in zip(x, d)])
    raw = tensor(plus, minus)
    sw = swaps(swaps(swaps(raw, 1), 2), 4)
    check(diff(sw, tensor(minus, plus)) < 1e-14)
    even = [(a+b)/2 for a, b in zip(raw, sw)]
    odd = [(a-b)/2 for a, b in zip(raw, sw)]
    q = norm(odd)**2
    sym = [a/norm(even) for a in even]
    check(near(norm(even)**2+q, 1))
    for signs in product((-1, 1), repeat=3):
        branch = [a+prod(signs)*b for a, b in zip(even, odd)]
        if prod(signs) < 0:
            branch = swaps(branch, 7)
        check(diff(branch, raw) < 1e-13)
    return q, diff(sym, tensor(parent, parent)), raw, sym, odd


def check_pairs():
    examples = [[0.]*5, [.6, 0., 0., 0., 0.], [0., 0., 0., .7, 0.],
                [.2, .14, .3, -.1, .22], [.91, .08, .04, .01, -.08],
                [2**-22, 2**-32, 0., 0., 0.]]
    cases = 0
    for x in examples:
        check(pair_data(x, [0.]*5)[0] == 0)
        for j in range(5):
            prev = None
            for k in range(6, 12):
                d = [float(i == j)*2**(-k) for i in range(5)]
                q, err = pair_data(x, d)[:2]
                check(q < 40*4**(-k) and err < 100*4**(-k))
                if prev:
                    check(q < .28*prev[0] and err < .28*prev[1])
                prev = q, err
                cases += 1
    print("Pair tests", cases, "nonzero splits and", len(examples), "coincidences")
    q, _, raw, sym, odd = pair_data(examples[3], [.06, 0., 0., 0., 0.])
    negative(diff(swaps(raw, 4), swaps(raw, 7)) < 1e-9, "swap only one party")
    negative(diff(swaps(raw, 7), raw) < 1e-9, "omit the odd-sector sign correction")
    # A detailed GHZ-control measurement on two pairs with one parity check.
    observed = tensor(raw, raw)
    flipped = tensor(swaps(raw, 7), swaps(raw, 7))
    for sign in (-1, 1):
        measured = [(a+sign*b)/2 for a, b in zip(observed, flipped)]
        check(near(norm(measured)**2, (1-q)**2+q*q if sign == 1 else 2*q*(1-q)))
    negative(diff(swaps(sym, 4), sym) < 1e-9, "assume global even implies local even")


def check_weak_cut():
    # Partial trace from all 8 amplitudes, then the small eigenvalue.
    n = 0
    for x in ([0.]*5, [.7, 0., 0., 0., 0.], [0., .1, .2, -.3, .4],
              [.8, 0., 0., 1e-12, 0.], [.51, .21, .02, 0., .24],
              [0., 0., 0., .5, -.5], [2**-100, 2**-101, 0., 0., 0.]):
        u = state(x)
        rho = [[sum(u[2*j+a]*u[2*j+b].conjugate() for j in range(4))
                for b in range(2)] for a in range(2)]
        det = (rho[0][0]*rho[1][1]-rho[1][0]*rho[0][1]).real
        lam = 2*det/(1+sqrt(max(0., 1-4*det)))
        t = sum(a*a for a in x[1:])
        check(near((rho[0][0]+rho[1][1]).real, 1))
        check(t/8 <= lam <= t*(1+1e-12))
        n += 1
    print("Partial traces", n, "including product, Bell-like, tied and dilute cuts")


def check_syndrome():
    # Three whole-copy parity checks on seven pairs. The typical subset
    # for this finite test contains zero and all one-error words.
    n = 7
    words = [w for w in product((0, 1), repeat=n) if sum(w) <= 1]

    def syndrome(w, rows):
        return tuple(sum(bit*((i+1) >> j & 1) for i, bit in enumerate(w)) % 2
                     for j in range(rows))

    check(len({syndrome(w, 3) for w in words}) == len(words))
    negative(len({syndrome(w, 2) for w in words}) == len(words),
             "drop one necessary check for the chosen words")
    # Enumerate the unprojected input distribution and sum the discarded mass.
    q = Q(1, 100)
    bad = sum(q**sum(w)*(1-q)**(n-sum(w)) for w in product((0, 1), repeat=n)
              if w not in words)
    check(0 < bad < Q(21)*q*q)
    print("Syndrome test", len(words), "distinct words, excluded mass %.9f" % float(bad))


def check_schedules():
    # Reverse the complete integer schedule, including a non-dyadic coordinate.
    r = 4
    n = 2**(5*r)
    initial = (Q(0), Q(1), Q(1, 2), Q(7, 13), Q(1, 101))
    stock, events = Counter({initial: n}), []
    for j in range(5):
        for depth in range(r+1):
            for x, m in list(stock.items()):
                if m == 0 or x[j] in (0, 1):
                    continue
                endpoint = Q(int(2*x[j] > 1))
                y = x[:j]+(endpoint,)+x[j+1:]
                if depth == r:
                    parts = [(y, m)]
                else:
                    z = x[:j]+(2*x[j]-endpoint,)+x[j+1:]
                    check(m % 2 == 0 and 0 <= z[j] <= 1)
                    parts = [(y, m//2), (z, m//2)]
                stock[x] -= m
                for key, v in parts:
                    stock[key] += v
                events.append((x, m, parts))
    check(sum(stock.values()) == n and all(all(v in (0, 1) for v in x) for x in +stock))
    print("Integer schedule", n, "copies,", len(+stock), "vertices,", len(events), "steps")
    for x, m, parts in reversed(events):
        for key, v in parts:
            stock[key] -= v
            check(stock[key] >= 0)
        stock[x] += m
    check(+stock == Counter({initial: n}))
    for b in (8, 64, 10000):
        delta = Q(1, b)
        for s in (Q(1), Q(1, 2), Q(1, 10**8)):
            size = 10**20
            reserve = int(delta*size*s/12)
            stored = int(delta*size*s/30)
            need = int(delta*size*s/40)+1
            check(need <= stored and need+stored <= reserve)
    negative(0 >= need, "omit the reverse Bell factors")


def check_sparse():
    letters = (0, 6, 5, 3, 7)
    total = 0
    for block in (1, 2, 4):
        for probs in ((Q(0),)*4, (Q(1, 40), Q(0), Q(0), Q(0)),
                      (Q(1, 50), Q(1, 400), Q(1, 800), Q(1, 1600)),
                      (Q(0), Q(0), Q(0), Q(1, 80))):
            weights = dict(zip(letters, (1-sum(probs),)+probs))
            counts, seen, singles = Counter(), {}, Counter()
            for word in product(letters, repeat=block):
                total += 1
                mass = prod(weights[z] for z in word)
                local = [tuple(i for i, z in enumerate(word) if z & m) for m in (4, 2, 1)]
                capped = tuple(min(2, len(s)) for s in local)
                nz = [z for z in word if z]
                label = 0 if not nz else nz[0] if len(nz) == 1 else -1
                check(seen.setdefault(capped, label) == label)
                # C's action on both blank cases is the all-zero string.
                at_c = 0 if label == 6 else label
                if at_c == 0:
                    check(not local[2])
                else:
                    counts["C label"] += mass
                if local[2]:
                    counts["C count"] += mass
                if label == -1:
                    counts["bad"] += mass
                    counts["bad events"] += mass*len(nz)
                elif label:
                    check(all(s == (word.index(label),) for s in local if s))
                    singles[label] += mass
                counts["all"] += mass
            p = sum(probs)
            r = p*block
            c = block*sum(probs[1:])
            check(counts["all"] == 1)
            check(counts["bad"] <= r*r/2 and counts["bad events"] <= r*r)
            check(counts["C label"] <= c+counts["bad"] and counts["C count"] <= c)
            for z in letters[1:]:
                check(singles[z] == block*weights[z]*(1-p)**(block-1))
    print("Sparse blocks", total, "weighted strings, including zero and single types")
    negative(all(z & 1 for z in letters[1:]), "assume C participates in every single event")
    negative((7 & 1) == 0, "merge triple events into the blank C label")
    # Capped counts are essential. Presence alone confuses 110 + 101 with 111.
    negative((6 | 5) != 7, "decode singles using only presence bits")


if __name__ == "__main__":
    check_profiles()
    check_frequency()
    check_pairs()
    check_weak_cut()
    check_syndrome()
    check_schedules()
    check_sparse()
    print("PASS finite diagnostics only. No official checker or proof certification.")
