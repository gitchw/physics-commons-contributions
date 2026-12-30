"""Finite Fourier check of transverse Hessians at L=8,12 for arbitrary twists."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from verify import M, P, DIR, enclose, require, divide, sqrt_series

ORDER = 24
TRIG = 10**20


def projector():
    z = [12, 1]+[0]*(M-2)
    t = sqrt_series(z)
    s = sqrt_series([t[0]+4]+t[1:])
    e = [1]+[0]*(M-1)
    a, b = divide(e, t), divide(e, s)
    c = divide(a, s)
    return [[(enclose(k)-4*v)/4 for k, v in zip(e, a)],
            [(4*u-v)/4 for u, v in zip(c, b)],
            [v/4 for v in a], [-u/4 for u in c]]


def bases():
    """Fine paths, keyed by type, H power, coarse endpoint, separation, i exponent."""
    out = Counter()

    def record(kind, i, length, mark, weight):
        for word in product(range(4), repeat=length):
            if mark and word[0]//2 != word[mark]//2:
                continue
            x = y = rot = 0
            start = end = (0, 0)
            for j, idx in enumerate(word):
                dx, dy = DIR[idx]
                if j == 0 or j == mark:
                    tail = (x+min(dx, 0), y+min(dy, 0))
                    if j == 0:
                        start = tail
                    else:
                        end = tail
                rot -= y*dx
                x += dx
                y += dy
            if x % 4 or y % 4:
                continue
            # C = -X-X* (or -Y-Y*). Two first derivatives
            # instead contribute minus the product of orientation signs.
            factor = -weight
            if mark:
                factor *= (-1)**(word[0]+word[mark])
                separation = end[0]-start[0], end[1]-start[1]
            else:
                separation = 0, 0
            out[kind, i, (x//4, y//4), separation, rot % 4] += factor

    for i in range(4):
        record(0, i, i+1, 0, 1)
        for j in range(i):
            record(0, i, i+1, j+1, 1)
        for d, weight in ((4, 1), (2, -8)):
            for j in range(d):
                record(1, i, i+d+1, i+j+1, weight)
    return {k: v for k, v in out.items() if v}


def coarse():
    w = [Counter({(0, 0): 1})]
    for m in range(ORDER):
        row = Counter()
        for (x, y), v in w[-1].items():
            for dx, dy in DIR:
                row[x+dx, y+dy] += v
        w.append(row)
    return w


def assemble(n, A, base, walks):
    # Intervals are replaced by their lower endpoints, with a single
    # absolute error budget for the entire resulting trigonometric sum.
    L = 4*n
    poly = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    error = 0
    grouped = defaultdict(list)
    for (kind, i, (x, y), sep, rot), weight in base.items():
        grouped[kind, x % n, y % n].append((i, x, y, sep, rot, weight))
    for m in range(ORDER+1):
        for kind in range(2):
            paths = Counter()
            if kind == 0:
                for (x, y), v in walks[m].items():
                    paths[x, y, 0, 0] = v
            else:
                for a in range(m):
                    for (x, y), u in walks[a].items():
                        for (s, t), v in walks[m-1-a].items():
                            paths[x+s, y+t, x % n, y % n] += u*v
            for (cx, cy, tx, ty), number in paths.items():
                for i, x, y, (rx, ry), rot, weight in grouped[kind, -cx % n, -cy % n]:
                    wind = (x+cx)//n, (y+cy)//n
                    r = (rx+4*tx) % L, (ry+4*ty) % L
                    scale = number*weight
                    entry = A[i][m]
                    poly[wind][r][rot % 2] += scale*entry.lo*(1 if rot < 2 else -1)
                    error += abs(scale)*(entry.hi-entry.lo)
    return {w: [(x, y, a, b) for (x, y), (a, b) in block.items() if a or b]
            for w, block in poly.items()}, error


def roots(L):
    # Lower approximations to magnitudes of cosines in quadrant I.
    if L == 8:
        quarter = [TRIG, isqrt(2*TRIG**2)//2, 0]
    else:
        require(L == 12, "unsupported root of unity")
        quarter = [TRIG, isqrt(3*TRIG**2)//2, TRIG//2, 0]
    q = L//4
    cos = quarter+[-i for i in quarter[-2::-1]]
    cos = cos+cos[-2:0:-1]
    return [(cos[j], cos[(q-j) % L]) for j in range(L)]


def checkerboard(z):
    # -32 s''(z), from the period-two quartic at the best twists.
    t = enclose(z).sqrt()
    s = (4+t).sqrt()
    return 4/(t*t*t*s) + 2/(t*t*s*s*s)


def certify(n, A, base, walks):
    L = 4*n
    poly, error = assemble(n, A, base, walks)
    trig = roots(L)
    norm = sum(abs(a)+abs(b) for block in poly.values() for x, y, a, b in block)
    rounding = Q(error, P)+Q(2*norm, TRIG*P)
    require(rounding < Q(1, 10**10), "rounding")
    tail = 2*100000*(ORDER+2)*Q(4, 11)**(ORDER+1)
    require(tail < Q(1, 10000), "truncation")
    lower = []
    for k, h in product(range(L), repeat=2):
        if k == h == 0:
            continue
        val = checker = 0
        for w, row in poly.items():
            re = im = 0
            for x, y, a, b in row:
                c, s = trig[(k*x+h*y) % L]
                re += c*a-s*b
                im += s*a+c*b
            checker += re*(-1 if n == 2 and sum(w) % 2 else 1)
            val += re if w == (0, 0) else -abs(re)-abs(im)
        lower.append(Q(val, P*TRIG)-rounding-tail)
        if k == h == L//2:
            exact = checkerboard(12 if n == 2 else 10)
            test = Q(checker, P*TRIG)
            require(test-rounding-tail <= Q(exact.lo, P)
                    and Q(exact.hi, P) <= test+rounding+tail, "checkerboard mismatch")
            require(test+rounding+tail < 2*Q(exact.lo, P), "doubled response accepted")
    minimum = min(lower)
    require(len(lower) == L*L-1 and minimum > Q(33, 1000), "transverse curvature")
    print(f"PASS L={L}, {len(lower)} nonzero momenta, all twists,"
          f" trace >= {minimum*10**6//1} millionths")
    print("PASS checkerboard at optimal twists, doubled response rejected")
    return minimum


if __name__ == "__main__":
    A, base, walks = projector(), bases(), coarse()
    for n in (2, 3):
        certify(n, A, base, walks)
