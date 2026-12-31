"""PC-91522. Exact upper bounds. Requires Python 3.10+ and g++ with 128-bit integers."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import subprocess
import tempfile

W, H = 29, 10
D = W + 2
S = 10**32
TILT = F(10001, 10000)


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def ceil(x):
    return -(-x.numerator // x.denominator)


def long_seeds(p):
    q = 1-p
    b = {d: TILT*p*q**(d-1) for d in (1, 2, 3)}
    den = 1-sum(b.values())
    require(den > 0, "seed generating function diverges")
    slope = sum(d*b[d] for d in b)
    h = [0, 1]
    for w in range(2, W+1):
        h.append(sum(h[w-d]*b[d] for d in b if d < w))
    return TILT*p*q**3*sum(
        h[j]*b[d]*((j+d+1)/den + slope/den**2)
        for d in b for j in range(W-d+1, W+1))


def certify(hist, lo, hi):
    p0, p = F(lo, 1000), F(hi, 1000)
    require(0 <= p0 <= p <= F(31, 100), "parameter outside checked estimates")
    Q = 1-p0
    # One count unit covers S times the mass of one tree, rounded upwards.
    @lru_cache(None)
    def unit(n, z):
        a = max(p0, min(p, F(n, n+z)))
        return ceil(S*(TILT*a)**n*(1-a)**z)

    # Index 0 denotes a short tree on the left, 1 on the right.
    levels = [defaultdict(int), defaultdict(int)]
    lin = [[0]*(H+1) for _ in range(2)]
    bonus = [0]*4
    for (side, w, t, k, n, z), count in hist.items():
        mass = count*unit(n, z)
        if side >= 2:
            if k <= 3:
                bonus[k] += mass*(D+w+2+k)
        else:
            levels[side][t, w, k] += mass
            lin[side][min(t, H)] += mass*(D+w+2+k)

    # Each record pair fixes the candidate gap. Group by extra zero count.
    right = defaultdict(list)
    for (t, j, l), b in levels[1].items():
        right[t].append((j, l, b))
    cross = [[0]*4 for _ in range(H+1)]
    for (t, i, r), a in levels[0].items():
        for j, l, b in right[t]:
            g = 2+r+l-t
            w = i+j+g
            if g >= 3 and w > W:
                cross[min(H, t)][min(g-3, 3)] += a*b*(w+1)
    base = [sum(Q**d*v for d,v in enumerate(row))/S**2 for row in cross]
    early = long_seeds(p)
    trace = [early]
    for t in range(1, H):
        left = F(lin[0][t], S*D)
        right_coef = F(lin[1][t], S*D)
        k = F(2*D+t+1, D**2)
        den = 1-right_coef-k*early
        require(den > 0, "early recursion denominator")
        x = ((1+left)*early+base[t])/den
        early = F(ceil(10**12*x), 10**12)
        trace.append(early)

    # Late linear term, including the excess above Q^3 for up to three gaps.
    linear = (Q**3*(lin[0][H]+lin[1][H]) +
              sum((Q**(i-1)-Q**3)*bonus[i] for i in (1,2,3)))/(S*D)
    K = F(23,8)*Q**3
    require(linear < 1, "late linear term")
    test = 4*K*(early+base[H])/(1-linear)**2
    require(test < 1, "late discriminant")
    return trace, base[H], linear, K, test


def report(hist):
    print("tilt", TILT, "width", W, "late threshold", H)
    print("p endpoints /1000 then ceilings x10^8: seeds early late_base linear K test")
    ends = [0, 200, 250, 270, 280, 290, 295, 300]
    for a,b in zip(ends, ends[1:]):
        trace, base, linear, k, test = certify(hist, a, b)
        print(a, b, *(ceil(v*10**8) for v in (trace[0], trace[-1], base, linear, k, test)))
    print("last interval early ceilings x10^8:", *(ceil(v*10**8) for v in trace))


def step(s):
    """Literal majority rule on a finite support, including all possible births."""
    if not s:
        return frozenset()
    def value(i):
        d = 1 if i in s else -1
        return sum(j in s for j in (i, i+d, i+3*d)) >= 2
    return frozenset(i for i in range(min(s), max(s)+2) if value(i))


def sites(mask):
    return frozenset(i for i in range(mask.bit_length()) if mask >> i & 1)


@lru_cache(None)
def records(a):
    s = frozenset(a)
    peak = [0, 0]
    out = [{}, {}]
    t = 0
    while s:
        require(t < 2*(a[-1]-a[0]+1), "erosion")
        for j,v in enumerate((max(s)-a[-1], t+a[0]-min(s))):
            if v > peak[j]:
                peak[j] = out[j][t] = v
        t += 1
        s = step(s)
    return out


def reference(limit):
    # Split each endpoint-fixed mask at every possible last join.
    # Keep all multiplicities, including relaxed histories.
    @lru_cache(None)
    def cuts(a):
        big = [i for i in range(1,len(a)) if a[i]-a[i-1] >= 4]
        if not big:
            return Counter({(0, a[-1]-len(a)+4): 1})
        result = Counter()
        for i in big:
            left = a[:i]
            right = tuple(x-a[i] for x in a[i:])
            gap = a[i]-a[i-1]-1
            u, v = cuts(left), cuts(right)
            if not u or not v:
                continue
            r, l = records(left)[0], records(right)[1]
            for t in r.keys() & l.keys():
                if r[t]+l[t]-t+2 != gap:
                    continue
                for (s,z), c in u.items():
                    for (h,y), d in v.items():
                        if s <= t and h < t:
                            result[t,z+y+min(gap-3,3)] += c*d
        return result

    hist, totals = Counter(), Counter()
    for m in range(1, 1 << limit, 2):
        a = tuple(sorted(sites(m)))
        w = m.bit_length()
        for (birth,z), c in cuts(a).items():
            totals[w] += c
            for side, rec in enumerate(records(a)):
                late = 0
                for t, k in rec.items():
                    if t >= birth+side:
                        hist[side,w,t,k,len(a),z] += c
                        if t >= H:
                            late += 1
                            hist[side+2,w,0,late,len(a),z] += c
    cuts.cache_clear()
    records.cache_clear()
    return hist, totals


def histories(limit):
    # Replay real never-split histories, with gaps and deaths.
    joins = simultaneous = skipped = 0
    extras = [(2**6-1) | (1 << 9) | ((2**8-1) << 13), (1 << W)-1]
    for mask in [*range(1, 1 << limit, 2), *extras]:
        whole = sites(mask)
        seeds = []
        for i in sorted(whole):
            if not seeds or i > seeds[-1][-1]+3:
                seeds.append([])
            seeds[-1].append(i)
        groups = [(tuple(a), frozenset(a), 0, a[-1]-a[0]+1) for a in seeds]
        t = 0
        while groups:
            merged = []
            for b,y,h,v in groups:
                require(t < 2*v, "live too long")
                if merged and min(y)-max(merged[-1][1]) <= 3:
                    a,x,s,u = merged.pop()
                    joins += 1
                    simultaneous += int(s == t)
                    skipped += int(any(a[-1] < e[0] < b[0] for e in seeds))
                    r,l = records(a)[0],records(b)[1]
                    gap = b[0]-a[-1]-1
                    require(s <= t and h < t and t in r and t in l and
                            gap == r[t]+l[t]-t+2, "missing first contact")
                    size = max(t,b[-1]+1-min(x))
                    require(size <= u+v+min(u,v)+2, "effective width")
                    merged.append((a+b,x|y,t,size))
                else:
                    merged.append((b,y,h,v))
            groups = []
            for a,x,s,u in merged:
                y = step(x)
                if y:
                    groups.append((a,y,s,u))
            whole = step(whole)
            require(whole == frozenset().union(*(g[1] for g in groups)), "replay")
            t += 1
    records.cache_clear()
    require(simultaneous > 0 and skipped > 0, "missing edge case")
    print("real histories: masks, joins, simultaneous, joins over deleted seeds",
          (1 << (limit-1))+len(extras), joins, simultaneous, skipped)


def local_tests():
    for x in range(1, 1 << 13):
        a = sites(x)
        b = step(a)
        y = (x & ((x >> 1) | (x >> 3))) | (~x & (x << 1) & (x << 3))
        require(b == sites(y), "bit update")
        def mark(s):
            return max([i for i in s if i+1 in s] +
                       [i+1 for i in s if i+3 in s and i+1 not in s and i+2 not in s],
                       default=None)
        if mark(b) is not None:
            require(mark(a) is not None and mark(b) < mark(a), "retreat")
    print("local finite-mask checks: 8191")
    require(step(sites(13)) == sites(5) and
            (5 | ((13 << 1) & (13 << 3))) == 13, "mutant not distinguished")
    print("negative: removing the vacancy guard gives 13 instead of 5 on mask 13")


def driver():
    src = Path(__file__).resolve().with_name("records.cpp")
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder).resolve() / "records.exe"
        subprocess.run(["g++", "-std=c++14", "-O3", str(src), "-o", str(exe)], check=True)
        result = subprocess.run([str(exe), str(W)], capture_output=True, text=True, check=True)
    hist = {}
    for line in result.stdout.splitlines():
        s,w,t,k,n,z,c = map(int, line.split())
        key = s,w,t,k,n,z
        require(key not in hist and c > 0, "invalid histogram")
        hist[key] = c
    totals = dict(tuple(map(int,line.split())) for line in result.stderr.splitlines())
    require(set(totals) == set(range(1, W+1)), "missing widths")
    print("counts by width:", *(totals[i] for i in range(1,W+1)))
    print("histogram entries:", len(hist))
    runs = records(tuple(range(W)))
    require(W+max(runs[0].values()) > 64, "wide trace absent")
    for side, rec in enumerate(runs):
        for t,k in rec.items():
            require(hist.get((side,W,t,k,W,3)) == 1, "wide all-one record")
    print("all-one seed reaches bit length", W+max(runs[0].values()))
    local_tests()
    histories(14)
    limit = 17
    ref, counts = reference(limit)
    small = {key:v for key,v in hist.items() if key[1] <= limit}
    require(ref == small and all(counts[w] == totals[w] for w in counts), "reference mismatch")
    print("independent last-cut enumeration through width", limit, "entries:", len(ref))
    small[next(iter(small))] += 1
    require(ref != small, "corruption missed")
    print("negative: corrupted histogram distinguished")
    report(hist)
    try:
        certify(hist, 310, 310)
    except ValueError as exc:
        require(str(exc) == "late discriminant", "unexpected test failure")
        print("negative: p=0.31 fails this certificate (late discriminant)")
    else:
        raise ValueError("expected negative control to fail")
    print("PASS: seven closed intervals cover [0, 3/10]")


if __name__ == "__main__":
    driver()
