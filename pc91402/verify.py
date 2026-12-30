"""PC-91402. Exact rational verification. No solver or third-party package."""
from fractions import Fraction as F
from math import comb, isqrt, lcm, prod
from pathlib import Path
import json

B = 1 << 158
EPS = F(1, 1 << 136)
DELTA = F(1, 10**41)
GAP = F(1, 10**11)
TAU = GAP * F(101, 100)
Q = F(1, 4)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def mul(f, g):
    h = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            h[i+j] += a*b
    return h


def value(f, t):
    y = 0
    for a in reversed(f):
        y = y*t+a
    return y


def moment(f, k):
    return sum(F(2*f[i], i+k+1) for i in range(k % 2, len(f), 2))


def legendre_coeffs(n):
    # P_n in ascending powers of x, by Rodrigues' formula
    p = [F(0)] * (n+1)
    for i in range(n//2+1):
        p[n-2*i] = F((-1)**i*comb(n, i)*comb(2*n-2*i, n), 2**n)
    return p


def D(i):
    return F((2*i+1)*(i-1)*i*(i+1)*(i+2), 2)


def modes(n, x):
    p = [F(1), x]
    for i in range(1, n):
        p.append(((2*i+1)*x*p[i] - i*p[i-1])/(i+1))
    return p


def translate(f, s):
    # Integer coefficients of f(x+s)
    a = f[:]
    for i in reversed(range(len(f)-1)):
        for j in range(i, len(f)-1):
            a[j] += s*a[j+1]
    return a


def integers(p):
    den = lcm(*(x.denominator for x in p))
    return [int(x*den) for x in p]


def positive_ray(p, depth=0):
    # Test positivity on [0,infinity], including a positive leading term.
    require(depth < 95 and p[0] > 0 and p[-1] > 0, 'ray endpoint or depth')
    if min(p) >= 0:
        return
    # Bisect in x/(1+x): left x=t/(2+t), right x=1+2t.
    left = [z << i for i,z in enumerate(translate(p[::-1], 1))][::-1]
    right = [z << i for i,z in enumerate(translate(p, 1))]
    positive_ray(left, depth+1)
    positive_ray(right, depth+1)


def positive_interval(f, a, b):
    # Substitute x=a+(b-a)/(1+t), clear the positive denominator.
    den = lcm(a.denominator, b.denominator)
    u, v = int(a*den), int((b-a)*den)
    p = integers(f)
    p = translate([z*den**(len(p)-1-i) for i,z in enumerate(p)], u)
    positive_ray(translate([z*v**i for i,z in enumerate(p)][::-1], 1))


def check_primal(j, data):
    n = 2*j
    raw = data['coefficients']
    require(len(raw) == n-1, 'degree')
    c = [F(1, 2), F(3, 4)] + [F(t, B) for t in raw]
    v = [F(0)] * (n+1)
    for i, z in enumerate(c):
        for k, a in enumerate(legendre_coeffs(i)):
            v[k] += z*a
    pj = legendre_coeffs(j)
    lift = mul(pj, pj)
    lift[0] += F(5, 16) - F(1, 2*j+1)
    lift[1] += F(3, 4)
    lift[2] += F(9, 16)
    v = [(1-EPS)*a+EPS*b for a,b in zip(v,lift)]
    require(moment(v, 0) == 1 and moment(v, 1) == F(1, 2), 'moments')
    w = integers(v)
    positive_ray([(-1)**i*z for i,z in enumerate(w)])
    positive_ray(w)
    positive_interval([v[0]-Q]+v[1:], Q, F(1))
    # Project the actual primal back onto Legendre modes by direct integration.
    M = [moment(v, i) for i in range(n+1)]
    coeff = [F(2*i+1, 2)*sum(a*M[k] for k,a in enumerate(legendre_coeffs(i)))
             for i in range(n+1)]
    return v, coeff


def sites(j, data):
    inside = [(F(x, B), F(z, B)) for x,z in data['interior']]
    outside = [(F(B,t), F(z,B)*F(t,2*B)**(2*j)) for t,z in data['exterior']]
    require(all(-1 < a < 1 for a,w in inside), 'inside')
    require(all(abs(a) > 1 for a,w in outside), 'outside')
    require(all(w > 0 for a,w in inside+outside), 'positive weights')
    return inside, outside


def check_dual(j, v, coeff, atoms):
    n = 2*j
    dual = [F(0)] * (n+1)
    slack = F(0)
    for x, w in atoms:
        slack += 2*w*value(v, x)
        for i, p in enumerate(modes(n, x)):
            dual[i] += w*p
    err = sum((coeff[i]-D(i)*dual[i])**2/D(i) for i in range(2,n+1))
    require(0 <= slack and err+slack < DELTA, 'dual gap')
    return sum(coeff[i]**2/D(i) for i in range(2,n+1))


def sqrt_box(x):
    require(x >= 0, 'square root')
    s = 10**32
    m = isqrt((x.numerator*s*s)//x.denominator)
    return F(m,s), F(m+1,s)


def square_test(j, v, inside, data):
    # The amplitude can be made positive on [1/4,1] by a global sign.
    n = 2*j
    require(TAU*sum(D(i) for i in range(2,n+1)) < Q**2, 'sign interval')
    grid = [F(t, 100000) for t in data['north']]
    require(grid[-1] == 0 and all(Q <= x <= 1 for x in grid[:-1]), 'grid')
    xs = [x for x,w in inside]+grid
    require(len(xs) == len(set(xs)) == j+2, 'interpolation sites')
    small = [sqrt_box((GAP+DELTA)/(2*w))[1] for x,w in inside]
    boxes = [(-s,s) for s in small]
    for x in grid:
        K = sum(D(i)*p*p for i,p in enumerate(modes(n,x)))
        e = sqrt_box(TAU*K)[1]
        y = value(v,x)
        boxes.append((sqrt_box(max(0,y-e))[0],sqrt_box(y+e)[1]))
    for sign in (1,-1):
        lo = hi = F(0)
        for i,(x,(a,b)) in enumerate(zip(xs,boxes)):
            d = 1/prod(x-t for t in xs if t != x)
            if i == j+1:
                d *= sign
            lo += min(d*a,d*b)
            hi += max(d*a,d*b)
        require(hi < 0 or lo > 0, 'divided difference')


def force_contact(j, atoms, t, weight):
    # A moment-free variation positive at just one site.
    radius = F(1,1000) if abs(t) < 1 else F(1)
    a, b = t-radius,t+radius
    p = [1]
    for x,w in atoms:
        if x != t:
            p = mul(p, [-x.numerator, x.denominator])
    for _ in range(j-len(atoms)-1):
        p = mul(p, [1,-1])
    h = mul(mul(p,p), mul([-a,1],[b,-1]))
    M,N,O,P = [moment(h,k) for k in range(4)]
    det = M*O-N*N
    require(det != 0, 'moment matrix')
    r = [(N*P-O*O)/det,(N*O-M*P)/det,F(1)]
    require(value(r,Q)>0 and value(r,F(1))>0 and Q < -r[1]/2 < 1, 'quadratic')
    q = integers(mul(h,r))
    require(len(q) <= 2*j+1 and moment(q,0) == moment(q,1) == 0, 'variation')
    signal = weight*value(q,t)
    norm_bound = moment(mul(q,q),0)/24
    require(signal > 0 and signal**2 > DELTA*norm_bound, 'forced contact')
    return a,b


def curvature(p):
    return [i*(i-1)*a for i,a in enumerate(p) if i>=2]


def lower(f, g, factor):
    return [x-factor*y for x,y in zip(f,g)]


def localize(j, v, inside, outside):
    """All possible real zeros of an optimal two-wave density."""
    n = 2*j
    e = F(1,10**15)
    require(4*DELTA*sum(D(i) for i in range(2,n+1)) < e*e, 'band')
    P = legendre_coeffs(n)
    E = F((n-1)*n*(n+1)*(n+2),8)
    inner = [v[0]-e]+v[1:]
    outer = lower(v,P,e)
    d = F(1,10**6)
    prev = F(-1)
    for t,w in sorted(inside):
        a,b = t-d,t+d
        require(prev < a < b < 1, 'interior windows')
        positive_interval(inner,prev,a)
        cv = curvature(v)
        cv[0] -= e*E
        positive_interval(cv,a,b)
        prev = b
    positive_interval(inner,prev,F(1))
    d = F(1,1000)
    for sign in (-1,1):
        f = [z*sign**i for i,z in enumerate(outer)]
        prev = F(1)
        for t,w in sorted((sign*x,w) for x,w in outside if sign*x>1):
            a,b = t-d,t+d
            require(prev < a < b, 'exterior windows')
            positive_interval(f,prev,a)
            positive_interval(curvature(f),a,b)
            prev = b
        # f(prev+t) > 0 for t >= 0
        u, vden = prev.numerator,prev.denominator
        scaled = [z*vden**(n-i) for i,z in enumerate(integers(f))]
        positive_ray(translate(scaled,u))
    return len(inside)+len(outside)


def check(data):
    require(all(type(t) is int for key in ('coefficients', 'north') for t in data[key]),
            'integer polynomial and grid')
    require(all(type(t) is int for key in ('interior', 'exterior')
                for pair in data[key] for t in pair), 'integer atoms')
    j = data['J']
    inside, outside = sites(j,data)
    v, coeff = check_primal(j,data)
    energy = check_dual(j,v,coeff,inside+outside)
    square_test(j,v,inside,data)
    k = localize(j,v,inside,outside)
    atoms = inside+outside
    require(k <= j and j-k > 6, 'all-cutoff count test')
    require(all(abs(x)>F(1,10**6) for x,w in inside), 'equator')
    for t,w in atoms:
        a,b = force_contact(j,atoms,t,w)
        require(all(x==t or x+F(1,1000) < a or x-F(1,1000) > b for x,y in atoms), 'windows')
    north = [x for x,w in inside if x > 0]
    require(len(north)==1 and all(x!=0 for x,w in atoms),'north count')
    z = int(1000*north[0])
    require(F(z,1000)<north[0]-F(1,10**6)<north[0]+F(1,10**6)<F(z+1,1000),'north location')
    scale = 10**18
    u = int(energy*scale)
    require(u < (energy-DELTA)*scale and energy*scale < u+1, 'energy bin')
    return u,z,k,len(inside)-1,[1 if t>1 else -1 for t,w in outside]



def negative_tests(case):
    from copy import deepcopy

    def rejected(reason, f, *args):
        try:
            f(*args)
        except ValueError as exc:
            if str(exc) == reason:
                return
            raise
        raise RuntimeError('accepted corruption for '+reason)

    j = case['J']
    v, c = check_primal(j,case)
    inside, outside = sites(j,case)
    bad = deepcopy(case)
    bad['interior'][0][1] *= -1
    rejected('positive weights', sites, j, bad)
    bad = deepcopy(case)
    bad['interior'][1][0] += B//10**15
    rejected('dual gap', check_dual, j, v, c, sum(sites(j,bad),[]))
    bad = deepcopy(case)
    bad['coefficients'][-1] = -B
    rejected('ray endpoint or depth', check_primal, j, bad)
    bad = deepcopy(case)
    bad['north'][1] = bad['north'][0]
    rejected('interpolation sites', square_test, j, v, inside, bad)
    bad = deepcopy(case)
    bad['north'][0] = 20000
    rejected('grid', square_test, j, v, inside, bad)
    rejected('ray endpoint or depth', positive_ray, [3,-8,4])
    rejected('ray endpoint or depth', positive_interval, [3,-8,4], F(0), F(2))
    rejected('forced contact', force_contact, j, inside+outside, inside[0][0], F(0))
    print('8 negative tests passed')


if __name__ == '__main__':
    cases = json.loads(Path(__file__).with_name('witnesses.json').read_text(encoding='ascii'))
    require([row['J'] for row in cases] == list(range(21,26)), 'cutoffs')
    require(4*DELTA < TAU and TAU-GAP > 2*DELTA and
            (TAU-GAP-2*DELTA)**2 > 4*(GAP+DELTA)*DELTA, 'triangle bound')
    print('J  floor(10^18 E2)   real zeros  south  exterior sign  northern zero')
    for case in cases:
        j = case['J']
        u,z,k,s,ext = check(case)
        marker = ''.join('+' if sign==1 else '-' for sign in ext) or 'none'
        print(f'{j} {u:16d} {k:10d} {s:6d} {marker:>14}   ({z},{z+1})/1000',flush=True)
    print('Each real zero is double. Each count obeys J-k > 2m+4 with m=1.')
    print('In every row E1 - E2 > 1/10^11. Primal-dual error < 1/10^41.')
    negative_tests(cases[0])
