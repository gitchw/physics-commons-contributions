"""Small independent checks of identities and examples, not a theorem prover."""
from fractions import Fraction as Q
from math import gcd, isqrt, lcm, sqrt


def check(ok):
    if not ok:
        raise AssertionError


def add(x, y, c=1):
    return tuple(a + c*b for a, b in zip(x, y, strict=True))


def scale(x, a):
    return tuple(a*i for i in x)


def omega(x, y):
    return sum(x[i]*y[i+1] - x[i+1]*y[i] for i in range(0, len(x), 2))


def deriv(fn, s, degree):
    # Exact derivative by forward differences through the stated degree.
    rows = [fn(s+i) for i in range(degree+1)]
    out = scale(rows[0], 0)
    for i in range(1, degree+1):
        rows = [add(b, a, -1) for a, b in zip(rows, rows[1:])]
        out = add(out, rows[0], Q((-1)**(i-1), i))
    return out


def iterate(f, x, n):
    for _ in range(n):
        x = f(x)
    return x


def base(w):
    a, b = w
    return 2*a+b, a+b


def psi(w):
    q, p, x, y = w
    return (*base((q, p)), x-y, y)


def kick(w, s):
    # Two separated smooth unit-mass clocks, first (q+x)^2/2,
    # then (p+2y)^2/2, for the minus convention.
    q, p, x, y = w
    p, y = p+s*(q+x), y+s*(q+x)
    return q-s*(p+2*y), p, x-2*s*(p+2*y), y


def action(w, s, m, frozen=False):
    a = Q(0)
    for _ in range(m):
        q, p, x, y = w
        r = q+x
        t = p+2*y if frozen else p+2*y+3*s*r
        a += (r*r+t*t)/2
        w = psi(kick(w, s))
    return a


def generator_test():
    w = tuple(map(Q, [1, 2, -2, 3]))
    v = tuple(map(Q, [3, -1, 1, 2]))
    for s in (Q(0), Q(2, 7)):
        for m in (1, 2, 5):
            def raw(z, a):
                return iterate(lambda p: psi(kick(p, a)), z, m)
            # Differentiate the composite map BEFORE pulling back a form.
            ds = deriv(lambda a: raw(w, a), s, 2*m)
            pairing = omega(ds, raw(v, s))
            for frozen in (False, True):
                plus = action(add(w, v), s, m, frozen)
                minus = action(add(w, v, -1), s, m, frozen)
                val = (plus-minus)/2
                if frozen and s:
                    check(pairing != -val)
                else:
                    check(pairing == -val and pairing != val)
            check(action(w, s, m) > 0)
            check(action(scale(w, 0), s, m) == 0)
            if s and m > 1:
                check(raw(w, s) != iterate(psi, kick(w, s), m))
    print("PASS (1),(3) exact coupled pulses s=0,2/7 m=1,2,5 and zero state")
    print("REJECT sign flip, frozen time evaluation, one kick per whole iterate")


def horizontal_test():
    # A moving plane. L_s(q,p,x,y)=(q+s*x,p,x,y-s*p) is symplectic.
    def shear(w, a):
        q, p, x, y = w
        return q+a*x, p, x, y-a*p
    def ambient(w, a):
        q, p, x, y = shear(w, -a)
        return shear((*base((q, p)), x, y+a*x), a)
    def e(z, a):
        x, y = z
        return a*x, Q(0), x, (1+a)*y
    def j(z, a):
        x, y = z
        return e((x, y/(1+a)), a)
    for s in (Q(0), Q(2, 5)):
        for x in (Q(0), Q(3)):
            z, v = (x, Q(2)), (Q(1), Q(-1))
            check(omega(j(z, s), j(v, s)) == omega(z, v))
            check(omega(deriv(lambda a: j(z, a), s, 1), j(v, s)) == 0)
            df = deriv(lambda a: ambient(j(z, s), a), s, 3)
            reduced = (x, z[1]+s*x)
            check(ambient(j(z, s), s) == j(reduced, s))
            check(omega(df, j(v, s)) == -x*v[0])
            if s:
                check(omega(e(z, s), e(v, s)) != omega(z, v))
            check(omega(deriv(lambda a: e(z, a), s, 1), e(v, s)) != 0)
    print("PASS (4) moving symplectic plane s=0,2/5 x=0,3")
    print("REJECT uncorrected parametrization and its tangential velocity")


def path_test():
    # f_s = U_s V_s r for opposite shears. Compare exact endpoints
    # to a direct RK4 integration of the pulse in (9).
    def f(w, s):
        x, y = base(w)
        x -= s*y
        return x, y+s*x
    def solve(u, length, pull):
        w = (0.5, -0.25)
        n = 160
        def field(t, z):
            # Smooth polynomial test clock, only for the ODE identity.
            a = u+length*t*t*(3-2*t)
            c = length*6*t*(1-t)
            def value(p):
                x, y = f(p, u) if pull else p
                return c*(x*x+(y-a*x)**2)/2
            # Exact centered polarization for the quadratic spatial function.
            dx, dy = [(value(add(z, e))-value(add(z, e, -1)))/2
                      for e in ((1, 0), (0, 1))]
            return -dy, dx
        z = w
        for i in range(n):
            h = 1/n
            t = i*h
            k1 = field(t, z)
            k2 = field(t+h/2, add(z, k1, h/2))
            k3 = field(t+h/2, add(z, k2, h/2))
            k4 = field(t+h, add(z, k3, h))
            z = add(z, add(add(k1, k4), add(k2, k3), 2), h/6)
        return max(map(abs, add(f(z, u), f(w, u+length), -1)))
    for u, length in ((0, 0), (0, 0.25), (0.125, 0.375)):
        check(solve(u, length, True) < 1e-9)
        if length:
            check(solve(u, length, False) > 1e-4)
    print("PASS (9) RK4 n=160 max errors <1e-9 for zero and two positive windows")
    print("REJECT missing pullback by the starting return (errors >1e-4)")


def order_test():
    def r(x):
        return base(x)
    def inv(x):
        a, b = x
        return a-b, 2*b-a
    w = (Q(1), Q(2))
    for s in (Q(0), Q(1, 4)):
        def pulse(x):
            return x[0], x[1]+s*x[0]
        for d in (1, 2, 7):
            def slots(indices):
                z = iterate(r, w, d)
                for i in indices:
                    z = iterate(r, pulse(iterate(inv, z, i)), i)
                return z
            direct = iterate(lambda z: pulse(r(z)), w, d)
            check(direct == slots(reversed(range(d))))
            if d > 1 and s:
                check(direct != slots(range(d)))
    print("PASS (10) exact conjugations d=1,2,7 with zero and nonzero pulse")
    print("REJECT reversed chronological order")

def lattice_test():
    # Translation cylinder. Vertical integrals of the two swept unit loops
    # for (x,y) -> (x+a,y+b) are signed entries of the translation.
    for a, b in ((Q(0), Q(0)), (Q(2, 5), Q(1, 3))):
        integrals = [omega((-a, -b), e) for e in ((1, 0), (0, 1))]
        den = lcm(*(x.denominator for x in integrals))
        check(den == (15 if a else 1))
        for q in (1, 3, 5):
            for x, e in zip(integrals, ((1, 0), (0, 1))):
                check(omega((-q*a, -q*b), e) == q*x)
                check((q*x*den).denominator == 1)
            check(omega((1, 0), (0, 1)) == 1)
            if q > 1:
                check(omega((1, 0), (0, 1)) != q)
            # Independent seam check for the map to the original torus.
            z = (2, 3)
            fib = (2, 3)
            for _ in range(q):
                fib = (2*fib[0]+fib[1], fib[0]+fib[1])
            # Independent Fibonacci formula for the q-fold identification.
            a0, a1 = 0, 1
            for _ in range(2*q):
                a0, a1 = a1, a0+a1
            check(fib == (a1*z[0]+a0*z[1], a0*z[0]+(a1-a0)*z[1]))
        # Deliberately spoil the flux, then reverse the swept error.
        if den == 15:
            err = Q(1, 7)
            check(((a+err)*den).denominator != 1)
            check(omega((a+err, b), (0, 1)) + omega((-err, 0), (0, 1)) == a)
    # In the EH convention use H=3t(1-t)x^2 on a cylinder strip.
    # Compute dx wedge dp from the inverse flow p=(3t^2-2t^3)x.
    for c in (Q(0), Q(3, 5)):
        def pulled(t):
            dxdt = deriv(lambda v: (c/2, (3*v*v-2*v**3)*c/2), t, 3)
            return omega(dxdt, (1, 3*t*t-2*t**3))
        area = c*(pulled(Q(0))+4*pulled(Q(1, 2))+pulled(Q(1)))/6
        check(area == -c*c/2)
        if c:
            check(area != c*c/2)
    print("PASS torus periods, flux correction, anchor sign for zero and nonzero strips")
    print("REJECT fiber-area multiplication, changed denominator and wrong anchor sign")


def gap_test():
    # Synthetic cyclic action data, no PFH computation. Compare strict
    # lattice choice to enumeration including an exact equality case.
    for g, D, area, b, length, q in (
        (0, 1, Q(1), Q(1), Q(1, 5), 1),
        (1, 3, Q(1), Q(2, 3), Q(1, 6), 2),
        (3, 5, Q(2), Q(4, 7), Q(2, 9), 7),
    ):
        h = b*length
        degrees = [n for n in range(max(g, 2*g-2, 0)+1, 1000)
                   if (n+1-g) % D == 0 and area/(n+1-g) < h]
        d = (area//(h*D)+1)*D+g-1
        check(d == degrees[0] and q*d <= q*(area/h+g-1+D))
        if area/(d-D+1-g) == h:
            check(d-D not in degrees)
        k = d-g+1
        for weights in ([1]*k, list(range(k))):
            total = sum(weights)
            levels = [area]
            for w in weights:
                levels.append(levels[-1] - w*area/total)
            drops = [x-y for x, y in zip(levels, levels[1:])]
            check(levels[-1] == 0 and min(drops) <= area/k < h)
    # Equality cannot contradict the non-strict packing bound.
    check(not min(Q(1, 5), Q(1, 2)) > Q(1, 5))
    print("PASS (2),(5)-(8) degree search, synthetic cyclic drops and equality boundary")
    print("REJECT treating equal packing and gap bounds as a contradiction")


def product_test():
    # A^m-I is invertible for the tested m. Also enumerate all grid periods.
    for m in (1, 2, 9):
        check(omega(add(iterate(base, (1, 0), m), (1, 0), -1),
                    add(iterate(base, (0, 1), m), (0, 1), -1)) != 0)
    for N in (1, 7):
        grid = {(a, b) for a in range(N) for b in range(N)}
        check({tuple(i % N for i in base(p)) for p in grid} == grid)
    check((3-sqrt(5))/2 < 1)
    check((3-sqrt(5))/2 * 2**3 > 1)
    # In an equatorial chart with form dtheta wedge dz, the normalized
    # bump has derivative +1 in z at z=0 and zero base gradient at the
    # base origin. Exact angles live in Q[sqrt(2)] modulo 1.
    alpha = (Q(-1), Q(1))
    for n in (5, 17, 41):
        m = isqrt(2*n*n)-n
        check((n+m)**2 < 2*n*n < (n+m+1)**2)
        s = add(alpha, (Q(m, n), Q(0)), -1)
        def turn(x):
            a, b = add(add(x, s, -1), alpha)
            return a % 1, b
        k = n//gcd(n, m)
        check(iterate(turn, (0, 0), k) == (0, 0))
        check(all(iterate(turn, (0, 0), j) != (0, 0) for j in range(1, k)))
        check(iterate(lambda x: add(x, alpha), (0, 0), k)[1] != 0)
        check(iterate(lambda x: add(add(x, s), alpha), (0, 0), k)[1] != 0)
    print("PASS (11) grid and exact irrational rotation hits n=5,17,41")
    print("REJECT insufficient third-power domination and reversed bump direction")



def support_test():
    # On a torus chart use H=clock(t)*h(q), with h positive exactly
    # on (1/4,3/4), flat at the endpoints. The clock is off near 0 and 1.
    from math import exp
    left, right = Q(1, 4), Q(3, 4)
    def bump(q):
        u = (q-left)*(right-q)
        if u <= 0:
            return 0, 0
        h = exp(-float(Q(1, 64)/u))
        return h, h*float((1-2*q)/(64*u*u))
    def step(w, s, drift):
        x, p = w
        return ((x+drift) % 1, p+s*bump(x)[1])
    for x in (Q(0), left, Q(1, 2), right):
        for s in (Q(0), Q(2, 3)):
            w = (x, Q(0))
            check(iterate(lambda z: step(z, s, 0), w, 9) == w)
    for q in (left, right):
        check(bump(q)[0] == 0 and bump(q+(Q(1,2)-q)/16)[0] > 0)
    check(bump(Q(1, 2))[0] > 0 and bump(Q(1, 2))[1] == 0)
    # A two-cycle based outside the support hits it on step one.
    w = (Q(0), Q(0))
    mid = step(w, Q(2, 3), Q(1, 2))
    check(step(mid, Q(2, 3), Q(1, 2)) == w)
    check(bump(w[0])[0] == 0 and bump(mid[0])[0] > 0)
    # A translated test path with a nonzero second impulse.
    w = (Q(1, 8), Q(0))
    check(iterate(lambda z: step(z, 1, Q(1, 2)), w, 2) != w)
    print("PASS closed support, stationary positive maximum, interior step of cycle")
    print("REJECT testing support only at the q-spaced points or only where force acts")


if __name__ == "__main__":
    generator_test()
    horizontal_test()
    path_test()
    order_test()
    lattice_test()
    gap_test()
    product_test()
    support_test()
    print("All model checks passed. No official checker or formal proof verification.")
