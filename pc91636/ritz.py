"""Optional independent Ritz diagnostic. No rigorous error bound. Requires mpmath."""
from functools import lru_cache
import mpmath as mp

mp.mp.dps = 65
N = 9


def poly(m, j, lap):
    for k, c in enumerate([1, -2, 1]):
        power = abs(m)+2*(j+k)
        factor = power**2-m**2 if lap else 1
        if factor:
            yield power-2*lap, c*factor


@lru_cache(None)
def moment(m, n, power, lap):
    def entry(i, j):
        return mp.fsum(mp.mpf(2*a*b)/(s+t+power+2)
                       for s, a in poly(m, i, lap)
                       for t, b in poly(n, j, lap))
    return mp.matrix([[entry(i,j) for j in range(N)] for i in range(N)])


@lru_cache(None)
def block(m):
    inv = mp.cholesky(moment(m,m,0,False))**-1
    A = inv*moment(m,m,0,True)*inv.T
    vals, basis = mp.eigsy((A+A.T)/2)
    return vals, inv.T*basis


def second(m, p):
    vals, basis = block(m)
    lam, u = vals[0], basis[:,0]
    direct = moment(m,m,2*p,True) - lam*moment(m,m,2*p,False)
    result = (p+1)**2 * (u.T*direct*u)[0]
    for n in [abs(m-p), m+p]:
        other, V = block(n)
        M = (p+1)*u.T*moment(m,n,p,False)*V
        B = -(p+1)*u.T*moment(m,n,p,True)*V - lam*M
        for j in range(N):
            if n == m and j == 0:
                result -= B[j]*M[j]
                print("split magnitude", mp.nstr(abs(B[j]/lam), 13))
            else:
                result += B[j]**2 / (lam-other[j])
    return result/lam


def prediction(p):
    def k(n,x):
        return n + x*mp.besseli(n+1,x)/mp.besseli(n,x)

    def den(n,x):
        return k(n,x)-n+x*mp.besselj(n+1,x)/mp.besselj(n,x)

    def d(n,x):
        return 2*x*x/den(n,x)

    a = mp.findroot(lambda x: den(0,x), 3.2)
    b = mp.findroot(lambda x: den(1,x), 4.6)
    lower = k(1,b)+3 if p == 2 else d(p-1,b)
    return lower+d(p+1,b)-2*(d(p,a)+k(1,b)-k(0,a))


print("Nonrigorous check with", N, "radial functions per sector")
print("p   Ritz coefficient    predicted 2 C_p     absolute difference")
for p in [2,3,4,7,12,30]:
    computed = second(1,p)-second(0,p)
    expected = prediction(p)
    print(p, mp.nstr(computed,13), mp.nstr(expected,13),
          mp.nstr(abs(computed-expected),4))

# Finite-amplitude test in invariant angular sectors. The inverse derivative
# is expanded to degree 18 in z^p. This is diagnostic, not a certified bound.
def finite(p, m):
    rdim = 5
    orders = [m + j*p for j in range(-2, 3)]
    if p == 2 and m == 1:
        orders = [-5, -3, -1, 1, 3, 5]
    c = mp.mpf(1)/(2*p)
    size = len(orders)*rdim
    A, M = mp.matrix(size), mp.matrix(size)
    for i, n in enumerate(orders):
        for j, k in enumerate(orders):
            if i > j:
                continue
            s = j-i
            block_a = mp.matrix(rdim)
            block_m = mp.matrix(rdim)
            for l in range(19-s):
                power = (2*l+s)*p
                # The two power series factors have index difference s.
                a = moment(abs(n), abs(k), power, True)[:rdim, :rdim]
                block_a += (-c)**(2*l+s)*a
                if l+s <= 1:
                    mass = moment(abs(n), abs(k), power, False)[:rdim, :rdim]
                    block_m += c**(2*l+s)*mass
            row, col = slice(i*rdim, (i+1)*rdim), slice(j*rdim, (j+1)*rdim)
            A[row, col], A[col, row] = block_a, block_a.T
            M[row, col], M[col, row] = block_m, block_m.T
    inv = mp.cholesky(M)**-1
    mat = inv*A*inv.T
    return mp.eigsy((mat+mat.T)/2, eigvals_only=True)


print("Finite conformal perturbations, five radial functions per order")
print("p   t     R estimate   R_av estimate")
for p in [2, 3, 12, 30]:
    ground = finite(p, 0)[0]
    pair = finite(p, 1)
    r = pair[0]/ground
    avg = (pair[0]+pair[1])/(2*ground) if p == 2 else r
    print(p, mp.nstr(mp.mpf(1)/(2*p*(p+1)), 8),
          mp.nstr(r, 12), mp.nstr(avg, 12))
    moment.cache_clear()
