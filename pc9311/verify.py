"""Replay the PC-9311 certificate. No external inputs or packages."""
from math import isqrt
from fractions import Fraction as Q
from past import require, seed, formal, one, zero, mul, plus, bar, scale
from bridge import bridge, up, tail, build, bound, advance, W


def expect_error(call):
    try:
        call()
    except ArithmeticError:
        return
    raise RuntimeError("negative control was accepted")


def check_formal():
    # Recover the force separately via F^2 A B^3 = 1.
    n = 23
    A = formal(n)
    B = {(l,k): bar(v) for (k,l),v in A.items()}

    def times(a, b):
        c = {}
        for (i,j), u in a.items():
            for (k,l), v in b.items():
                if i+j+k+l <= n:
                    z = i+k, j+l
                    c[z] = plus(c.get(z,zero), mul(u,v))
        return c
    g = times(times(A,B), times(B,B))
    f, square = ({(0,0): one} for _ in range(2))
    for m in range(1, n+1):
        for k in range(m+1):
            l = m-k
            # square = 1/g, f = sqrt(square).
            inv, mixed = zero, zero
            for i in range(k+1):
                for j in range(l+1):
                    if i+j:
                        inv = plus(inv, mul(g[i,j], square[k-i,l-j]))
                    if 0 < i+j < m:
                        mixed = plus(mixed, mul(f[i,j], f[k-i,l-j]))
            square[k,l] = scale(-1, inv)
            f[k,l] = scale(Q(-1,2), plus(inv,mixed))
            if (1+k-l) % 3:
                freq = 1-k+l
                d2 = Q(m*m,2)-freq*freq, Q(m*freq)
                require(plus(mul(d2,A[k,l]), f[k,l]) == zero, "force identity")
            else:
                require(A[k,l] == zero, "zero mode")


def constants():
    rho, b = Q(1,40), Q(1,20)
    require(rho+20*rho**2+Q(2,5)*((1-b)**(-2)-1-2*b) < b, "majorant")
    require(49*(40*Q(11,10**11))**24/20 < Q(1,2**650), "series tail")
    require(6*(1+2**620*(Q(1,2**650)+Q(1000,2**720)))**2 < 36, "seed rounding")
    gap = 5-Q(3,5)
    require(-Q(1,6)+Q(2,9)/gap < -Q(1,9), "energy margin")
    require(Q(4,5)**2-2/gap > Q(2,5)**2, "escape speed")
    require(1/gap**2 < Q(1,10), "torque")


def controls():
    constants()
    check_formal()
    for a in ([2,-3,0,7], [1], [0,0,0,0,5], [1,3,6,-9,4,2]):
        for b in (a, [4,0,-5,1,2], [1]):
            for n in range(10):
                full = sum(abs(x*y) for i,x in enumerate(a)
                           for j,y in enumerate(b) if i+j > n)
                require(tail(a,b,n) == full, "tail mismatch")
    # Check the bounds for retained coefficients on a separate step.
    D = 2**128
    k = W//20
    X, S, C, n = build([D,0,0,D,-D,-D], [0,D,-D,0,D,-D], k, D)
    def conv(a,b,i):
        return sum(a[l]*b[i-l] for l in range(i+1))
    for i in range(n+1):
        f = []
        for j in range(3):
            a, b = X[2*j:2*j+2]
            s, q = S[j], C[j]
            require(0 <= conv(a,a,i)+conv(b,b,i)-D*s[i] < D, "length")
            if i:
                eq = sum((2*i+l)*s[l]*q[i-l] for l in range(i+1))
                require(-2*i*s[0] < eq <= 0, "inverse cube")
            else:
                require(q[0]**2*s[0]**3 <= D**5 < (q[0]+1)**2*s[0]**3, "root")
            f.extend((conv(a,q,i), conv(b,q,i)))
        for j in range(6):
            lhs = 3*D*W*W*(i+1)*(i+2)
            acc = k*k*(sum(f[j%2::2])-3*f[j])
            require(0 <= acc-lhs*X[j][i+2] < lhs, "acceleration")
    d, defect = bound(X, S, C, n, D, k)
    advance(10,10,d,defect,k,D)
    expect_error(lambda: advance(10,10,d,D,k,D))
    expect_error(lambda: advance(10,10,D//100000,defect,k,D))
    expect_error(lambda: seed(2**621))
    print("PASS scalar constants, formal orders 1-23, tails, polynomial step, defect/clearance/precision controls")


# Integer intervals with implicit common scale for each operation.
def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def sub(a,b):
    return a[0]-b[1], a[1]-b[0]


def product(a,b):
    values = [u*v for u in a for v in b]
    return min(values), max(values)


def dot(a,b):
    return add(product(a[0],b[0]), product(a[1],b[1]))


def cross(a,b):
    return sub(product(a[0],b[1]), product(a[1],b[0]))


def length(a):
    lo, hi = dot(a,a)
    require(lo > 0, "zero length")
    return isqrt(lo), isqrt(hi)+1


def twice_outer(a):
    return [sub(a[2][i],a[0][i]) for i in range(2)]


def exit_tests(x, v, B):
    r = length(x[1])
    h = cross(x[1],v[1])
    y, w = twice_outer(x), twice_outer(v)
    R = length(y)
    require(2*r[1] < B, "binary size")
    require(10*h[0] > 3*B*B, "binary angular momentum")
    require(R[0] > 10*B, "separation")
    require(5*dot(y,w)[0] > 8*B*R[1], "radial velocity")


def invariants(x, v, B):
    for a in (x,v):
        for j in range(2):
            require(sum(z[j][0] for z in a) <= 0 <= sum(z[j][1] for z in a), "closure")
    lo = hi = Q(0)
    J = (0,0)
    for a,b in zip(x,v):
        R, V = length(a), dot(b,b)
        lo += Q(V[0],18*B*B)-Q(B,9*R[0])
        hi += Q(V[1],18*B*B)-Q(B,9*R[1])
        J = add(J,cross(a,b))
    require(lo <= Q(-1,6) <= hi, "energy check")
    require(J[0] <= 3*B*B <= J[1], "angular momentum check")


def verify():
    controls()
    a,b,p,u,D = bridge()
    B = 10**6
    def box(vals,rad):
        z = [((x-rad)*B//D, up((x+rad)*B,D)) for x in vals]
        return list(zip(z[::2],z[1::2]))
    x,v = box(a,p), box(b,u)
    print("position intervals x 10^6:", x)
    print("velocity intervals x 10^6:", v)
    invariants(x,v,B)
    exit_tests(x,v,B)
    minus = lambda z: [(-r,-l) for l,r in z]
    expect_error(lambda: exit_tests(x,[minus(v[0]),v[1],minus(v[2])],B))
    expect_error(lambda: exit_tests(x,[v[0],x[1],v[2]],B))
    expect_error(lambda: invariants(x,[minus(row) for row in v],B))
    print("PASS closure, energy and angular momentum consistency, exit negative controls")
    print("PASS r < 1/2, inner specific angular momentum > 3/10, R > 5, R' > 4/5")


if __name__ == "__main__":
    verify()
