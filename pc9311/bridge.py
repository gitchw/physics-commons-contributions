"""Integer polynomial defect bounds for the finite passage."""
from math import isqrt
from operator import mul
from past import require, seed

W = 2**32


def up(a, b):
    return -(-a//b)


def tail(a, b, n):
    # l1 bound for all coefficients of degree > n in the product.
    s = sum(map(abs, b[n+2:]))
    t = 0
    for i in range(len(a)):
        if 0 <= n+1-i < len(b):
            s += abs(b[n+1-i])
        t += abs(a[i])*s
    return t


def dot(a, rev):
    return sum(map(mul, a, rev))


def build(x, v, k, D):
    # X and S approximate edge components and squared lengths, Q inverse cubes.
    X = [[a, (k*b)//W] for a,b in zip(x,v)]
    S, Q, I = ([[] for _ in range(3)] for _ in range(3))
    for n in range(501):
        F = []
        for j in range(3):
            a, b = X[2*j:2*j+2]
            s, q, ii = S[j], Q[j], I[j]
            sn = (dot(a, a[n::-1])+dot(b, b[n::-1]))//D
            s.append(sn)
            ii.append(n*sn)
            if n:
                rev = q[::-1]
                num = 2*n*dot(s[1:], rev) + dot(ii[1:], rev)
                q.append((-num)//(2*n*s[0]))
            else:
                require(sn > 0, "bad start")
                q.append(isqrt(D**5//sn**3))
            rev = q[::-1]
            F.extend((dot(a, rev), dot(b, rev)))
        total = sum(F[::2]), sum(F[1::2])
        den = 3*D*W*W*(n+1)*(n+2)
        for i in range(6):
            X[i].append((k*k*(total[i%2]-3*F[i]))//den)
        if n >= 12 and max(abs(row[-1]) for row in X+Q+S) < 2**30:
            return X, S, Q, n
    raise ArithmeticError("order limit")


def bound(X, S, Q, n, D, k):
    F = 0
    d = 10*D
    for j in range(3):
        a, b = X[2*j:2*j+2]
        s, q = S[j], Q[j]
        es = n+1 + up(tail(a, a, n)+tail(b, b, n), D)
        eq = up(n*(n+1)*s[0]+5*n*tail(s, q, n), D)
        osc = sum(map(abs, s[1:]))+es
        require(1000*(s[0]-osc) >= D and s[0]+osc <= 100*D, "squared radius")
        d = min(d, isqrt((s[0]-osc)*D))
        dq = 10**8*(1+es+eq)
        F = max(F, 10*dq+up(max(tail(a,q,n), tail(b,q,n)), D))
    # Bound the norm of X'' + h^2 P g(X) for step parameter in [0,1].
    return d, 3*((n+3)**3+up(k*k*F, W*W))


def advance(p, u, d, defect, k, D):
    guard = up(D, 10**5)
    require(d > guard and k > 0, "clearance")
    # L / W bounds h^2 times the Lipschitz constant.
    L = up(2*k*k*D**3, W*(d-guard)**3)
    require(L < 2*W, "denominator")
    u += up(3*W, k)
    p = up(2*W*p + 2*k*u + W*defect, 2*W-L)
    require(p < guard, "tube exceeded")
    u += up(L*p+W*defect, k)+3
    return p, u


def bridge():
    D = 2**610
    x, v = seed(D)
    p = u = 6
    t = steps = max_n = 0
    clearance = W
    while 2*t < 123*W:
        # Round state and radii to a cheaper grid only as the radii grow.
        shift = max(0, min(D.bit_length()-129, p.bit_length()-109))
        if shift:
            D >>= shift
            x = [z >> shift for z in x]
            v = [z >> shift for z in v]
            p, u = up(p, 1 << shift)+3, up(u, 1 << shift)+3
        r = min(isqrt(a*a+b*b) for a,b in zip(x[::2], x[1::2]))
        k = isqrt(W*W*r**3//D**3)//10
        k = min(k, 123*W//2-t)
        X, S, Q, n = build(x, v, k, D)
        d, defect = bound(X, S, Q, n, D, k)
        p, u = advance(p, u, d, defect, k, D)
        clearance = min(clearance, W*(d-up(D,10**5))//D)
        x = list(map(sum, X))
        v = [W*sum(i*z for i,z in enumerate(row))//k for row in X]
        t += k
        steps += 1
        max_n = max(max_n, n)
    require(2*t == 123*W and 1000*clearance > 56*W, "time or clearance")
    require(max(p, u)*10**30 < D, "endpoint error")
    print("passage: t = 123/2, steps =", steps, "max n =", max_n)
    print("minimum edge lower bound (units 2^-32):", clearance)
    print("position/velocity error ceilings (units 10^-30):", up(p*10**30,D), up(u*10**30,D))
    return x, v, p, u, D
