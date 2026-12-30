"""Evaluate the past-asymptotic solution by total degree, with exact rationals."""
from fractions import Fraction as Q
from math import isqrt


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


# Pairs represent a+b*i*sqrt(2) for the formal series.
zero = Q(0), Q(0)
one = Q(1), Q(0)


def plus(a, b):
    return a[0]+b[0], a[1]+b[1]


def bar(a):
    return a[0], -a[1]


def scale(k, a):
    return k*a[0], k*a[1]


def mul(a, b):
    x, y = a
    u, v = b
    return x*u-2*y*v, x*v+y*u


def div(a, b):
    x, y = b
    return scale(Q(1)/(x*x+2*y*y), mul(a, bar(b)))


def coefficient(A, C, alpha, k, l):
    # C = A^alpha, constant term 1. Use total-degree Euler derivative.
    v = zero
    for i in range(k+1):
        for j in range(l+1):
            if i+j and (i, j) in A:
                factor = (alpha+1)*Q(i+j, k+l)-1
                v = plus(v, scale(factor, mul(A[i,j], C[k-i,l-j])))
    return v


def convolution(H, K, k, l):
    v = zero
    for i in range(k+1):
        for j in range(l+1):
            v = plus(v, mul(H[i,j], K[k-i,l-j]))
    return v


def diag(n, p):
    return Q(n*n-1, 2)-(1-p)**2, Q(n*(1-p))


def formal(N):
    A, B, H, K = ({(0, 0): one} for _ in range(4))
    # A, B are the normalized edge and its conjugate, H=A^(-1/2), K=B^(-3/2).
    for n in range(1, N+1):
        f = {}
        for k in range(n+1):
            l = n-k
            H[k,l] = coefficient(A, H, Q(-1, 2), k, l)
            K[k,l] = coefficient(B, K, Q(-3, 2), k, l)
            f[k,l] = scale(-1, convolution(H, K, k, l))
        for k in range(n+1):
            l = n-k
            p = k-l
            if n == 1:
                a = one if k else zero
            elif (1+p) % 3 == 0:
                a = zero
            elif (1-p) % 3 == 0:
                a = div(f[k,l], diag(n, p))
            else:
                u, v = diag(n, p), bar(diag(n, -p))
                det = plus(mul(u, v), (Q(-9, 4), Q(0)))
                a = div(plus(mul(v, f[k,l]), scale(Q(3, 2), bar(f[l,k]))), det)
            A[k,l] = a
        for k in range(n+1):
            l = n-k
            a, b = A[k,l], bar(A[l,k])
            B[k,l] = b
            H[k,l] = plus(H[k,l], scale(Q(-1, 2), a))
            K[k,l] = plus(K[k,l], scale(Q(-3, 2), b))
            if (1+k-l) % 3:
                lhs = plus(mul(diag(n, k-l), a), scale(Q(-3, 2), b))
                require(lhs == f[k,l], "coefficient equation")
            else:
                require(a == zero, "projection")
    norm2 = sum(abs(x)+2*abs(y) for (k,l),(x,y) in A.items() if k+l == 2)
    require(norm2 <= 20, "second order")
    return A


# In the evaluation alone, use ordinary complex rational pairs x+i*y.
def prod(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def seed(D):
    N = 23
    require(D <= 2**620, "seed precision")
    A = formal(N)
    d = Q(-195752, 10**16), Q(-980653, 10**16)
    require(d[0]**2+d[1]**2 <= Q(11, 10**11)**2, "past parameter")
    T = 2**720
    s = Q(isqrt(2*T*T), T)
    r = Q(isqrt(3*T*T), 2*T)
    w = [one, (Q(-1, 2), r), (Q(-1, 2), -r)]
    powers = [one]
    for _ in range(N):
        powers.append(prod(powers[-1], d))
    x, v = [zero]*3, [zero]*3
    for (k,l), a in A.items():
        p, n = k-l, k+l
        z = prod(powers[k], bar(powers[l]))
        c = prod(z, (a[0], s*a[1]))
        dc = prod(c, (n*s/2, Q(1-p)))
        for j in range(3):
            root = w[(j*(1+p)) % 3]
            x[j] = plus(x[j], prod(root, c))
            v[j] = plus(v[j], prod(root, dc))
    def pack(vec):
        return [int(z*D) for pair in vec for z in pair]
    return pack(x), pack(v)
