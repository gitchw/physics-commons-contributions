"""Auxiliary checks for PC-91586. Run with python -B check.py."""
from itertools import product
from math import acos, asin, cos, isqrt, pi, sin


def require(ok, name):
    if not ok:
        raise AssertionError(name)


def reject(test, name):
    try:
        test()
    except AssertionError as exc:
        require(str(exc) == name, "wrong reason for rejection")
        print("negative test rejected:", name)
        return
    raise AssertionError("unexpected acceptance: " + name)


def integer_grid(points, depth=10):
    """Distances on two small samples are exact integers."""
    m = len(points)

    def h(i, j):
        x, y = points[i % m]
        u, v = points[j % m]
        square = (x-u)**2 + (y-v)**2
        a = isqrt(square)
        require(a*a == square, "nonintegral distance")
        return a

    for a in range(m):
        for b in range(a, a+m+1):
            for c in range(b, a+m+1):
                for e in range(c, a+m+1):
                    require(h(a,c)+h(b,e) >= h(a,e)+h(b,c), "wrong boundary order")

    # Index a lifted endpoint pair by start residue and total displacement.
    old = [[0] for _ in points]
    M = {}
    paths = cells = 0
    for n in range(1, depth+1):
        f = [[] for _ in points]
        for x in range(m):
            for d in range(n*m+1):
                steps = range(max(0, d-(n-1)*m), min(m,d)+1)
                first = max(h(x,x+i)+old[(x+i)%m][d-i] for i in steps)
                last = max(old[x][d-i]+h(x+d-i,x+d) for i in steps)
                require(first == last, "two end recursions")
                f[x].append(first)
                cells += 1
            if n <= 4:
                brute = [-1]*(n*m+1)
                for steps in product(range(m+1), repeat=n):
                    paths += 1
                    z, length = x, 0
                    for i in steps:
                        length += h(z,z+i)
                        z += i
                    brute[z-x] = max(brute[z-x], length)
                require(brute == f[x], "brute force")
        for x in range(m):
            row, nxt = f[x], f[(x+1)%m]
            for d in range(1, n*m):
                require(row[d]+nxt[d] >= row[d+1]+nxt[d-1], "sorting")
            for d in range(m, n*m-m+1):
                require(2*row[d] >= row[d-m]+row[d+m], "shift concavity")
        for k in range(n+1):
            M[n,k] = max(row[k*m] for row in f)
        for k in range(n+1):
            require(M[n,k] == M[n,n-k], "complement")
            for j in range(2,n+1):
                if n % j == k % j == 0:
                    require(M[n,k] == j*M[n//j,k//j], "repetition")
        old = f
    print("integer grid:", m, "points,", cells, "cells,", paths, "brute paths")
    return M


def disk_point(s):
    return complex(cos(2*pi*s), sin(2*pi*s))


def kernel(n, k, x, y):
    # Jensen equality for the unit disk, with equal steps.
    return 2*n*sin(pi*(y+k-x)/n)


def pin_margin(a):
    delta = 1/20
    return abs(disk_point(delta)+a*1j)-abs(1+a*1j)+abs(disk_point(delta)+1)-2


def disk_path(n, k):
    # Independent shooting by conserved angular momentum p. A ray from
    # (0,-a) hits near the top, then ends at (0,b) via the lower half.
    a, b = 0.4, 0.6

    def ends(p):
        x = 0.25-(asin(p)+asin(p/a))/(2*pi)
        y = 0.75+(asin(p)+asin(p/b))/(2*pi)
        return x, y

    def residual(p):
        x, y = ends(p)
        return n*acos(p)/pi - (k+y-x)

    lo, hi = 0.0, 0.35
    require(residual(lo) > 0 > residual(hi), "shooting bracket")
    for _ in range(60):
        p = (lo+hi)/2
        if residual(p) > 0:
            lo = p
        else:
            hi = p
    x, y = ends((lo+hi)/2)
    require(0 < x < 0.5 < y < 1, "free impacts")
    z = [-a*1j]+[disk_point(x+j*(k+y-x)/n) for j in range(n+1)]+[b*1j]
    lengths = [abs(v-u) for u,v in zip(z,z[1:])]
    require(abs(sum(lengths[1:-1])-kernel(n,k,x,y)) < 1e-9, "chord sum")
    return z


def check_bounces(z):
    for u,v,w in zip(z,z[1:],z[2:]):
        incoming, outgoing = (v-u)/abs(v-u), (w-v)/abs(w-v)
        reflection = incoming-2*(v.conjugate()*incoming).real*v
        require(abs(abs(v)-1) < 1e-12 and abs(outgoing-reflection) < 1e-10,
                "non-specular path")


def main():
    points = [(25,0),(7,24),(-7,24),(-25,0),(-7,-24),(7,-24)]
    integer_grid(points)
    M = integer_grid([(-3,0),(0,0),(3,0),(0,4)])
    # A grid alone can lose strictness, even on interior rational slopes.
    reject(lambda: require(2*M[10,2] > M[10,1]+M[10,3], "strictness on a grid"),
           "strictness on a grid")
    bad = points.copy()
    bad[1], bad[2] = bad[2], bad[1]
    reject(lambda: integer_grid(bad), "wrong boundary order")
    r = 11/24
    c = 2*pi*cos(pi*r)
    tau = 2*sin(pi*r)-r*c
    slack = 2*tau-4+c
    require(0 <= slack < min(pin_margin(0.4),pin_margin(0.6))/2, "pin bound")
    reject(lambda: require(pin_margin(0) > 0, "centered disk pin"),
           "centered disk pin")
    print("disk: r=11/24, c=%.7f, tau=%.7f, slack=%.7f" % (c,tau,slack))
    for n in (48, 480, 4800):
        k = 11*n//24
        errors = [0.0,0.0]
        for x,y in product((0,.25,.5,.75,1), repeat=2):
            f = kernel(n,k,x,y)
            errors[0] = max(errors[0], abs(kernel(n,k+1,x,y)-f-c))
            errors[1] = max(errors[1], abs(kernel(n+1,k,x,y)-f-tau))
        require(max(errors) < 32/n, "increment error")
        print("n=%d, sampled shift/edge errors %.6g %.6g" % (n,*errors))
        z = disk_path(n,k)
        check_bounces(z)
    z[2] = disk_point(0)
    reject(lambda: check_bounces(z), "non-specular path")
    print("PASS: auxiliary finite checks only")


if __name__ == "__main__":
    main()
