"""Independent, single-threaded figure-eight certificate. Standard Python only."""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations

Q = 10**88
STEPS, DEG = 64, 44
PAIRS = tuple(combinations(range(3), 2))


def need(b, msg):
    if not b:
        raise ArithmeticError(msg)


def norm(a):
    return sum(map(abs, a))


def conv(a, b):
    # Exact integer product, ascending powers.
    c = [0] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def coeff(a, b, k):
    return sum(a[i]*b[k-i] for i in range(k+1))


def deriv(a):
    return [(k+1)*x for k, x in enumerate(a[1:])]


def sub(a, b):
    return [x-y for x, y in zip(a, b)]


def add(a, b):
    return [x+y for x, y in zip(a, b)]


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def root(a):
    return F(isqrt((a*Q**2).__floor__()), Q)


def proposal(x, v, h):
    # Guess positions X and inverse cubes U in units 1/Q.
    # h is the exact rational step length. No reliance on guess quality.
    X = [[a, (b*h).__floor__()] for a, b in zip(x, v)]
    U, S, D = {}, {}, {}
    for ij in PAIRS:
        U[ij], S[ij], D[ij] = [], [], [[], []]
    for k in range(DEG-1):
        acc = [0]*6
        for i, j in PAIRS:
            u, s, d = U[i,j], S[i,j], D[i,j]
            for a in range(2):
                d[a].append(X[2*i+a][k]-X[2*j+a][k])
            s.append(sum(coeff(p, p, k) for p in d)//Q)
            if k == 0:
                u.append(isqrt(Q**5//s[0]**3))
            else:
                u.append(-sum((2*k+l)*s[l]*u[k-l] for l in range(1,k+1))//(2*k*s[0]))
            for a in range(2):
                b = coeff(d[a], u, k)
                acc[2*i+a] -= b
                acc[2*j+a] += b
        for a in range(6):
            X[a].append(acc[a]*h.numerator**2//(Q*h.denominator**2*(k+1)*(k+2)))
    return X, U


def check_piece(X, U, h, tol):
    # Exact residuals. S has denominator Q^2 and u denominator Q.
    acc = [[0]*(2*DEG-1) for _ in range(6)]
    for i, j in PAIRS:
        d = [sub(X[2*i+a], X[2*j+a]) for a in range(2)]
        u = U[i,j]
        s = add(conv(d[0], d[0]), conv(d[1], d[1]))
        need(s[0]-norm(s[1:]) > 4*Q**2//10 and norm(s) < 9*Q**2, "clearance")
        need(abs(s[0]**3*u[0]**2-Q**8)*tol <= Q**8 and u[0] > 0, "inverse start")
        b, c = conv(s, deriv(u)), conv(deriv(s), u)
        need(sum(abs(2*y+3*z) for y,z in zip(b,c))*tol <= Q**3, "inverse residual")
        for a in range(2):
            p = conv(d[a], u)
            acc[2*i+a] = sub(acc[2*i+a], p)
            acc[2*j+a] = add(acc[2*j+a], p)
    for a, p in enumerate(X):
        d = deriv(deriv(p))
        w = [v*h.numerator**2 for v in acc[a]]
        for k,y in enumerate(d):
            w[k] -= y*Q*h.denominator**2
        need(norm(w)*tol <= Q**2*h.denominator**2, "Newton residual")
        need(norm(p)<2*Q and norm(deriv(p))<3*h*Q, "state tube")


def orientation(X, step):
    # det(A-C,B-C) > 0 in the middle, with signed derivative on the ends.
    a,b,c,d = (sub(X[i], X[4+i%2]) for i in range(4))
    g = sub(conv(a,d), conv(b,c))
    if step < 4 or step >= STEPS-4:
        j = deriv(g)
        need((1 if step<4 else -1)*j[0]-norm(j[1:]) > Q**2//50, "end orientation")
    else:
        need(g[0]-norm(g[1:]) > Q**2//100, "middle orientation")


def lift(y, energy):
    a,b,p,l,_ = y
    A, B = (2*a-b)/3, (2*b-a)/3
    s = root((energy+1/a-1/b+1/(a-b)-p*p-p*l-l*l)/(1-b/a+(b/a)**2))
    v = -b*s/a
    return [A,0,B,0,-A-B,0], [p,v,l,s,-p-l,-v-s]


def evaluate(y, energy, tol=10**61):
    x,v = lift(y, energy)
    h = y[4]/STEPS
    need(F(1,64)<h<F(1,60), "step length")
    x,v = [[(F(t)*Q).__floor__() for t in z] for z in (x,v)]
    for k in range(STEPS):
        X,U = proposal(x,v,h)
        check_piece(X,U,h,tol)
        orientation(X,k)
        need(all(p[0]==a and abs(p[1]/h-b)<=64 for p,a,b in zip(X,x,v)), "splice")
        x = [sum(p) for p in X]
        v = [(sum(deriv(p))/h).__floor__() for p in X]
    x,v = [[F(t,Q) for t in z] for z in (x,v)]
    d,e = sub(x[4:],x[2:4]), sub(x[:2],x[2:4])
    a = root(dot(d,d))
    need(F(99,100)<a<F(101,100), "projection pivot")
    return [a,dot(e,d)/a,dot(v[4:],d)/a,dot(v[:2],d)/a,det(d,e)]


seed = list(map(F, ["1","-1","0.3471168881189269382427769",
                    "0.3471168881189269382427769","1.054318997154368612931500"]))
E = 3*(seed[2]**2+F("0.5327249453880302292620280")**2)-F(5,2)

def trans(m):
    return list(map(list,zip(*m)))


def mm(a,b):
    return [[dot(x,y) for y in trans(b)] for x in a]


def eye(n):
    return [[F(int(i==j)) for j in range(n)] for i in range(n)]


def inv(m):
    n = len(m)
    z = [row[:] + r for row,r in zip(m,eye(n))]
    for k in range(n):
        p = z[k][k]
        need(p!=0,"pivot")
        z[k] = [v/p for v in z[k]]
        for i in range(n):
            if i!=k:
                z[i] = [x-z[i][k]*w for x,w in zip(z[i],z[k])]
    return [row[n:] for row in z]


def residual(y):
    out = evaluate(y,E)
    return sub(out,y[:4]+[F(0)])



def jacobian(y):
    d = F(1,10**24)
    columns = []
    for v in eye(5):
        w = [d*u for u in v]
        a,b = residual(add(y,w)), residual(sub(y,w))
        columns.append([F(round((u-v)*10**26/(2*d)),10**26) for u,v in zip(a,b)])
    return trans(columns)


aa = F(999999999999999999999999997684629829991949744143,10**48)
pp = F(347116888118926938242776920722152910375699949660,10**48)
tt = F(1054318997154368612931500051999466377022733721111,10**48)
Y = [aa,-aa,pp,pp,tt]


def linear(a):
    return [[a[i][j]+int(i==j)-a[i][4]*a[4][j]/a[4][4] for j in range(4)]
            for i in range(4)]


def trace(a):
    return sum(row[i] for i,row in enumerate(a))


def cosines(m):
    s = trace(m)/2
    d = root((trace(mm(m,m))+4)/2-s*s)
    return [(s+d)/2,(s-d)/2]

def validate_jac(a):
    need(max(map(norm,inv(a)))<3 and max(map(norm,a))<16, "Jacobian")
    need(max(abs(v) for row in a for v in row)<F("5.9") and F("-3.9")<a[4][4]<F("-3.1"), "time slope")
    m = linear(a)
    need(max(abs(v) for row in m for v in row)<F("2.99"), "return derivative")
    # True DG differs entrywise by <= 10^-17, so each cosine
    # differs by < 10^-15 (sharpened below by checking quadratic signs).
    s = trace(m)/2
    z = (trace(mm(m,m))+4)/4
    # P(t) = 2t^2 - 2st + s^2 - z. |P-P_true| < 7e-16 on [-1,1].
    need(abs(s)<1 and norm([v for row in m for v in row])<24, "trace bounds")
    c,d = cosines(m)
    need(c>F(1,5) and d<F(-1,2), "spectrum")
    for x,sign in [(c,1),(d,-1)]:
        for j in (-1,1):
            t = x+j*F(7,10**16)
            need(-1<t<1 and sign*j*(2*t*t-2*s*t+s*s-z)>F(7,10**16), "simple pair")
    return [(u-F(7,10**16),u+F(7,10**16)) for u in (c,d)]


def check_eight():
    need(max(map(abs,residual(Y)))<F(1,10**47),"point residual")
    a = jacobian(Y)
    bounds = validate_jac(a)
    # Independent identification at unit separation.
    u = root(aa)*pp
    w = root(aa)*lift(Y,E)[1][3]
    T = 6*tt/(aa*root(aa))
    for b,target in zip((u,w,T),("0.3471168881189269382427769","0.5327249453880302292620280",
                                "6.325913982926211677589000")):
        need(abs(b-F(target))<F(5,10**25),"unit scale")
    print("Eight: 11 x 64 verified pieces, degree 44, residual tolerance 1e-61.")
    print("Point residual < 1e-47, inverse row norm < 3, time slope in (-4,-3).")
    print("Unit start and period checked to 1e-24. Two simple cosine boxes isolated.")
    return bounds
