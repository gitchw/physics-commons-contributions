"""Local checks of the formulas in proof.md. Only the Python standard library."""
from fractions import Fraction as F
from math import isclose, sqrt
from itertools import product


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def near(x, y, label):
    require(isclose(x, y, rel_tol=2e-10, abs_tol=1e-12), label)


def geometry():
    count = 0
    for n, r, q, mass in product(range(2, 10), (F(2), F(3)), (F(1), F(4, 3)),
                                 (F(3, 5), F(1))):
        p = n - 1
        # RN charged mass and the one-sided Hamiltonian boundary term.
        lapse_sq = 1 - 2 * mass / r**p + q*q / r**(2*p)
        require(lapse_sq > 0, "outside")
        H2 = n*n*lapse_sq/r**2
        hawking = (r**p + q*q/r**p)/2 - r**(n+1)*H2/(2*n*n)
        require(hawking == mass, "RN Hawking mass")
        require(mass + r**p*lapse_sq == (r**p*(1+lapse_sq) + q*q/r**p)/2,
                "RN one-end action")
        # A non-RN radial test metric dr^2/V + r^2 dOmega^2, V=1-1/(2r).
        # Check the scalar term of (6) against a direct radial derivative.
        V, dV = 1 - 1/(2*r), 1/(2*r*r)
        scal = n*p*(1-V)/r**2 - n*dV/r
        W = n*p*q*q/r**(2*n) - scal
        dm = (p*r**(p-1)*(1-V) - r**p*dV - p*q*q/r**(p+1))/2
        require(dm == -r**n*W/(2*n), "coarea and signed scalar term")
        # Single-centre harmonic function with Euclidean radius r.
        U, Uprime = 1 + q/r**p, -p*q/r**(p+1)
        # Compare p-th powers to keep the section area factor rational.
        require((abs(Uprime)/p)**p * r**(n*p) == q**p, "single pole flux")
        require(U > 0, "regular centre test")
        count += 1
    print(f"PASS {count} exact radial checks (RN, signed mass derivative, flux)")


def boundary():
    count = 0
    for n, N, r, H, K in product(range(2, 9), (F(2, 7), F(1)), (F(2), F(5)),
                                  (F(1, 4), F(7, 5)), (F(-1), F(0), F(2))):
        lhs = -r**(n+1)*H**2/(2*n*n) + r**n * N*(H-K)/n
        defect = (r*H/n-N)**2 + 2*r*N*K/n
        require(2*lhs == r**(n-1)*(N*N-defect), "cut mismatch")
        curvature = [H/n]*n + [K-H]
        jump = -2*K/(n+1)
        before = K*K - sum(v*v for v in curvature)
        after = (-K)**2 - sum((v+jump)**2 for v in curvature)
        require(before == after, "normal constraint")
        count += 1
    # Two time sections. Equality of the time Cauchy bound for N proportional to r.
    z = (1**3 + 2**3) / F(2)
    T = z
    R = F(3, 2)
    require(z*z/T == z and z*z/R**3 > z, "time averaging")
    print(f"PASS {count} exact junction and square completions, time averaging")


def projection():
    # u and e span the electric 2-plane. Check the connection jump
    # both as a rotation of the normal frame and from a metric derivative.
    a, one, zero = F(5, 7), F(1), F(0)
    Y = [one,zero,zero,zero]
    dot = lambda x,y: sum(b*c for b,c in zip(x,y))
    count = 0
    for t,j in product(range(-3, 4),range(1, 6)):
        raw = [F(t,3),F(j,4),F(1,5)]
        d = 1+dot(raw,raw)
        nu = [2*b/d for b in raw]+[(2-d)/d]
        X = [nu[1],-nu[0],zero,zero]
        require(dot(nu,nu)==1 and dot(nu,X)==0, "normal and tangent")
        def dg(i,m,k):
            return 2*a*nu[i]*(int(m == k)-nu[m]*nu[k])
        vec = [sum(X[i]*Y[m]*(dg(i,m,k)+dg(m,i,k)-dg(k,i,m))/2
                   for i,m in product(range(4), repeat=2)) for k in range(4)]
        expected = [a*(dot(nu,Y)*x-dot(X,Y)*b) for x,b in zip(X,nu)]
        require(vec==expected and vec[2]==-a*nu[1]*nu[2]!=0, "tilted jump")
        count += 1
    print(f"PASS {count} rational tilted connection jumps from metric derivatives")


def maximize(fun, lo, hi):
    # Used on a compact interval with a unique interior maximum.
    for _ in range(120):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if fun(a) < fun(b):
            lo = a
        else:
            hi = b
    return fun((lo+hi)/2)


def rates():
    count = 0
    for D, phi, c in product(range(4, 13), (1.125, 1.5, 2.0), (0.84, 1.0, 1.15)):
        n, p = D-2, D-3
        # G=1, K_c/(beta Omega)=1. First use (8) and h'_c=phi.
        a, b, y = n+2/D, 1-2/D, (n+1)*phi
        t = (y + sqrt(y*y-4*a*b))/(2*a)
        x = t**(1/p)
        k = D*p/4
        qstar = (p/(n+1)*(x**(2*n)-x*x))**k
        B = 4*qstar*(t-1/t)/(D*(n+1))
        # Reverse optimization. At fixed t=R^p/q choose q directly in the
        # unreduced cost. The positive linear coefficient gives a finite interval.
        def best_at_t(t):
            gain = phi-(t+1/t)/2
            if gain <= 0:
                return 0.0
            q = (2*gain*t**((n+1)/p)/(c*(1+1/k)))**k
            return q*gain - c*q**(1+1/k)/(2*t**((n+1)/p))
        top = phi+sqrt(phi*phi-1)
        direct = maximize(best_at_t, 1/top, top)
        near(direct, B*c**(-k)/2, "independent two-variable maximum")
        count += 1
    print(f"PASS {count} reversed-order maximizations, D=4..12")
    # D=4, phi=3/2 and c=1. The quartic in x reduces to a quadratic in x^2.
    def h(q):
        x = sqrt((1+sqrt(1+12*q))/2)
        return q*(2*x+1/x)/3
    B = 2*maximize(lambda q: 1.5*q-h(q), 0, 50)
    split = maximize(lambda s: 3*s-h(s)-2*h(s/2), 0, 100)
    require(B < split < 1.5*B, "strict split bound")
    # A grid in the two nonnegative independent charges, with their sum on end 3.
    for i,j in product(range(101), repeat=2):
        a,b = i/10,j/10
        require(3*(a+b)-h(a)-h(b)-h(a+b) <= split+1e-10, "split grid")
    print(f"PASS D=4 phi=1.5 c=1 split/B={split/B:.10f}, 10201 grid pairs")


def negatives():
    # Each proposed bad inference must fail on the indicated data.
    def cut(r, H, N, K, c):
        return (r*H/2-N)**2 <= -r*N*K+(1-c)*N**2
    def gap(D, c):
        return 3*c**(-D*(D-3)/4) < 4-1e-12
    require(cut(2, F(7, 5), 1, 0, F(21, 25)) and gap(4, .84), "positive control")
    cases = {
        "ignore large cut mismatch": cut(2, 2, 1, 0, F(21, 25)),
        "reverse core sign": cut(2, 1, 1, F(1, 3), 1),
        "claim strict gap at equality": gap(4, .75),
        "reuse 4D margin in 5D": gap(5, .84),
        "replace T by R cubed": F(9, 2)**2/F(3, 2)**3 <= F(9, 2),
        "omit the 1/p in D=5": abs(-2*3/F(2)**3)*2**3 == 3,
        "three identical positive magnitudes on a spatial split":
            any(sum(signs) == 0 for signs in product((-1, 1), repeat=3)),
    }
    for label, accepted in cases.items():
        require(not accepted, label)
        print("REJECT", label)


if __name__ == "__main__":
    geometry()
    boundary()
    projection()
    rates()
    negatives()
    print("PASS local formulas only. No saddle, contour or official verdict computed.")
