"""Local algebra audit only. No numerical or machine proof of the analytic estimates."""
from fractions import Fraction as R

import sympy as S


def equal(left, right, name):
    defect = S.simplify(S.together(left - right))
    if defect != 0:
        raise ValueError(f"{name} has defect {defect}")


def require(value, name):
    if not value:
        raise ValueError(name)


def check(*, root_coeff=32, k_power=5, z_power=5, slope=8, pref=R(21, 256)):
    s, t, r, K, u, F, lam, D, M = S.symbols("s t r K u F lam D M", positive=True)
    c = 8 * 32**3
    T = 32 * K * lam
    a, b = root_coeff * K**2 * lam * (1-lam), 4 * K * (2*lam-1)
    h = a + b*t/4 - t**2/32
    equal(h.subs(t, T), 0, "first root")
    equal(h.diff(t).subs(t, T), -K, "incoming slope")
    equal((b/4)**2 + a/8, K**2, "axis discriminant")
    equal(K * S.Matrix([a,b]).jacobian([K,lam]).det(), 128*K**3, "orientation")
    # Substitute t=r^2 and then t=T*s into the original differential system.
    H = S.Function("H")
    radial = H(r**2).diff(r, 2) + H(r**2).diff(r)/r
    equal(radial, 4*(t*H(t).diff(t)).diff(t).subs(t,r**2), "radial Laplacian")
    eps = 1 / (8*K**k_power*T**3)
    equal(T/K*(F/K)/(8*T*s*(K*T*u)**3), eps*F/(s*u**3), "pressure scale")
    equal(T*K/(K*T*u), 1/u, "flux scale")
    equal(eps/(1-lam)**3, 1/(8*K**2*a**3), "end split")
    equal(eps, 1/(c*K**8*lam**3), "epsilon")
    U = (1-s)*(1-lam+lam*s)
    equal((s*U.diff(s)).diff(s), 2*lam-1-4*lam*s, "polynomial")
    prim = S.log((1-lam+lam*s)/(1-s)) - S.log(1-lam)
    equal(prim.diff(s), 1/U, "incoming flux primitive")
    d, e, sigma = S.symbols("d e sigma", positive=True)
    G = s-s**2+sigma*(d-1+sigma+(e-1+2*sigma)*S.log(s/sigma))
    equal(G.subs(s,sigma), d*sigma, "return height")
    equal(G.diff(s).subs(s,sigma), e, "return slope")
    equal((s*G.diff(s)).diff(s), 1-4*s, "return equation")
    Delta = eps*M
    equal(Delta*eps*F/(s*(u/Delta)**3), (F/M)*Delta**z_power/(s*u**3),
          "outgoing pressure power")
    N, J = S.symbols("N J", positive=True)
    alpha = 2*T/(32*N)
    equal((1+J)/(c*N**8*alpha**3), (1+J)*eps*(K/N)**5/8, "early reset")
    # The radial recurrence in the proposal uses W=4K and R^2~32K.
    equal(R(32*c,32**8), R(8, 16**5), "radius recurrence coefficient")
    x, I, k = S.symbols("x I k", real=True)
    L = 8*x+S.log(c)
    nf = x-S.log(L+I)
    xp = x+L-S.log(L+I)+k-S.log(c)
    amp = (xp+(nf+k)/7)/2/slope
    equal(amp, x/2+(nf+k)/14, "phase and reindexing")
    equal(S.Matrix([nf,amp]).jacobian([x,I]).det(), 1/(2*(L+I)),
          "middle determinant")
    # Check the *uncancelled* two derivatives independently.
    ld = 1-S.exp(-D)
    Ld = L + 3*S.log(ld)
    Id = D+S.log(2-ld)
    nd = x-S.log(Ld+Id)
    Q = Ld+k-S.log(c)
    equal(S.Matrix([nd,Q]).jacobian([x,D]).det(),
          Ld.diff(D)+8*Id.diff(D)/(Ld+Id), "positive-pressure determinant")
    Y, m = S.symbols("Y m", positive=True)
    equal(S.expand_log(S.log(32*m/Y**4)-S.Rational(8,3)*S.log(m*Y**(-S.Rational(3,2))),
                       force=True), S.log(32)-S.Rational(5,3)*S.log(m), "inner constant")
    # Derive the phase prefactor from the two leading derivatives.
    equal(1/(2*(8+R(8,3))*(R(1,2)+R(1,14))), pref, "inner phase coefficient")
    # Extremes of the linear-fractional return ratios occur at endpoints.
    for r0 in (R(1), R(8)):
        require(R(1,3) < r0/(1+r0) < R(3,2), "direct J")
        require(R(1,2) < (8+2*r0)/(3*(1+r0)) < 2, "direct sigma")
    for r0 in (R(1,3), R(3,2)):
        require(R(1,3) < 8/(9-r0) < R(3,2), "regular J")
        require(R(1,2) < (8-r0)/(9-r0) < 2, "regular sigma")


if __name__ == "__main__":
    check()
    print("PASS exact identities and scale inequalities")
    for mutation in (dict(root_coeff=16), dict(k_power=4), dict(z_power=4),
                     dict(slope=1), dict(pref=R(21,128))):
        try:
            check(**mutation)
        except ValueError as exc:
            print("REJECT", mutation, str(exc).split(" has defect")[0])
        else:
            raise RuntimeError(f"undetected mutation {mutation}")
    print("PASS 5 negative tests")
    print("Scope: symbolic checks only. The proof requires expert review.")
