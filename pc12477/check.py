"""Exact companion checks for proof.md. No network, random data, or file writes."""
from itertools import product
import sympy as S

R = S.Rational
w = (-1 + S.I*S.sqrt(3))/2
u = [S.Integer(1), w, S.expand(w**2)]
r, a, b, p, z, h = S.symbols("r a b p z h")
Y5, Y6, H, d5, d6, kappa = S.symbols("Y5 Y6 H d5 d6 kappa")


def zero(x, label):
    num = S.fraction(S.cancel(x))[0]
    if S.expand(num) != 0 and S.simplify(num) != 0:
        raise AssertionError(label)


def reject(x, label):
    try:
        zero(x, label)
    except AssertionError:
        print("REJECT", label)
        return
    raise AssertionError("mutation survived: " + label)


def shape():
    x, y, v, t = S.symbols("x y v t")
    A, C, D = x*v, y*t, (x-y)*(v-t)
    cayley = 2*(A*C+C*D+D*A)-A**2-C**2-D**2
    zero(cayley+(x*t-y*v)**2, "signed area")
    reject(cayley-(x*t-y*v)**2, "reversed signed area")
    lam = 1/(1+3/(1-w)**3)  # p_0 cubed in Section 8
    zero(sum(u), "centering")
    zero(sum(q**2 for q in u), "isotropy")
    for i, q in enumerate(u):
        diff = q-u[(i+1) % 3]
        zero(diff**6+27, "sixth powers")
        zero(lam+3*lam/diff**3-1, "critical wing eigenvalue")
        zero(lam/q**3-lam, "common spoke cubes")
    reject(lam+3*lam/(w-1)**3-1, "wrong wing edge sign")
    choices = []
    for s in product((-1, 1), repeat=3):
        value = S.expand(sum(q*e for q, e in zip(u, s)))
        choices.append(value)
        zero(value*(value**6-64), "signed column sum")
    good = 0
    for x, y in product(choices, repeat=2):
        if S.expand(x + S.I*y) == 0:
            if x != 0 or y != 0:
                raise AssertionError("unexpected cancellation")
            good += 1
    if good != 4:
        raise AssertionError("column counts")
    print("PASS signed area, sample Q, 64 sign pairs at r=1")


def triangle():
    # Scaled by K/L_5, hence the two near differences are K and -r*z*K.
    K = a*(1+r)+b*p
    d = 1+r*z
    f, g, o = b*p+a*r*d, -b*p*r*z-a*d, -a*(1-r*r*z)
    N = a*f+a*r*g+b*o
    zero(f-o-K, "spoke 45")
    zero(g-o+r*z*K, "spoke 46")
    zero(f-g-d*K, "pair 56")
    zero(K*f-b*p*(f-o)-a*r*(f-g), "row 5")
    zero(K*g-b*p*(g-o)-a*(g-f), "row 6")
    zero(N-a*b*(p-1)*(1-r*r*z), "moment")
    t = r*h
    rhs = 3*b*p*(1-t*r*z)+3*a*(r-t)*d+a*b*(p-1)*(1-r*r*z)*(1+t)
    zero(3*f+N+t*(3*g+N)-rhs, "cubic numerator")
    reject(3*f+N+t*(3*g+N-b*o)-rhs, "missing shared moment")
    # Work modulo h^2 + r. Check the projection before taking imaginary parts.
    proj = 3*b*(p/d)*(1+h)*(1-r*r*h*z)/(1+r)+3*a*r + a*b*(p-1)/d*(1-r*r*z)*(1-r+h)
    rational = S.cancel(rhs/((1-h)*d)-proj)
    zero(S.rem(S.fraction(rational)[0], h*h+r, h), "projected numerator")
    # Verify the hard sign identity with D=|d|, 2 Re(w)^2 = D+Re(d).
    D = S.symbols("D")
    u2 = (D+1-r/2)/2
    v2 = (D-1+r/2)/2
    zero(S.rem(1+r-3*r*u2+r*v2-D*(D-r), D*D-1+r-r*r, D),
         "phase identity")
    zero(1-r+r*r-(1+r)**2/4-3*(1-r)**2/4, "half-angle bound")
    # At y=sqrt(r), (1-y^2)y <= 2/(3 sqrt(3)).
    y = S.symbols("y")
    c = 1/S.sqrt(3)
    zero(2*c/3-y*(1-y*y)-(y-c)**2*(y+2*c), "sharp elementary bound")
    print("PASS both triangle rows, moment, projection and phase identities")


def jet():
    # Cross distance expansion at X_i = u_i+s*u_i^2,
    # Y_i-Y_4 = kappa*(u_i-s*u_i^2), X_5=1, X_6=-1/r.
    # Total degree <= 3, including the external tau.
    tau, s = S.symbols("tau s")
    Delta = a*(d5+r*d6)
    N = a*(Y5+r*Y6)+b*H
    cross = 0
    for q in u:
        for m, dl, X, Y in ((a, d5, 1, Y5), (a*r, d6, -1/r, Y6)):
            # Reciprocal square root of the ratio of cross squared distances.
            first = s*q
            second = -tau**2*((Y-H)*q**2+kappa*q/X)
            cross += m*q*dl*tau*(1-(first+second)/2+R(3, 8)*first**2)
    inertia = tau**3*Delta*(3*H+N)/2
    A = R(9, 8)*Delta
    B = (a*d5*(3*Y5+N)+a*r*d6*(3*Y6+N))/2
    zero(cross+inertia-A*tau*s*s-B*tau**3, "degree three jet")
    reject(cross+inertia-Delta*tau*s*s-B*tau**3, "A replaced by Delta")
    reject(cross-A*tau*s*s-B*tau**3, "omitted inertia term")
    print("PASS exact cubic jet for symbolic triangle data")


def nonreal():
    n = 0
    for sign, side, conj in product((-1, 1), repeat=3):
        zeta = w if conj == 1 else S.conjugate(w)
        alpha = sign*S.sqrt(2)*(-conj*S.I*zeta)
        zero(alpha**2-2*(1+zeta), "alpha squared")
        power = S.expand(alpha**3)
        zero(power**2+8, "alpha sixth")
        energy_cube = S.expand((2+power)**2/8)
        zero(S.im(energy_cube)**2-2, "non-real energy")
        numerator = 3*power*(1-side*S.I*zeta)+3*(1-side*S.I)*(1+zeta)
        numerator += (power-1)*(1-zeta)*(1+side*S.I)
        norm_square = S.expand(numerator*S.conjugate(numerator))
        if norm_square.is_positive is not True:
            raise AssertionError("non-real example")
        n += 1
    print("PASS", n, "non-real test cases (phase, square-root sign, cross sign)")


def linearization():
    # Variables (f1..3,g1..3,h0), first six rows for the two wing equations.
    # Use b*p_i^3=P on the constant vector and eigenvalue 1 on sum zero.
    P = S.symbols("P")
    ones = S.ones(3, 1)
    eye = S.eye(3)
    lap = eye+(P-1)*ones*ones.T/3
    top = (eye+lap/2).row_join(3*lap/2).row_join(-3*P*ones/2)
    bottom = (3*lap/2).row_join(eye+lap/2).row_join(-P*ones/2)
    spoke = ones.T.row_join(3*ones.T).row_join(S.Matrix([[-9]]))
    mat = top.col_join(bottom).col_join(spoke)
    for k in (1, 2):
        f = S.Matrix([S.expand(q**k) for q in u])
        for v in mat*(f.col_join(-f).col_join(S.zeros(1, 1))):
            zero(v, "kernel")
    # On constant modes the third row is divided by three.
    const = S.Matrix([[1+P/2, 3*P/2, -3*P/2],
                      [3*P/2, 1+P/2, -P/2], [1, 3, -3]])
    zero(const.det()+3, "no constant kernel")
    print("PASS Q kernel and parameter-independent constant-mode determinant")


def forces():
    # Differentiate the full 12-variable chart, then test (16) and translations.
    tau, C, B = S.symbols("tau C B", nonzero=True)
    q = S.symbols("x1 x2 x3 y1 y2 y3 y4 x5 x6 y5 y6 H")
    x1, x2, x3, y1, y2, y3, y4, x5, x6, y5, y6, H0 = q
    Z = S.Matrix([tau*y1, tau*y2, tau*y3, tau*y4,
                  x5/tau+tau*y4, x6/tau+tau*y4])
    W = S.Matrix([x1/tau+tau*H0, x2/tau+tau*H0, x3/tau+tau*H0,
                  tau*H0, tau*y5, tau*y6])
    M = S.diag(1, 1, 1, b, a, a*r)
    F, L = S.Matrix(S.symbols("f1:7")), S.Matrix(S.symbols("l1:7"))
    Jz, Jw = Z.jacobian(q), W.jacobian(q)
    grad2 = Jz.T*M*L + Jw.T*M*F
    expected = [F[i]/tau for i in range(3)] + [tau*L[i] for i in range(3)]
    expected += [tau*(b*L[3]+a*L[4]+a*r*L[5]), a*L[4]/tau,
                 a*r*L[5]/tau, tau*a*F[4], tau*a*r*F[5],
                 tau*(b*F[3]+sum(F[:3]))]
    for v in grad2-S.Matrix(expected):
        zero(v, "chart chain rule")
    zero(sum(grad2[3:7])-tau*sum(M*L), "Q translation")
    zero(sum(grad2[9:])-tau*sum(M*F), "D translation")
    S_Q = S.Matrix(u+[-x/C**2 for x in u]+[0]*6)
    S_D = S.Matrix([0]*7+[1, -1/r, -Y5, -Y6, -H])
    g2 = Jz.T*M*L*C*tau**2+Jw.T*M*F*tau**4/C
    qlead = sum(u[i]*(F[i]-L[i]) for i in range(3))/C
    zero(g2.dot(S_Q)-tau**3*qlead, "gauge Q")
    zero(S.expand(g2.dot(S_D)).coeff(tau, 1)-a*C*(L[4]-L[5]), "gauge D")
    zopt = [-B*C*S.conjugate(x)/2 for x in u]
    zero(sum(zopt), "centered optimizer")
    zero(sum(x*2*y for x, y in zip(u, zopt))+3*B*C, "optimal projection")
    zero(2*sum(S.conjugate(x)*x for x in u)-6, "dual norm squared")
    reject(sum(x*y for x, y in zip(u, zopt))+3*B*C, "dropped w residual in gauge")
    print("PASS full chain rule, translations, gauge projections, sharp witness")



if __name__ == "__main__":
    shape()
    triangle()
    jet()
    nonreal()
    linearization()
    forces()
    print("PASS all companion checks; six deliberate mutations rejected")
