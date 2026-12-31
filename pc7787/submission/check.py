"""Reproducibility checks for PC-7787. No downloads or file writes."""
from itertools import product
import sympy as sy
from mpmath import mp

F = sy.Rational


def verify(condition, detail):
    if not condition:
        raise ValueError(detail)


def reject(test, label):
    try:
        test()
    except ValueError:
        print("REJECT", label)
        return
    raise RuntimeError("negative control escaped: " + label)


def current():
    g, u2, r, c, z = sy.symbols("g u2 r c z", positive=True)
    radius = g + c*r**2
    loss = g*u2/(2*g**2 + u2)
    gx = radius - loss
    gp2 = u2*g*(2*radius - loss)/(2*g**2 + u2)
    verify(sy.cancel(gx**2 + gp2 - radius**2) == 0, "rotational completion")
    verify(sy.diff(gx, u2).subs(u2, 0) == -1/(2*g), "geometric term")
    # Arbitrary correlated shell samples. Only the symmetric density difference is used.
    a, x, h, t = sy.symbols("a x h t")
    wave = a*sy.cos(x)
    def curvature(expr):
        shifted = (expr.subs(r, z+wave) + expr.subs(r, z-wave))/2 - expr.subs(r, z)
        verify(sy.trigsimp(-sy.diff(sy.expand(shifted), x) - c*a**2*sy.sin(2*x)) == 0,
               "second harmonic")
    curvature(gx)
    # Lag kernel: tau y' + y = 1 with zero initial lag variation.
    f = t-h*(1-sy.exp(-t/h))
    verify(sy.simplify(h*sy.diff(f,t,2) + sy.diff(f,t) - 1) == 0 and
           f.subs(t,0) == sy.diff(f,t).subs(t,0) == 0, "memory")
    for d in (2, 3):
        normalization(d)
    reject(lambda: curvature(gx - c*r**2), "remove longitudinal density curvature")
    reject(lambda: curvature(gx + c*r**2*u2), "field-dependent curvature in this test")


def normalization(d, omit_velocity=False):
    """Power counting in the equal-field convention of JL."""
    k, mu, mx, gamma, S, kap, D = sy.symbols("k mu mx gamma S kap D", positive=True)
    tau = gamma/(mu*k**2)
    kx = k*sy.sqrt(mu/mx)
    U = sy.sqrt(k**(d-2)*D*S/(gamma*sy.sqrt(mu*mx)))
    R = U*sy.sqrt(gamma/kap)
    cs = sy.sqrt(kap*gamma)/(mu*k)
    verify(sy.simplify(tau*k*U/R-cs)==0 and
           sy.simplify(tau*k*kap*R/(gamma*U)-cs)==0, "acoustic normalization")
    verify(sy.simplify(S*D*k**(d-1)*kx/(tau*(mu*k**2*U)**2)-1)==0,
           "rescaled noise strength")
    delta = F(d-1, 40)
    chi, z, zeta = -13*delta, 1+13*delta, 1-delta
    c = z+chi-zeta
    v = 0 if omit_velocity else z-zeta
    K = 2*(z-1)
    verify(c == delta and c-K/2 == -12*delta and c-v == -13*delta,
           "kinetic and sound units")
    verify(13*v == 7*K and K-2*v < 0, "divergent linear coefficients")
    powers = (2*c+2*v-K, 2*c+v-K, 2*c+3*v-2*K, 2*c+4*v-2*K)
    verify(powers == tuple(delta*x for x in (4, -10, -8, 6)),
           "diagram and source-ratio powers")
    print("d=%d  tree(c,sqrtK,v)=%s  noise/local,fixed=%s  ratios/fixed,narrow=%s"
          % (d,(c,K/2,v),powers[:2],powers[2:]))


def exact_noise(drop_shift=False):
    """Cross Sylvester system, Jacobians in (5)-(7), local moment (4)."""
    i = sy.I
    a, ap, B, Bp, v, h, Q = sy.symbols('a ap B Bp v h Q', real=True)
    u = B+i*v*h
    w = Bp-i*v*(h-Q)
    # Solve by elimination using x=X11 and y=X22.
    den = (a*a*w+ap*ap*u)*(u+w)+(a*a-ap*ap)**2
    x = ((u+w)*u*w+a*a*u+ap*ap*w)/den
    y = a*ap*(u+w)/den
    X = sy.Matrix([[x, i*(ap*x-a*y)/w], [i*(ap*y-a*x)/u, y]])
    M = sy.Matrix([[0,i*a],[i*a,u]])
    MpH = sy.Matrix([[0,-i*ap],[-i*ap,w]])
    verify((M*X+X*MpH-sy.diag(1,0)).applyfunc(sy.cancel)==sy.zeros(2),
           "Sylvester residual")
    diag = x.subs({ap:a,Bp:B,Q:0})
    verify(sy.cancel(2*diag*B - 1 - (B**2+v**2*h**2)/a**2)==0,
           "frequency moment")
    L = sy.symbols("L", positive=True)
    J1 = 1/(2*sy.sqrt(L))
    J2 = -sy.diff(J1, L)
    J3 = -sy.diff(J2, L)/2
    verify(sy.simplify(J3-3/(16*L**F(5,2)))==0 and
           sy.simplify(J2-L*J3-1/(16*L**F(3,2)))==0, "h moment")
    t,K,r,P,R = sy.symbols('t K r P R', positive=True)
    om = K/(v*t)
    alpha, beta = r*r+R, (r-P)**2+R
    y1 = v*(h-K/(v*v*t)+alpha*t)
    y2 = v*(h-Q-K/(v*v*t)+beta*t)
    for A,H,U,Y in [(alpha,h,B,y1), (beta,h-Q,Bp,y2)]:
        raw = (K*A-om**2+v*H*om)**2+U**2*om**2
        verify(sy.cancel(raw-om**2*(Y**2+U**2))==0,"spectral denominator")
    verify(sy.cancel(-sy.diff(om,t)*K**2/om**4-v**3*t**2/K)==0, "frequency measure")
    ys = sy.Matrix([y1, y2])
    verify(sy.cancel(ys.jacobian([h,r]).det()+2*v**2*t*P)==0, "p Jacobian")
    verify(sy.cancel(ys.jacobian([h,t]).det()+v**2*(alpha-beta))==0, "slice Jacobian")
    t0 = -Q/(alpha-beta)
    h0 = -alpha*t0
    verify(sy.cancel(h0-(0 if drop_shift else Q)+beta*t0)==0, "double resonance")
    print("PASS density Sylvester identity, local integral, inverse frequency and Jacobians")


def cross_spectrum(alpha,beta,h,Q,m,v,K):
    """Integral of C C' over domega/(2 pi), with D_*=1."""
    B,Bp = m*alpha+h*h,m*beta+(h-Q)**2
    u,w = B+1j*v*h,Bp-1j*v*(h-Q)
    x = ((u+w)*u*w+K*(alpha*u+beta*w))/(
        K*(alpha*w+beta*u)*(u+w)+K**2*(alpha-beta)**2)
    return 2*mp.re(x)/(B*Bp)


def noise_diagnostics():
    # p = 3/2, P = 1/4, Q = 1/2. Both density lines lie in the band.
    alpha = mp.mpf(9)/4
    beta = mp.mpf(25)/16
    m,Q,h,v,K = map(mp.mpf, ("1.2","0.5","-0.6","2.7","3.5"))
    def C(a,H,z):
        return 2*K*a/((K*a-z*z+v*H*z)**2+(m*a+H*H)**2*z*z)
    direct = mp.quad(lambda z: C(alpha,h,z)*C(beta,h-Q,z),
                     [-mp.inf,-5,-2,0,2,5,mp.inf])/(2*mp.pi)
    verify(abs(direct-cross_spectrum(alpha,beta,h,Q,m,v,K))<mp.mpf("1e-24"),
           "shifted real-frequency integral")
    print("PASS direct frequency integral at P=1/4, Q=1/2")
    t0 = -Q/(alpha-beta)
    h0 = -alpha*t0
    def integrand0(a,t):
        return m*a+a**2*t**2
    G = alpha*beta*t0**2/(abs(alpha-beta)*integrand0(alpha,t0)*integrand0(beta,t0))
    # q=1/2, s=0 in (6), fixed transverse slice. Also check the origin against (4).
    def Fslice(q):
        def f(t):
            B0 = integrand0(alpha,t)
            return t*t/(B0*(q*q+4*B0*B0))
        return 4*alpha**2/mp.pi*mp.quad(f, [0,1,mp.inf])
    verify(abs(Fslice(0)-1/(16*alpha*(m*alpha)**mp.mpf("1.5")))<mp.mpf("1e-30"),
           "origin from shifted formula")
    F0 = Fslice(Q)
    # JL path v^13/K^7=1. Integrate the exact cross spectrum over h.
    for a0 in (4,32,256,1024):
        v = mp.mpf(a0)**7
        K = mp.mpf(a0)**13
        center = h0+K/(v*v*t0)
        cuts = sorted([-mp.inf,0,mp.inf]+[center+j/v for j in (-200,-20,0,20,200)])
        finite = mp.quad(lambda x:cross_spectrum(alpha,beta,x,Q,m,v,K),cuts)/(2*mp.pi)
        fixed_ratio = finite*K/(v*G)
        p2 = (mp.mpf("1.5")-1/v**2)**2
        narrow = mp.quad(lambda x:cross_spectrum(alpha,p2,x,Q/v,m,v,K),
                         [-mp.inf,-1,0,1,mp.inf])/(2*mp.pi)
        narrow_ratio = narrow*K/(v**2*F0)
        print("noise slice v=%d  fixed/limit=%s  narrow/limit=%s"
              % (int(v),mp.nstr(fixed_ratio,10),mp.nstr(narrow_ratio,10)))
    verify(abs(fixed_ratio-1)<mp.mpf("0.005") and abs(narrow_ratio-1)<mp.mpf("0.005"),
           "slice diagnostics")


def galerkintest(d, wrong_gradient=False):
    """Periodic Fourier/Euler test over Gaussian rationals. Exact first variations."""
    G = sy.QQ_I
    N = tuple(product(range(-2,3), *([range(-1,2)]*(d-1))))
    pairs = {k: [] for k in N}
    for p,q in product(N,repeat=2):
        k = tuple(x+y for x,y in zip(p,q))
        if k in pairs:
            pairs[k].append((p,q))
    zero, I, dt = G(0), G(0,1), G(1)/G(16)
    def wave(n):
        return (n,)+(0,)*(d-1)
    def mul(a,b):
        return {k:sum((a[p]*b[q] for p,q in pairs[k]),zero) for k in N}
    def D(a,i):
        return {k:I*G(k[i])*a[k] for k in N}
    def div(U):
        return {k:sum((I*G(k[j])*a[k] for j,a in enumerate(U,1)),zero) for k in N}
    def adv(U,b):
        terms = [mul(a,D(b,j)) for j,a in enumerate(U,1)]
        return {k:sum((a[k] for a in terms),zero) for k in N}
    def kick(k,j,t):
        # Fixed test increments with conjugate symmetry. No stochastic sampling claim.
        return G((sum(x*x for x in k)+2*j+t)%5-2,
                 sum((i+t+j)*x for i,x in enumerate(k,1)))/G(12)
    steps = 3
    def run(sign):
        U = [{k:kick(k,j,0) for k in N} for j in range(1,d)]
        r = {k:kick(k,d,1) if any(k) else zero for k in N}
        for n in (-1,1):
            r[wave(n)] += G(sign)
        dr = dict.fromkeys(N,zero)
        V = [dr.copy() for _ in U]
        for t in range(1,steps+1):
            r2 = mul(r,r)
            squares = [mul(a,a) for a in U]
            flux = {k:G(3)*r2[k]-sum((a[k] for a in squares),zero)/G(2) for k in N}
            du,dv,dx = div(U),div(V),D(flux,0)
            rn = {k:r[k]-dt*du[k] for k in N}
            drn = {k:dr[k]-dt*(dv[k]+dx[k]) for k in N}
            Un,Vn = [],[]
            for j,(u,w) in enumerate(zip(U,V),1):
                a,da,db = adv(U,u),adv(U,w),adv(V,u)
                new,variation = {},{}
                for k in N:
                    linear = G(sum(x*x for x in k),2*k[0])
                    grad = I*G(k[j]+(k[0] if wrong_gradient else 0))
                    new[k] = u[k]+dt*(kick(k,j,t)-linear*u[k]-a[k]-grad*r[k])
                    variation[k] = w[k]-dt*(linear*w[k]+da[k]+db[k]+grad*(dr[k]+r2[k]))
                Un.append(new)
                Vn.append(variation)
            U,V,r,dr = Un,Vn,rn,drn
            verify(r[wave(0)]==dr[wave(0)]==zero, "mass conservation")
        verify(any(v for k,v in dr.items() if any(k[1:])) and
               any(v for w in V for v in w.values()), "inactive coupled variation")
        return dr
    plus,minus,base = map(run,(1,-1,0))
    for n in range(-2,3):
        k = wave(n)
        half = (plus[k]+minus[k])/G(2)-base[k]
        target = -I*G(3*n*steps)*dt if abs(n)==2 else zero
        verify(half==target, "Galerkin harmonic")
    print("PASS d=%d  %d modes, axial identity in coupled periodic variation, zero mass drift" % (d,len(N)))

def tensors(flip=False):
    # Eq. (58) as two real brackets at q_perp=0, h_perp=e_0.
    # In this basis both projectors are diagonal. m=n and k=l.
    a,b,c = sy.symbols("a b c")
    def delta(i,j):
        return int(i == j)
    def h(i):
        return delta(i,0)
    for n in (1, 2, 3):
        for i,j in product(range(n), repeat=2):
            parts = dict.fromkeys(("LL", "LT", "TL", "TT"), 0)
            for m,k in product(range(n), repeat=2):
                p = a*(-h(m)*delta(i,k)+h(k)*delta(i,m)) + \
                    b*(-h(k)*delta(i,m)+h(m)*delta(i,k))
                q = -a*h(j)*delta(k,m)-b*h(m)*delta(k,j) + \
                    (1 if flip else -1)*c*h(k)*delta(m,j)
                parts[("T" if m else "L")+("T" if k else "L")] += p*q
            proj = delta(i,j)-h(i)*h(j)
            want = dict(LL=0, TT=0, LT=proj*(a-b)*b, TL=-proj*(a-b)*c)
            for key in parts:
                verify(sy.expand(parts[key]-want[key]) == 0, "tensor " + key)
    print("PASS real-bracket contraction, including rank one")


def fixed(omit_ratio=False):
    # d=3, use sqrt(m) as a coordinate. R absorbs the positive integral constant.
    x,a,b,s,t,R = variables = sy.symbols("x a b s t R")
    M = x**3
    P = s*(3*M + 5*(1+b)*a - 3*a**2)/(128*M)
    X = s*(1-a)*(a-b)*R
    D = (2-5*P-X)/4
    dm = -P*x**2 + s*(4*(1+b)**2 + 46*(1+b)*a - 6*a**2 +
                       M*(10 + 32*b*a + 4*(b+8*a)))/(256*M)
    da = -t*(F(1,2) + 4*b + (1+b+9*a)/(2*M))/32
    db = -t*(1+b + (2*(1+b))/(2*M))/8
    dt = t*(1 - 3*P/2 - X/2) - t**2*(1+1/M)/2
    dR = R*(-1+15*P/2-13*X/2)/3
    flow = sy.Matrix([dm/(2*x), da, db, 2*s*D, dt, 0 if omit_ratio else dR])
    fp = dict(zip(variables, [1, F(7,9), -1, F(189,5), F(7,20), F(15,896)]))
    verify(P.subs(fp)==F(7,20) and X.subs(fp)==F(1,4), "anomalous dimensions")
    verify(flow.subs(fp)==sy.zeros(6,1), "fixed point residual")
    J = flow.jacobian(variables).subs(fp)
    w = sy.Symbol("w")
    rates = [F(7,80), F(7,20), F(63,1280), F(7,8), F(2,3), F(7,20)]
    verify(sy.expand(J.charpoly(w).as_expr()-sy.prod(w+r for r in rates))==0,
           "characteristic polynomial")
    print("PASS d=3 current-free system, equilibrium and charpoly =", sy.factor(J.charpoly(w).as_expr()))


def frequencies():
    # Direct integrations over real frequency, with h the transverse propagator's
    # parallel wave number and Q-h the longitudinal one's in both assignments.
    v, K, m, h, Q = map(mp.mpf, ("2.25","4.6","1.7","0.8","-0.35"))
    A, B = 1+h*h, m+(Q-h)**2
    def T(w):
        return 1/(A+1j*(v*h-w))
    def L(w):
        return 0 if not w else 1/(B+1j*(v*(Q-h)-w+K/w))
    Z = A+B+1j*v*Q+K/(A+1j*v*h)
    for name,fn,den in (("TL",lambda w: abs(T(w))**2*L(-w),A),
                        ("LT",lambda w: abs(L(-w))**2*T(w),B)):
        val = mp.quad(fn, [-mp.inf,-5,-1,0,1,4,mp.inf])/(2*mp.pi)
        verify(abs(2*den*Z*val-1)<mp.mpf("1e-25"), "frequency " + name)
        reject(lambda: verify(abs(2*den*Z.conjugate()*val-1)<mp.mpf("1e-25"), name),
               name+" conjugated denominator")
    print("PASS both real-frequency integrals")


def shell():
    # J includes both signs of h. J has no Fourier measure prefactor.
    J = -mp.sqrt(3)*mp.beta(mp.mpf(2)/3,mp.mpf(7)/3)/(3*mp.root(4,3))
    value = mp.quad(lambda y: 2*mp.re(y/(2*y**3-1j)**3), [0,1,mp.inf])
    verify(abs(value-J)<mp.mpf("1e-26") and J < 0, "Mellin integral")
    print("J =", mp.nstr(J,14))
    # Check exact derivative of (b/B-c/A)/Z with b=7/9, c=-1, m != 1.
    b, c, m = mp.mpf(7)/9, -1, mp.mpf("1.6")
    for H in map(mp.mpf, (8,32,128)):
        v = H**mp.mpf("3.5")
        K = v*H**3
        def d2(h):
            A, B = 1+h*h, m+h*h
            Z = A+B+K/(A+1j*v*h)
            P = -2*h+1j*v
            W = b/B-c/A
            W1 = 2*b*h/B**2
            W2 = b*(8*h*h/B**3-2/B**2)
            return mp.re(W2/Z - (2*W1*P+2*W)/Z**2 + 2*W*P**2/Z**3)
        ratio = mp.quad(d2, [0,1/v,1,H/2,H,2*H,mp.inf])/(-(b-c)*J)
        print("H=%3d  finite-shell / leading term = %s" % (H,mp.nstr(ratio,12)))
    verify(abs(ratio-1)<mp.mpf("0.002"), "large shell diagnostic")


if __name__ == "__main__":
    mp.dps = 38
    current()
    reject(lambda: normalization(3, True), "omit diverging advection in coefficient ratios")
    exact_noise()
    reject(lambda: exact_noise(True), "omit external shift in second density line")
    noise_diagnostics()
    galerkintest(2)
    galerkintest(3)
    reject(lambda: galerkintest(2, True), "leak axial gradient into transverse pressure")
    tensors()
    reject(lambda: tensors(True), "reverse lambda3 sign in second bracket")
    fixed()
    reject(lambda: fixed(True), "freeze running advection/compressibility ratio")
    frequencies()
    shell()
    print("PASS all checks (numerical diagnostics do not certify the limits)")
