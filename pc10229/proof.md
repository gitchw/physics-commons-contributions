# Jet-preserving approximation on a fixed complex polydisk for Hamiltonians linear in angular momenta on each energy level

A partial answer to [Physics Commons PC-10229](https://openrsi.foundation/openrsi-physics/commons/p/PC-010229/).

Consider this four-degree-of-freedom polynomial, with $\alpha=1$ or $\sqrt 2$,

$$
 J_j=x_jp_{y_j}-y_jp_{x_j},\quad r_j=x_j^2+y_j^2,\quad
 b=c(x_1+x_2),\quad H=(1-b)[J_1+(\alpha+r_1)J_2].
$$

For every prescribed closed complex polydisk $D$ centered at zero take $c>0$ with $\beta=\sup_D |b|<1$. There is **no** complete commuting family of independent real analytic first integrals of $H$ near zero. Yet for every integer $N\ge1$ the Hamiltonian

$$
 K_N=\frac{H}{1-b^{N+1}},\qquad
 \|K_N-H\|_D\le\|H\|_D\frac{\beta^{N+1}}{1-\beta^{N+1}}
$$

is exactly integrable with the same Taylor jet through degree $N+2$. A full commuting family extends holomorphically to a neighborhood of $D$. Section 5 proves these claims and computes the shrinking radius of a particular normalized rotation generator when $\alpha=1$.

The general construction truncates the equation defining the energy in the original configuration coordinates. Multiplying first integrals by conserved factors removes the finite set of possible poles. This preserves the jet even at exact resonances.

## 1. The class and the results

Let $d=2n+s$, with $n\ge1$ and $s\ge0$. For each configuration plane $q_j=(x_j,y_j)$ take two conjugate momenta $p_j$ and the functions $r_j,J_j$ above. The remaining canonical pairs $(u_l,v_l)$ have actions $A_l=(u_l^2+v_l^2)/2$. Write $z=(q,p,u,v)$. Squares are holomorphic squares. We use $\dot f=\{f,H\}$ with $\{x_j,p_{x_j}\}=1$ and similarly for the other pairs.

Subtract the constant $H(0)$. Consider a branch $E=H(z)$ of the energy equation

$$
 G(z,E)=\Omega(r,A,E)\cdot J+U(q,A,E)=0. \tag{1}
$$

All data are real on the real slice and holomorphic on the specified neighborhoods, with conjugation symmetry. Assume the following.

1. The branch $H$ is holomorphic on a neighborhood of the **given** $D$. The coefficient $\Omega$ is holomorphic near the compact image $(r,A,H)(D)$, and $G_E$ never vanishes on the graph over $D$.
2. The function $U$ is holomorphic on a neighborhood of $D_q\times C$, where $D_q$ is the projection of $D$ onto the configuration planes and $C=(A,H)(D)$.
3. Give $q$ weight one and $A,E$ weight two. The expansion at zero satisfies

$$
 \Omega(0)=\omega,\qquad U=\nu\cdot A-E+O_{\mathrm{wt}}(3),
 \qquad \omega_j\ne0,\quad \nu_l\ne0. \tag{2}
$$

There are no restrictions on signs or integer relations. The quadratic part is

$$
 H_2=\omega\cdot J+\nu\cdot A.
$$

Indeed (2) gives zero linear part and then this quadratic term by substitution. Each planar block rotates both configuration and momentum with angular velocity $\omega_j$, and each extra pair is a harmonic oscillator. The linearization is diagonalizable with nonzero purely imaginary eigenvalues even for matching speeds. Each planar block is indefinite with a repeated pair of eigenvalues, so the full system is resonant even when the entries of $\omega$ are rationally independent.

A useful explicit subclass is

$$
 H=\frac{\Omega(r,A)\cdot J+V(q,A)}{W(q,A)},\qquad
 W(0)=1,\qquad V=\nu\cdot A+O_{\mathrm{wt}}(3). \tag{3}
$$

Here it suffices to take $\Omega$ holomorphic near $(r,A)(D)$ and $V,W$ holomorphic near $D_q\times A(D)$ with $W$ zero-free there. Indeed $U=V-EW$. For $s=0$ and $W=1$, any potential of order at least three holomorphic near the configuration polydisk is allowed.

**Theorem 1 (density).** Given (1)–(2) with the stated domain hypotheses, for every $\varepsilon>0$ and every finite order $h$ there exists a real analytic $K$ with the same Taylor jet through $\max(h,2)$ and $\sup_D |K-H|<\varepsilon$. There are $d$ real analytic first integrals in involution including $K$, independent on a dense open subset of a real neighborhood of zero. They all extend holomorphically to a neighborhood of $D$.

To state a local obstruction, write $L_j f=\{f,J_j\}$. Use independent complex coordinates $\xi_j=x_j+i y_j,\ \eta_j=x_j-i y_j$. A monomial $\xi^a\eta^b$ has angular weight $k=a-b$ and $L_j$ acts by $ik_j$. Write $U_k$ for the corresponding weight part of $U$, with $A,E$ fixed. These are germ decompositions on a small rotation-invariant neighborhood. The polydisk $D$ need not be rotation invariant.

**Theorem 2 (local obstruction and a criterion).** Under just the germ hypotheses of (1)–(2), local analytic Liouville integrability implies joint convergence in $(q,A,E)$ of the formal series

$$
 S=\sum_{k\cdot\omega\ne0}\frac{U_k}{i\,k\cdot\Omega(r,A,E)}. \tag{4}
$$

If the nonzero weights present in $U$ with $k\cdot\omega=0$ span a space of dimension at most one, the converse holds as well. In particular this is an equivalence for **any two base planes** and for any number of rationally independent base speeds. Separate convergence of each summand on its own neighborhood is insufficient.

Section 6 gives a family in which local integrability is dense and meagre. The density proof itself needs no normalization theorem.

## 2. Finite angular support, including exact resonances

First work with germs. In this section suppose $U$ has only finitely many angular weights. For each weight present set $d_k=k\cdot\Omega$. Separate weights with $d_k$ identically zero as a germ from the others. This distinction is important when $d_k(0)=0$. Let $U_{*}$ be the sum over identically zero divisors, including weight zero if present, and put

$$
 P=\prod_{d_k\not\equiv0}d_k,\qquad
 F=\sum_{d_k\not\equiv0}\frac{U_k}{i\,d_k}.
$$

The empty product is one. Each product or sum here ranges over the finite support. The function $F$ is meromorphic. Pairing opposite weights shows it is real on the real slice away from its poles. At fixed $E$, the identities $L_j r_i=0$ imply $\Omega\cdot L F=U-U_{*}$. Thus with $B=J+L F$ one has

$$
 G=\Omega\cdot B+U_{*},\qquad
 \{B_i,B_j\}=-L_i L_j F+L_j L_i F=0. \tag{5}
$$

The functions of $(q,A,E)$ commute at fixed $E$ and $B$ commutes with $r,A$.

Let $V_{*}$ be the real span of the nonzero weights in $U_{*}$, with dimension $t$. Choose a basis $k^1,\ldots,k^t$ among these integer vectors. The space $V_{*}^\perp$ contains $\omega$ and all real values of $\Omega$ locally. Complete $\omega$ to a basis of it by $a^1,\ldots,a^{n-t-1}$. For each $k^b$ define

$$
 M_b=\frac{\xi^{(k^b)_+}\eta^{(k^b)_-}
              +\eta^{(k^b)_+}\xi^{(k^b)_-}}{2},
 \qquad k=k_+-k_-,
$$

where the positive and negative parts are componentwise. For $a\in V_{*}^\perp$, $a\cdot L$ annihilates $U_{*}$ and every $M_b$. Also $\Omega\cdot L M_b=0$. By (5), the functions

$$
 r,\quad A,\quad (M_b)_{b=1}^t,\quad
 (P\,a^j\cdot B)_{j=1}^{n-t-1}
$$

commute with one another and with $G$ at fixed $E$. In particular $P$ commutes with all of them and with $G$. Each displayed function is holomorphic, since $P L F$ is a finite sum with the relevant factor removed from $P$. These identities, proved off the divisor, extend across it.

Now substitute $E=H(z)$. For any such function $f$ one has

$$
 \{f(z,H(z)),H\}=-\left.\frac{\{f,G\}_{E\ \mathrm{fixed}}}{G_E}\right|_{E=H}=0.
$$

The chain-rule correction terms between two substituted functions vanish by the same identity. This is the energy-parameter substitution used in the generalized Stäckel transform, cf. [Sergyeyev and Błaszak, Proposition 1](https://arxiv.org/pdf/0706.1473v4). We check rank directly at the required energy level. The family is

$$
 r,\quad A,\quad (M_b)_{b=1}^t,\quad
 \big((P\,a^j\cdot B)(z,H)\big)_{j=1}^{n-t-1},\quad H. \tag{6}
$$

The product $P(r,A,H)$ is a nonzero germ. Indeed $(r,A,H)$ is a submersion arbitrarily near zero where the configuration vectors and oscillator pairs are all nonzero. The differentials of $r,A$ are independent there and $H$ has a nonzero momentum derivative by (1) and $\Omega(0)=\omega$. Hence a nonzero analytic germ in $(r,A,E)$ cannot vanish identically after substitution, by the open mapping property at such regular points and analytic continuation.

At fixed $q,u,v$ with each $q_j\ne0$ the momentum variations can realize arbitrary $\delta J$. They give $\delta H=-\Omega\cdot\delta J/G_E$. On their kernel $\delta H=0$, the variations of the scaled integrals are $P\,a^j\cdot\delta J$. These are independent when $P\ne0$, since the $a^j$ together with $\Omega$ remain independent near zero. This accounts for $n-t$ independent differentials including $dH$. The remaining functions $r,A,M_b$ do not involve the momenta. In real polar coordinates on each punctured plane the $M_b$ are nonzero radial factors times $\cos(k^b\cdot\theta)$. Their angle derivatives have rank $t$ where all the corresponding sines are nonzero. The radial and oscillator action differentials supply the other $n+s$ directions at generic points. The combined rank is $2n+s$ on a dense open subset of a connected real neighborhood.

If $U$ is a polynomial in $q$ with holomorphic coefficients in $A,E$, each weight projection is itself such a polynomial. Provided the data are defined near the graph over $D$, (6) then extends holomorphically there. Identities of germs used in selecting weights or clearing denominators persist on a connected neighborhood of the graph by the identity theorem. This last extension uses the polynomial dependence in the original coordinates, without evaluating any rotated point outside the domain.

## 3. Proof of Theorem 1 on the original domain

Choose a slightly larger closed polydisk $D'$ with $D\subset\operatorname{int}D'$. By compactness we may choose $\delta>0$ so that the data remain holomorphic on neighborhoods of all required arguments for $z\in D'$ and $|E-H(z)|\le\delta$. Condition 2 allows a common coordinatewise enlargement even of $D'_q$ in the domain of $U$ for all these $(A(z),E)$. Factor on this tube

$$
 G(z,E)=(E-H(z))g(z,E).
$$

On the graph $g=G_E$. Taking $D'$ sufficiently close to $D$ and $\delta$ sufficiently small ensures $|g|\ge m>0$ throughout the tube.

Let $U^{[N]}$ retain terms through total degree $N$ in its Taylor expansion in $q$ alone, in the original Cartesian variables. The polydisk Cauchy estimates give uniform convergence on the tube by the common enlargement. Put

$$
 G_N=\Omega\cdot J+U^{[N]},\qquad e_N=\sup_{\mathrm{tube}}|G_N-G|.
$$

When $e_N<m\delta$, Rouché's theorem on each circle $|E-H(z)|=\delta$ gives exactly one zero of $G_N$ inside, counting multiplicity. This simple root $K_N(z)$ varies holomorphically on $\operatorname{int}D'$ by the implicit function theorem and uniqueness, and respects complex conjugation. In particular

$$
 (K_N-H)g(z,K_N)=(G-G_N)(z,K_N),\qquad
 \|K_N-H\|_D\le e_N/m.
$$

The right side of the first equation vanishes through degree $N$ in $z$ since every omitted term already has $q$-degree at least $N+1$. Choose $N\ge\max(h,2)$ large enough for the bound to be strictly below $\varepsilon$. The equilibrium and its full linearization are unchanged. Applying Section 2 to $G_N,K_N$ gives (6) and the asserted extensions. Restoring the subtracted constant completes the proof. There is no estimate on reciprocal frequency divisors in this approximation.

## 4. Proof of Theorem 2

### 4.1 Sufficiency under the stated span condition

Assume (4) converges. The terms with $k\cdot\omega\ne0$ are handled by $S$ itself in (5). If there is a nonzero resonant weight, all resonant weights present are multiples of a primitive integer vector $k^0$ under the span condition. Write $\Delta=k^0\cdot\Omega$. If $\Delta$ vanishes identically, leave all these terms in $U_{*}$. Otherwise add to $S$ the meromorphic germ

$$
 \frac{1}{\Delta}\sum_{m\ne0}\frac{U_{mk^0}}{i m}.
$$

Its numerator converges by absolute convergence of the original series on a small polydisk in $\xi,\eta,A,E$. Only weight zero is then left in $U_{*}$. Use $P=\Delta$ in this last case and $P=1$ otherwise. Equations (5)–(6) and the same rank argument apply since $P L F$ is analytic in each case.

### 4.2 A formal canonical interpolation for necessity

In the rest of Section 4 we impose no span condition. Write $U^{\mathrm{res}}$ for the sum of weights with $k\cdot\omega=0$, and $R=U-U^{\mathrm{res}}$. Formula (4) is well defined formally, since each divisor used there has nonzero constant term and only finitely many angular weights contribute at any finite Taylor order. It has weighted order at least three, and $\Omega\cdot L S=R$.

For $0\le t\le1$ define

$$
 G_t=\Omega\cdot J+U^{\mathrm{res}}+tR,\quad G_t(z,H_t)=0,\quad
 B_t=J+t L S.
$$

Here $H_t$ is the unique formal branch vanishing at zero. For every real vector $a$ annihilating all $k$ with $k\cdot\omega=0$ set

$$
 F_t=S(q,A,H_t),\qquad T_{a,t}=a\cdot B_t(z,H_t).
$$

The fixed-parameter calculation (5) gives $\{a\cdot B_t,G_t\}=0$, since $a\cdot L$ kills $U^{\mathrm{res}}$. Hence $\{T_{a,t},H_t\}=0$. The transport identities are

$$
 \partial_t H_t=-\left.\frac{R}{(G_t)_E}\right|_{E=H_t}=\{F_t,H_t\},
 \qquad
 \partial_t T_{a,t}=\{F_t,T_{a,t}\}. \tag{7}
$$

Indeed $\{S,G_t\}=R$ and $\{S,a\cdot B_t\}=a\cdot L S$ at fixed $E$. In the second bracket in (7) the chain rule adds just $(a\cdot B_t)_E\,\partial_t H_t$ at $H_t$, since $T_{a,t}$ commutes with $H_t$. The $r,A$ are fixed under this transport.

The derivation $\{F_t,\cdot\}$ raises ordinary order by at least one. Its evolution from the identity exists degree by degree, preserving products and Poisson brackets by the product rule and Jacobi identity. It is therefore pullback by a formal symplectic map tangent to the identity. By (7) its time-one operator sends

$$
 (H_0,a\cdot J,A)\ \longmapsto\ (H,T_a,A),\qquad
 T_a=a\cdot J+(a\cdot L S)(q,A,H).
$$

Here $H_0$ is the branch for $t=0$. It commutes with the quadratic part $H_2$ since every term of $G_0$ does at fixed energy. This gives a formal Birkhoff normalization in the pullback direction.

### 4.3 Why the transported rotations must converge

Assume $H$ has the analytic integrals in the question. By [Zung, Theorem 1.1, p. 142](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n1-p04.pdf), an analytically integrable Hamiltonian at an equilibrium admits a convergent Birkhoff normalization, including in the resonant case. Thus an analytic symplectic pullback sends some Hamiltonian $M$ commuting with $H_2$ to $H$. We can arrange identity linear part by absorbing the linear symplectic map into $M$, as the quadratic part transforms by that map and is semisimple.

On the finite-dimensional algebra of complex Taylor jets through degree $b$ at zero, $D_P f=\{f,P\}$ is well defined for $P$ with no linear term. In either normalized system, taking $M$ or $H_0$, the decomposition is of the form

$$
 D_M=D_{H_2}+D_{M-H_2}.
$$

These summands commute. The first is diagonalizable, the second nilpotent since it raises degree. Thus the generalized eigenspaces of $D_M$ are exactly the eigenspaces of $D_{H_2}$ with the same eigenvalue labels.

Choose a rational basis of the rational span of the entries of $\omega,\nu$. For each coordinate functional $\lambda$ in this basis put

$$
 a_j=\lambda(\omega_j),\qquad
 C_\lambda=a\cdot J+\sum_l\lambda(\nu_l)A_l.
$$

Then $a\cdot k=0$ whenever $\omega\cdot k=0$. On each $D_{H_2}$-eigenspace with eigenvalue $i\sigma$, the operator $D_{C_\lambda}$ is scalar multiplication by $i\lambda(\sigma)$. Indeed a simultaneous monomial eigenbasis for the commuting rotations on configuration, momenta and oscillator pairs gives $\sigma$ as an integer combination of their signed frequencies and uses precisely the same weights for $C_\lambda$.

Pulling back to the original variables, the transported derivation acts by this scalar on each generalized eigenspace of $D_H$. This description is intrinsic on every jet algebra. In particular the analytic and formal pullbacks of $C_\lambda$ give identical derivations to all orders. Their Hamiltonians agree since applying the derivations to the coordinate functions recovers all first derivatives and the constants are zero. As the formal pullback is $T_a+\sum_l\lambda(\nu_l)A_l$, each such $T_a$ converges.

### 4.4 Recovering the independent energy variable

Let $Q(q,A,E)$ be any formal series for which $Q(q,A(z),H(z))$ converges. Decompose it into weighted homogeneous polynomials $Q_m$ with the weights in (2). For complex parameters $(w,\gamma,e)$ near a point with $w_{1,x}=1$ and all $\gamma_l=1$, set

$$
 q=\tau w,\qquad (u_l,v_l)=(\tau\sqrt{2\gamma_l},0),\qquad
 p_{y_1}=\tau Y
$$

and set all other planar momenta to zero. Choose local square roots. The equation $H(z)/\tau^2=e$ extends analytically to $\tau=0$, where its left side is $\omega_1 w_{1,x}Y+\nu\cdot\gamma$. It has a local holomorphic solution $Y(\tau,w,\gamma,e)$ near $\tau=0$ and any chosen central $e$. This gives a section with $A=\tau^2\gamma$, $H=\tau^2e$ and $z=O(\tau)$ uniformly on a smaller product polydisk.

The convergent composite on the section has Taylor coefficients in $\tau$ equal to $Q_m(w,\gamma,e)$ by formal substitution. Cauchy estimates bound these by $C B^m$ on a common open polydisk around the chosen point. Each polynomial has ordinary degree at most $m$. Expanding at the center of a smaller polydisk, Cauchy estimates bound its centered coefficients exponentially in $m$. Translating the polynomial back to zero costs at most another exponential by the binomial theorem in a fixed number of variables. Thus the coefficients of $Q_m$ at zero grow at most exponentially in $m$, which implies convergence of $Q$ in a sufficiently small weighted polydisk.

Apply this to $Q=a\cdot L S$ using $T_a-a\cdot J$ for the finitely many coordinate functionals above. There is a common positive integer denominator $D_0$ of their rational entries $\lambda(\omega_j)$. For each angular weight $k$ in (4), at least one $|a\cdot k|=|\lambda(\omega\cdot k)|$ is at least $1/D_0$. Recover each coefficient of $S$ from that of the corresponding $a\cdot L S$ by division by $i\,a\cdot k$. The same exponential bound up to a fixed factor proves convergence of (4).

## 5. Nonintegrable quintics and their rational approximants

For the example at the start take $n=2$, $s=0$, $\Omega=(1,\alpha+r_1)$ and $U=-E W$ with $W=(1-b)^{-1}$. Replacing $W$ by $W_N=\sum_{j=0}^N b^j$ gives exactly $K_N$. Since $|b|\le\beta<1$ on $D$, both $W$ and $W_N$ are holomorphic and zero-free nearby. Section 2 applies to $W_N$. The error formula follows by subtracting $H$ and using $|1-b^{N+1}|\ge1-\beta^{N+1}$. The difference has order at least $N+3$.

For clarity, an explicit commuting family for $K_N$ is $r_1,r_2,K_N,I_N$. With $\mathcal K_N$ the set of nonzero weights in $W_N$, put $d_k=k_1+k_2(\alpha+r_1)$ and define

$
 I_N=J_1\prod_{k\in\mathcal K_N} d_k
 -K_N\sum_{k\in\mathcal K_N} k_1(W_N)_k
       \prod_{j\in\mathcal K_N\setminus\{k\}} d_j .
$

This is (6) with $a^1=(1,0)$, since no nonzero weight gives an identically zero divisor here. Its momentum derivative along $\delta K_N=0$ is $\delta J_1$ times the displayed product. Hence rank is four at generic points even when several factors vanish at zero.

### 5.1 No analytic Liouville family for the target

For each positive integer $m$ take $p=\lfloor m\alpha\rfloor+1$, $k=(p,-m)$, and $\delta_m=p/m-\alpha$. Then $0<\delta_m\le1/m$, $k\cdot\omega\ne0$ and $k\cdot\Omega=m(\delta_m-r_1)$. If (4) converged, on a common small rotation-invariant neighborhood the weight components would satisfy

$$
 i\,m(\delta_m-r_1) S_k=-E W_k.
$$

Indeed the identity holds coefficientwise, and both sides would be analytic on that same neighborhood for every $m$. At $x_1=x_2=\sqrt{\delta_m}$, $y_1=y_2=0$, all four $\xi_j,\eta_j$ are positive. In the geometric expansion of $W$ in these variables all coefficients are nonnegative, and the term $b^{p+m}$ contains $\xi_1^p\eta_2^m$ with positive coefficient. Thus $W_k>0$ there for large $m$. With $E=\delta_m$ the left side vanishes and the right side does not. By Theorem 2 no local analytic Liouville family exists. This argument works for every $\alpha>0$, including the fully commensurate case $\alpha=1$.

### 5.2 An exact normalization radius at equal speeds

Take $\alpha=1$, $N\ge3$, $M=\lfloor(N+1)/2\rfloor$ and $\rho_N=(2M)^{-1/2}$. Suppose $2c\rho_N<1$, as holds for all sufficiently large $N$ at fixed $c$. The germ obtained by transporting $J_1+J_2$ as in Section 4 is

$$
 T_N=J_1+J_2-K_N\sum_{\ell=k_1+k_2\ne0}
             \frac{\ell\,(W_N)_k}{\ell+k_2 r_1}. \tag{8}
$$

The sum ranges over the supported weights $k$ with $\ell=k_1+k_2\ne0$. This is the pullback of the quadratic rotation generator under any Birkhoff normalization tangent to the identity by the jet argument in Section 4.3. Its largest centered **open** complex polydisk of equal coordinate radii in the original Cartesian variables has radius exactly $\rho_N$.

To see the lower bound, $|k_1|+|k_2|\le N$. For $|\ell|=1$, $2|k_2|\le N+1$, hence $|k_2|\le M$. For $|\ell|\ge2$, $|k_2|/|\ell|\le N/2\le M$. Thus no divisor in (8) vanishes for $|r_1|<1/M$, which holds inside that polydisk. Also $|b|\le2c\rho_N<1$ there.

At $r_1=-1/M$ a divisor vanishes precisely when $k_2=M\ell$ and $k_1=(1-M)\ell$. Since $2(2M-1)>N$, only $k=\pm(M-1,-M)$ occur among these. Their terms have the same rational factor $1/(1+M r_1)$. The sum of their two weight polynomials is a positive constant times

$$
 \xi_1^{M-1}\eta_2^M+\eta_1^{M-1}\xi_2^M.
$$

Indeed the minimal degree is $2M-1$ and larger degrees of those weights differ by even integers, exceeding $N$. Take $x_1=y_1=i\rho_N$, $x_2=y_2=t$ for $0<t<\rho_N$. The two monomials have a common nonzero factor times $e^{-i\pi/4}$ and $e^{i\pi/4}$ respectively, so their sum is nonzero. Set $p_{y_1}$ small and nonzero and the other momenta to zero. Then $K_N\ne0$ there. This is a genuine pole on the boundary, proving the upper bound.

The radius just computed belongs to a specific normalized generator. It does not limit arbitrary choices of analytic integrals. In particular (6) clears poles by conserved factors and supplies an independent commuting family near the entire prescribed $D$ in the sense of generic independence. No lower bound on the rank at the origin is required.

## 6. Density alongside generic nonintegrability in a fixed family

Fix $s=0$, $n\ge2$, $W=1$ and $\Omega(r)$ satisfying the domain assumptions. Suppose some ratio, say $f=\Omega_2/\Omega_1$, is a nonconstant germ. Fix a slightly larger closed configuration polydisk $D_q^+$ containing $D_q$ in its interior. Let $\mathcal V$ be the real Banach space of continuous functions on $D_q^+$ holomorphic inside, respecting conjugation and vanishing to order at least three at zero, with its uniform norm.

**Corollary.** For $H=\Omega(r)\cdot J+V(q)$ the set of $V\in\mathcal V$ giving local analytic Liouville integrability is dense and meagre in $\mathcal V$. In particular the approximation result includes an infinite-dimensional family of genuinely nonintegrable targets.

Real polynomials of the required order are dense by first dilating $V(q)$ to $V(tq)$ for $0<t<1$ tending to one and then truncating the Taylor series. They give integrability by Section 2. Convergence in this norm controls the error on the full $D$.

For meagreness choose a complex line $r=\zeta v$ with each $v_j\ne0$ on which $f$ is nonconstant, by avoiding the zero locus of its first nonconstant homogeneous term. By the one-variable open mapping theorem choose distinct rationals $p_m/b_m\ne f(0)$ in lowest terms attained along this line at $\zeta_m\to0$ with $b_m>0$. Such values can be chosen in the images of successively smaller disks, and $|p_m|+b_m\to\infty$. Put

$$
 k^m=(p_m,-b_m,0,\ldots,0),\qquad
 x_j^m=\sqrt{\zeta_m v_j},\quad y_j^m=0.
$$

At $q^m$ the divisor $k^m\cdot\Omega$ vanishes although its constant term is nonzero. For all sufficiently large $m$ the functional $V\mapsto V_{k^m}(q^m)$ is continuous on $\mathcal V$, by averaging over real rotations of these small complex configurations. It is nonzero, as seen by the real polynomial obtained by symmetrizing the monomial of weight $k^m$ as in the definition of $M_b$. Its degree is at least three and every $x_j^m\ne0$.

If $H$ is integrable, (4) converges, forcing $V_{k^m}(q^m)=0$ for all sufficiently large $m$ by the same component identity as in Section 5.1. Thus all such potentials lie in a countable union of proper closed real linear subspaces, each with empty interior. This proves the claim in the stated Banach space only.

## 7. Relation to PC-10229 and limits

- [Fayad, Paradela, Saprykina and M.-Seara, sections 1–2](https://arxiv.org/html/2609.03722v1) distinguish the conjectural density step from their instability results. Their Theorem A starts with an open dense subset of action Hamiltonians under its hypotheses. Their Theorem B allows the approximation neighborhood to depend on the tolerance. Theorem 1 above constructs integrable approximants on the prescribed error domain for (1), without asserting instability.
- [Krikorian's Fields Institute announcement](https://www1.fields.utoronto.ca/talks/approximation-real-analytic-Hamiltonians-locally-integrable-ones) concerns a Diophantine elliptic point with Kolmogorov nondegeneracy and a fixed polydisk. The abstract alone does not specify every prescribed polydisk. Our full linear spectrum is resonant. The argument here is independent of the announcement and preserves the full prescribed finite jet.
- The energy substitution and the implication from analytic integrability to analytic Birkhoff normalization are prior results cited in Sections 2 and 4. The fixed-domain construction uses finite angular support, removal of poles by conserved factors and a rank calculation for persistent resonances. The obstruction uses the intrinsic rotation generators and descent from the substituted energy. The examples witness nonintegrability of the targets while admitting the required approximants.

The restriction to (1) is substantive. In particular $r$ and $A$ are already conserved. With $n=1$ these and the energy suffice for integrability, so the first nontrivial examples here have $d=4$. There is no reduction of arbitrary elliptic Hamiltonians to this class, and no conclusion about general two-degree-of-freedom targets.
