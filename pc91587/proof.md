# A rate for the binding exponent of the planar delta Bose gas

## 1. Statement and priority

Use the Hamiltonian, the autocorrelation $R$ and the real number $a$ of [PC-91587](https://openrsi.foundation/openrsi-physics/commons/p/PC-091587/). Write

$$
\theta=a+2\log 2-2\gamma_{\rm E}
       -2\iint R(x)R(y)\log|x-y|\,dx\,dy,
\qquad
g=\frac{2}{a_*}=\sup_{0\ne u\in H^1(\mathbb R^2)}
\frac{\|u\|_4^4}{\|u\|_2^2\|\nabla u\|_2^2}.
$$

**Theorem.** There is an absolute $C$ such that for all sufficiently large $N$,

$$
-\log N-C
\ \le\ \log(-E_N)-\theta-\frac{8\pi}{a_*}N
\ \le\ C\sqrt N\log N. \tag{1}
$$

In particular the answer to the question is yes. Any fixed coefficient strictly above $8\pi/a_*$ works in the requested lower bound for sufficiently large $N$ at fixed $\phi,a$.

**Prior result.** [Frank and Seiringer, v2](https://arxiv.org/pdf/2611.06669v2) (FS), Theorem 1 and (2.7)–(2.9), already give the sharp linear term with error $o(N)$, once the normalizations are matched. The lower side of (1) follows by retaining the errors in their product trial calculation. The advance here is the **upper error bound** in (1), hence a quantitative lower bound on the energy. We replace the localization and qualitative mean-field limit used for the four-particle term by a conditional density estimate and a time integration by parts. The proof does not identify a constant correction to the exponent.

## 2. Matching the fixed-particle problems

In [Li and Wang, v1](https://arxiv.org/pdf/2611.03191v1) (LW), (1.3)–(1.4), the full second-order coefficient in parentheses equals $a$ with the $\theta$ above. In particular $\beta_\star=\theta$ in (2.12). The logarithmic integral is finite by local integrability and compact support. For **each fixed** $N$, use the symmetric strong resolvent limit of LW §2.2 and their Theorem 2.5,

$$
E_N=-\exp(-4\pi\inf A_{-1}^{N;\theta}).
$$

All estimates below concern this limiting problem. There is no substitution of an $N$-dependent range in the regularized Hamiltonian and no inference of spectral-bottom convergence from strong resolvent convergence.

Set $m=N-2$. Use the unitary Fourier transform with factor $(2\pi)^{-d/2}$ in dimension $d$. Write $F(q;p_1,\ldots,p_m)$ for a Fourier charge, symmetric in the $m$ momenta after the semicolon. Each momentum lies in $\mathbb R^2$. Write

$$
K_\mu=\mu+|q|^2/2+\sum_{i=1}^m|p_i|^2,\qquad K=K_1.
$$

In FS (2.2), let $T_\mu$ denote the form evaluated on the charge with transform $F$. For clarity, for $z=(z_1,\ldots,z_N)$ let $F_{ij}(z)=F(z_i+z_j;(z_k)_{k\ne i,j})$. The two off-diagonal integrals at $\mu=1$ are

$$
S_1[F]=\int\frac{\overline{F_{12}}F_{13}}{1+\sum |z_i|^2}\,dz,
\qquad
S_2[F]=\int\frac{\overline{F_{12}}F_{34}}{1+\sum |z_i|^2}\,dz.
$$

Use the second only for $m\ge2$. Thus

$$
T_1[F]=\frac{\pi}{2}\langle F,\log K\,F\rangle
       -2m S_1[F]-\binom m2 S_2[F],
\qquad t_N=\inf_{\|F\|_2=1}T_1[F]. \tag{2}
$$

At parameter $\mu$, replace the 1 in both denominators by $\mu$ and use $\log K_\mu$. For a normalized charge, LW (11.2)–(11.3) and (11.8) give

$$
2\pi^2\langle A_{-1}^{N;\theta}\rangle
=T_2[F]-\frac{\pi}{2}(\log 2+\theta).
$$

Indeed the logarithm is $\log(K_2/2)$, and the two collision maps give $(2\pi)^{-2}$ times the free resolvent multiplier $2/(2+\sum|z_i|^2)$. Averaging over the first collision leaves $2m$ overlapping and $\binom m2$ disjoint choices. The identity on a momentum cutoff extends to form infima by truncation, since the off-diagonal forms are bounded for fixed $N$ (FS §4 or LW Lemma 12.1) and cutoffs approximate in the logarithmic form norm. A unitary dilation $F_\mu(p)=\mu^{-(m+1)/2}F(p/\sqrt\mu)$ in all charge momenta leaves the off-diagonal integrals unchanged when the parameter changes from 1 to $\mu$. The log term gains $(\pi/2)\log\mu$. Consequently

$$
\boxed{\log(-E_N)=\theta-\frac{2}{\pi}t_N.} \tag{3}
$$

In particular (3) and FS (2.9) already answer PC-91587. The comparison uses only charge forms and their infima. From here on we prove a rate for $t_N$.

## 3. A quantitative collision estimate for band-limited bosons

Let $\Psi$ be a symmetric $n$-particle wave function in the plane, $n\ge 2$, with momentum support $|p_j|\le R_0$ for each $j$. Set $T=\sum_{j=1}^n(-\Delta_j)$ and let $D[\Psi]$ denote the integral of $|\Psi|^2$ with the first two positions identified, integrating the common position once. For $\lambda>0$, put $L=1+\log(1+4R_0^2/\lambda^2)$. We claim

$$
D[\Psi]\le \frac{g}{n}\langle\Psi,T\Psi\rangle
 +\frac{CL}{n^{3/2}}\|\Psi\|_2
 \big(\|T\Psi\|_2+n\lambda^2\|\Psi\|_2\big). \tag{4}
$$

The same estimate holds with additional variables on which $T$ does not act, provided symmetry and the support condition hold in the indicated $n$ particles. Apply the scalar estimate on each slice and then Cauchy–Schwarz.

### 3.1. Comparing a conditional density with the empirical average

First normalize $\Psi$. Let the random positions $X_1,\ldots,X_n$ have joint density $|\Psi|^2$. Observe $Y=(X_1,\ldots,X_r)$ where $r=\lfloor n/2\rfloor$, leaving $b=n-r$ particles. For fixed $Y$ let

$$
\rho_Y(x)=\int |\Psi(Y,x,Z)|^2\,dZ,\quad
a_Y=\int\rho_Y,\quad
d_Y=\int|\nabla_x\Psi(Y,x,Z)|^2\,dx\,dZ,
$$

where $Z$ contains the other $b-1$ particles. Terms with $a_Y=0$ are set to zero. Define $f_Y(k)=a_Y^{-1}\int e^{ik\cdot x}\rho_Y(x)\,dx$, $M(k)=\mathbb E|f_Y(k)|^2$ and $c(k)=\mathbb E e^{ik\cdot(X_1-X_2)}$. Exchangeability makes $c$ real. With $V=r^{-1}\sum_{j=1}^r e^{ik\cdot X_j}$, conditioning gives

$$
c=\mathbb E(f_Y\overline V),\qquad
\mathbb E|V|^2=r^{-1}+(1-r^{-1})c.
$$

Hence $c^2\le M(r^{-1}+(1-r^{-1})c)$, and

$$
c\le M+\sqrt{M/r}. \tag{5}
$$

Indeed this is immediate for $c\le M$, and otherwise $(c-M)^2\le c(c-M)\le M/r$.

Use $d\nu(k)=d^2k/(2\pi)^2$. Fourier inversion gives $D[\Psi]=\int c\,d\nu$. Both $c$ and $M$ vanish for $|k|>2R_0$ by the support condition, since multiplication by the phase translates momenta. The identity at coincidence follows also by Plancherel in the total momentum of the pair. All slice formulas hold almost everywhere by partial Fourier transformation. More explicitly, $c(k)$ is the overlap of the momentum wave function with its translate by $(k,-k,0,\ldots,0)$. Integrating that overlap with $d\nu$ gives the squared norm of the pair integral at fixed total momentum with factor $(2\pi)^{-1}$, which is the coincidence trace. The compact momentum support justifies Fubini by Cauchy–Schwarz.

For the first term in (5), Plancherel and the sharp inequality defining $g$ give

$$
\int M\,d\nu=\int\frac{\|\rho_Y\|_2^2}{a_Y}\,dY
\le g\int d_Y\,dY=\frac g n\langle T\rangle . \tag{6}
$$

Here $\|\nabla\sqrt{\rho_Y}\|_2^2\le d_Y$ by the gradient inequality for the norm of the $L^2_Z$-valued function $\Psi(Y,x,\cdot)$.

### 3.2. The second moment of the remaining kinetic energy

For the error term, symmetry among the remaining $b$ particles gives the essential extra power of $n$. Let $T_b$ be their total kinetic energy. For almost every $Y$,

$$
b\,d_Y=\langle\Psi(Y,\cdot),T_b\Psi(Y,\cdot)\rangle,
\qquad
\int\frac{d_Y^2}{a_Y}\,dY\le b^{-2}\|T_b\Psi\|_2^2
\le b^{-2}\|T\Psi\|_2^2. \tag{7}
$$

The first inequality is Cauchy–Schwarz and the second follows from the nonnegative commuting momentum multipliers. The band limit in the unobserved variables is preserved on slicing.

Fourier inversion in $x$ and Cauchy–Schwarz with weight $\lambda^2+|p|^2$ give

$$
\|\rho_Y\|_\infty\le C L(\lambda^2 a_Y+d_Y),
$$

because the integral of the reciprocal weight over the momentum disk is $\pi\log(1+R_0^2/\lambda^2)$. This argument works for $L^2_Z$-valued functions. Since $\|\nabla\rho_Y\|_2^2\le4\|\rho_Y\|_\infty d_Y$, (6)–(7) imply

$$
\int(\lambda^2+|k|^2)M(k)\,d\nu(k)
\le CL\left(\frac{\|T\Psi\|_2^2}{n^2}
                   +\frac{\lambda^2}{n}\langle T\rangle\right).
$$

Apply Cauchy–Schwarz to $\int\sqrt M\,d\nu$ with the same weight on the disk of radius $2R_0$. The square root of its reciprocal integral costs at most $C\sqrt L$. In particular, for our normalized function,

$$
r^{-1/2}\int\sqrt{M}\,d\nu
\le \frac{CL}{\sqrt r}
\left(\frac{\|T\Psi\|_2}{n}
+\lambda\sqrt{\frac{\langle T\rangle}{n}}\right)
\le\frac{C'L}{n^{3/2}}\left(\|T\Psi\|_2+n\lambda^2\right).
$$

We used $\langle T\rangle\le\|T\Psi\|_2$ and the arithmetic-geometric mean inequality. Now (5)–(6) and homogeneity give (4).

## 4. Reducing the disjoint-pair term to a heat integral

In (2) replacing $F$ by $|F|$ in momentum space can only decrease the form. Work first with bounded, compactly supported, nonnegative symmetric $F$ of norm one. Let $\mathcal R$ be the Fourier representation of restriction to coincidence of the first two ordinary particles of a charge,

$$
(\mathcal R F)(q,Q,P)=\frac1{2\pi}\int_{\mathbb R^2} F(q;x,Q-x,P)\,dx,
\qquad P=(p_3,\ldots,p_m).
$$

All norms of such traces integrate $q,Q,P$. By Plancherel the squared norm is the coincidence integral, with $q$ acting as an additional variable. The absolute Jacobian for $(p_1,p_2)\mapsto(x,Q)$ is one. Put

$$
U(t)=\mathcal R e^{-tK/2}F,\qquad I=\int_0^\infty\|U(t)\|_2^2\,dt.
$$

The reduction in FS (4.15)–(4.21) gives

$$
S_2[F]\le (2\pi)^2 I. \tag{8}
$$

For a direct check, use the total momenta $q,Q$ of the two pairs and their half differences $u,v$. The denominator of $S_2$ is
$1+\sum_{j=3}^m|p_j|^2+(|q|^2+|Q|^2)/2+2|u|^2+2|v|^2$.
Replace $2|u|^2+2|v|^2$ by $|u|^2+|v|^2$ to increase the integral. The new denominator is the average of the two charge multipliers $K$ in the integrand. Laplace transformation gives the integral of $(2\pi)^2 U(t;q,Q,P)U(t;Q,q,P)$. Cauchy–Schwarz proves (8).

We prove

$$
I\le \frac{g}{m}+O\left(\frac{\log m}{m^{3/2}}\right). \tag{9}
$$

Decompose $K=B_0+A$ with

$$
B_0=1+|q|^2/2+\sum_{j=3}^m|p_j|^2,\qquad A=|p_1|^2+|p_2|^2.
$$

The spectator multiplier $B_0$ passes through $\mathcal R$. Integration by parts in $t$ gives the exact identity

$$
I=J+\operatorname{Re}\int_0^\infty\langle U(t),V(t)\rangle\,dt,
\quad
J=\int_0^\infty t\|B_0^{1/2} U(t)\|_2^2\,dt,
\quad
V(t)=\mathcal R(t A)e^{-tK/2} F. \tag{10}
$$

Indeed integrate $-t\,d\|U(t)\|_2^2/dt$. The boundary terms vanish by compact support and $K\ge1$. The factor $t$ in $J$ makes the error in (4) integrable uniformly over charge energy scales.

## 5. The spectator contribution

Set $B=1+|q|^2/2+(m-2)|p_m|^2$ and $n=m-1$. By permutation symmetry of the spectators in $U(t)$, $J$ is unchanged if $B_0$ is replaced by $B$. This leaves $n$ symmetric particles on which to apply (4). For any nonnegative function $h$,

$$
\langle F,Bh(K)F\rangle
=\left\langle F,\left(1+|q|^2/2+\frac{m-2}{m}\sum_{i=1}^m|p_i|^2\right)h(K)F\right\rangle
\le \langle F,K h(K) F\rangle. \tag{11}
$$

Write $G_t=B^{1/2}e^{-tK/2}F$ and $G_{t,\mathrm{lo}}=\mathbf 1_{\{tK\le m\}}G_t$. The two extra variables $q,p_m$ can be kept in momentum space. Apply (4) to the inverse transform in the first $n$ ordinary momenta of $G_{t,\mathrm{lo}}$, with

$$
R_0^2=m/t,\qquad \lambda^2=1/(nt).
$$

The band condition holds and $L=O(\log m)$. Since $T\le K$ as commuting multipliers, the result is

$$
\|\mathcal R G_{t,\mathrm{lo}}\|_2^2
\le\frac{g}{n}\langle G_t,K G_t\rangle
+\frac{C\log m}{m^{3/2}}
  \left(\|G_t\|_2\|K G_t\|_2+t^{-1}\|G_t\|_2^2\right).
$$

In these bounds dropping the projection on the right increases each norm and the kinetic quadratic form. By (11) and elementary Laplace integrals,

$$
\int_0^\infty\|G_t\|_2^2\,dt
=\int_0^\infty t\langle G_t,K G_t\rangle\,dt
=\frac12\int_0^\infty t^2\|K G_t\|_2^2\,dt
=\langle F,BK^{-1}F\rangle\le1.
$$

Thus Cauchy–Schwarz after integration against $t\,dt$ bounds the projected trace integral by $g/n+C m^{-3/2}\log m$.

For the complementary projection, nonnegativity in momentum space gives

$$
0\le\mathcal R(G_t-G_{t,\mathrm{lo}})\le e^{-m/4}\mathcal R G_{t/2}.
$$

Its norm in $L^2(t\,dt\,dq\,dQ\,dP)$ is at most $2e^{-m/4}\sqrt J$ by changing time variable. The triangle inequality and absorption for large $m$ give

$$
J\le (1-2e^{-m/4})^{-2}
       \left(\frac{g}{m-1}+\frac{C\log m}{m^{3/2}}\right)
\le \frac{g}{m}+\frac{C'\log m}{m^{3/2}}. \tag{12}
$$

## 6. The differentiated pair

We now bound the second term in (10). With $y=Q-x$, introduce

$$
W_t(x,y)=|x|^2|y|^2+\frac{|x|^2+|y|^2}{mt}.
$$

The following bound is uniform in the pair total $Q$, including zero,

$$
\int_{\mathbb R^2}
  \frac{(t A)^2 e^{-tA/2}}{W_t(x,Q-x)}\,dx
\le C t\log m,\qquad A=|x|^2+|Q-x|^2. \tag{13}
$$

To see this, rescale $u=\sqrt t\,x$, $v=\sqrt t\,Q-u$. The prefactor is $t$. On $|u|\le|v|$, the rescaled denominator is at least $|v|^2(|u|^2+1/m)$ and the numerator at most $4|v|^4 e^{-(|u|^2+|v|^2)/2}$. Bound $|v|^2 e^{-|v|^2/2}$ by an absolute constant. The remaining integral of $e^{-|u|^2/2}/(|u|^2+1/m)$ is $O(\log m)$ by polar coordinates. The part with $|u|>|v|$ has the same bound after interchanging $u,v$. The common zero, if present, has measure zero.

In the trace defining $V(t)$ use Cauchy–Schwarz with first factor $tA e^{-tA/4}/\sqrt{W_t}$. After squaring and using (13), integration in the remaining momenta gives

$$
\|V(t)\|_2^2
\le Ct\log m\int W_t(p_1,p_2)e^{-tK/2}|F|^2.
$$

Here the remaining exponential after squaring is $e^{-tB_0-tA/2}\le e^{-tK/2}$. Integrating in time yields

$$
D_V:=\int_0^\infty\|V(t)\|_2^2\,dt
\le C\log m\int
\left(\frac{|p_1|^2|p_2|^2}{K^2}+\frac{A}{mK}\right)|F|^2
\le \frac{C'\log m}{m^2}. \tag{14}
$$

For the last step average the first fraction over all $m(m-1)$ ordered distinct pairs and use $\sum_{i\ne j}|p_i|^2|p_j|^2\le K^2$. The average of $A/K$ is at most $2/m$. In particular no independence assumption on the momenta occurs in this estimate.

From (10), $I\le J+\sqrt{I D_V}$, so $\sqrt I\le\sqrt J+\sqrt{D_V}$. Equations (12)–(14) prove (9). Bounded compactly supported approximations suffice throughout, since truncating a nonnegative Fourier charge in amplitude and in $K$ preserves symmetry and the off-diagonal integrals converge by monotone convergence. In particular (8)–(9) give the claimed bound for $S_2$ on the full form domain.

## 7. The exponent

The shared-particle estimate in FS (4.4)–(4.6) gives $|S_1[F]|\le C(\log m)/m$ for normalized charges. In detail, their weighted integral bound with $0<\beta<1$ gives $\pi^2 m^{-\beta}/\sin(\pi\beta)$ after the symmetric average. Take $\beta=1-1/\log m$ for large $m$. Since $\log K\ge0$, (2), (8) and (9) give

$$
t_N\ge -C\log m-\binom m2(2\pi)^2
       \left(\frac{g}{m}+\frac{C\log m}{m^{3/2}}\right)
\ge -\frac{4\pi^2}{a_*}N-C'\sqrt N\log N. \tag{15}
$$

This proves the upper side of (1) by (3).

For the other side we include the error bookkeeping for the FS §3 trial. Choose a normalized optimizer $u$ for $g$ with nonnegative Fourier transform and $v=u^2/\|u^2\|_2$. We use existence of an optimizer as recalled in LW §14.2 and the choice in FS §3. Taking the absolute value of the Fourier transform preserves the two quadratic norms and can only increase the fourth power integral by the convolution formula, so the choice is possible. Also $V_0$ is nonnegative by convolution. Write $U_0=\widehat u$, $V_0=\widehat v$, $d=\|\nabla u\|_2^2>0$ and

$$
M_0=\iint V_0(x+y)U_0(x)U_0(y)\,dx\,dy
=2\pi\|u^2\|_2,\qquad M_0^2=(2\pi)^2g d.
$$

Write $M_2$ for the same integral as $M_0$ with the extra factor $|x|^2$. To check finiteness, the optimizer Euler equation expresses $-\Delta u$ as a linear combination of $u$ and $|u|^2u$, so $u\in H^2$ by the two-dimensional $H^1$ embedding into $L^6$. Then $U_0\in L^1$ by Cauchy–Schwarz and $|x|^2 U_0\in L^2$, giving $M_2<\infty$ by the convolution inequality, and $u\in H^2$ also gives $v\in H^1$.

Take $F(q;p)=V_0(q)\prod_{j=1}^m U_0(p_j)$. Jensen's inequality as in FS (3.2)–(3.7) gives

$$
\langle\log K\rangle\le \log(1+\|\nabla v\|_2^2/2+md),
\qquad
S_2[F]\ge\frac{M_0^4}{(1+(m-2)d)M_0^2+4M_0M_2}
=\frac{(2\pi)^2g}{m}+O(m^{-2}).
$$

In the second inequality the positive numerator density of the $S_2$ integral has mass $M_0^2$. Its integral against the denominator gives the displayed denominator by independence of the $m-2$ remaining factors and the four identical contributions from the paired momenta. Since $S_1[F]\ge0$, this yields

$$
t_N\le-\frac{4\pi^2}{a_*}N+\frac{\pi}{2}\log N+O(1).
$$

Applying (3) proves the lower side of (1). Every estimate after the fixed-$N$ reduction is independent of $\phi,a$. Their full dependence is the additive shift $\theta$.

## Appendix. Independent normalization check on Gaussian charges

For a direct integral check of (8) and (10), take ordinary momentum factors $\pi^{-1/2}e^{-|p|^2/2}$ and the distinguished factor $(2\pi)^{-1/2}e^{-|q|^2/4}$. These are normalized. Completing the square with $x=Q/2+u$ gives the trace

$$
U(t;q,Q,P)=\frac{e^{-t/2}}{2(1+t)\sqrt{2\pi^{m+1}}}
\exp\left[-(1+t)\left(\frac{|q|^2+|Q|^2}{4}
+\frac12\sum_{j=3}^m|p_j|^2\right)\right].
$$

In particular $H(t)=\|U(t)\|_2^2=e^{-t}(1+t)^{-m-2}/(2\pi)$. Computing $S_2$ before the denominator relaxation gives the Laplace integrand $2\pi e^{-t}(1+t)^{-m}(1+2t)^{-2}$, since each relative Gaussian has coefficient $1+2t$. Its ratio to $(2\pi)^2H(t)$ is $(1+t)^2/(1+2t)^2$.

For (10), the mean of $B_0$ with respect to the normalized trace square is $1+(m-1)/(1+t)$. In the differentiated trace $V(t)/U(t)=t(|Q|^2/2+2/(1+t))$, whose mean under the same measure is $3t/(1+t)$. Thus the two integrands sum to $t(1+(m+2)/(1+t))H(t)=-tH'(t)$ as required. This check uses a particular family only. The proof above applies to arbitrary symmetric charges.
