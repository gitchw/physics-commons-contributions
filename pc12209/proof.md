# Quantitative separation of same-period modes on the deep-water Stokes branch

## 1. Statement and conventions

Consider a nonflat, nonstagnant member of the primary branch of Buffoni, Dancer and Toland [BDT]. We take the fundamental wavelength to be $2\pi$, fix the crest at zero and use gravity units in which
$C=c^2/g=1/\lambda$. Put $J\cos(nx)=\sin(nx)$ and $J\sin(nx)=-\cos(nx)$ for $n>0$, $J1=0$, and $K=J\partial_x=|D_x|$. Write

$$
F(C,w)=CKw-w-wKw-\tfrac12 K(w^2),\qquad
L=F_w=CK-X-wK-K(w\,\cdot),\qquad G=Kw,
$$

where $X=1+Kw$, $Y=w_x$, $q=C-2w$, $q_0=q(0)$ and

$$
a=\frac{q_0^{3/2}}{3\sqrt C},\qquad s=\tfrac13-a .
$$

Here $1/a$ is Nekrasov's parameter. Subscripts $e,o$ mean even and odd. Use real periodic spaces, normalized integration $\langle f\rangle=(2\pi)^{-1}\int_{-\pi}^{\pi} f$, the associated inner product and $\|u\|_{H^1}^2=\|u\|_2^2+\|u_x\|_2^2$. On the half-period we use $dx/\pi$ for these averages of even functions. The question's linearization is $L/C$. All spectral widths below refer to $L$ and must be divided by $C$ for that convention.

**Theorem.** On the entire open primary branch, $0<a<1/3$. Define the following deliberately conservative constants using only the crest parameter,

$$
d_*=\frac{1-3a}{387072\pi^2},\qquad
A=\frac{18}{d_* a^{5/6}},\qquad M=60 A a^{-1/3},\qquad
\gamma=\frac{a^{16/3}}{1024}.
$$

1. Put $k=1/2-q_0/(6C)$ and $\ell(b,u)=u(0)-kb$. For every $f\in L^2_e$ the equations
   $Lu+bG=f$, $\ell(b,u)=0$ have exactly one solution in $\mathbb R\times H^1_e$. It satisfies
   $|b|\le18 A\|f\|_2$, $\|u\|_2\le24 A\|f\|_2$, and $|b|+\|u\|_{H^1}\le M\|f\|_2$.
2. In $(-1/(24A),1/(24A))$ the even spectrum has total multiplicity at most one. For every $v\in H^1_e$,
   $$
   \|v\|_2\le 24A\|Lv\|_2+18A|\langle G,v\rangle|.
   $$
   The odd operator has kernel $\mathbb R w_x$ and is at least $\gamma$ on its orthogonal complement.
3. After translation there is just one analytic local solution arc. Section 6 gives a radius in $\mathbb R\times H^1$ on a phase slice. The nearby solutions retain the fundamental period. The parameter $s$ runs increasingly along the branch from the flat end. Write $m(s)=\langle w(s)\rangle$ and use dots for $d/ds$. The pair $(\dot C,\dot m)$ never vanishes. Lift the argument $\phi=\arg(\dot C+i\dot m)$ continuously, starting in $(-\pi/2,0)$ near the flat end. The number of **strictly** negative even eigenvalues, including the convention at a singular profile, is
   $$
   n_e(s)=2+\left\lceil\frac{\phi(s)-\pi/2}{\pi}\right\rceil .
   $$
4. There is an even zero eigenvalue exactly at $\dot C=0$. If $C-C_*$ has order $p$ there, the eigenvalue has order $p-1$. The two one-sided indices differ exactly for even $p$, by one in absolute value. These are precisely the strict turns in $\lambda$. No extra solution arc occurs even when the speed is stationary to higher order.

The theorem addresses the two-sided index change in PC-12209. A possible isolated drop of the strict count at the point itself is distinguished in Section 7. We do not infer that all extrema are quadratic or that every jump is upward. The result concerns the steady operator and makes no assertion about dynamical stability.

### Inputs and prior work

We use the existence and properties of the primary trail in [BDT, §3, especially (3.2)–(3.10) and Theorem 3.1]. Its profiles are smooth, $q>0$, $X>0$, $q(X^2+Y^2)=C$, and the angle $\theta=-\arg(X+iY)$ satisfies $0<\theta<\pi/5$ on $(0,\pi)$. The continuous trail starts on the small first-mode branch, tends to $a=0$ at its other end, has isolated singular parameters and is injective on its regular parameters. We use the divergence of the even index from their §3.3 only for a consequence at the end.

The even no-crossing conclusion is already in [N, Corollary 7.4]. The extended tangent isomorphism and nonzero speed coupling are in [E, Lemmas 1–2]. We use the weighted method of [N, §§3–5] and [E, Appendix A], giving its needed arguments below and identifying where the forced estimate enters. We also use the multiplier inverse of [H, Lemma 10(a)] and the Bernoulli residual identity of [E, §2.1]. The new bounds concern arbitrary $L^2$ forcing of the original profile equation. They give spectral and nonlinear separation with explicit dependence on $a$. The signed index formula gives the count even at singularities, without numerical information on any initial segment or a matched expansion at the extreme wave. References are in [README.md](README.md).

## 2. Scalar estimates

Set $p_0(x)=\sin\theta(x)$, $j(x)=\cos\theta(x)$, and
$D=q^{3/2}/(3\sqrt C)$. Thus $D'=p_0$, $D(0)=a$, with primes denoting spatial derivatives. For $\chi=X+iY$ the nonconstant modes have negative frequencies and the constant is 1. As $X>0$, the logarithm has the same frequency restriction and constant zero by harmonic extension to the disc in $e^{-ix}$. Consequently
$\log|\chi|=-J\theta$, $\theta=-J\log D/3$, and
$C=3\exp\langle\log D\rangle$. On $(0,\pi)$,

$$
\theta=\mathcal K(p_0/D),\qquad
\mathcal K(x,t)=\frac{1}{3\pi}\log
\frac{\sin((x+t)/2)}{|\sin((x-t)/2)|}.
$$

This kernel acts with **ordinary** $dt$ and multiplies sine mode $n$ by $1/(3n)$, by the Fourier series of the logarithm. Testing against $\sin x$ gives $3\int\theta\sin x=\int (p_0/D)\sin x$ and hence $a<1/3$. All unmarked single integrals in Sections 2 and 3 run from 0 to $\pi$ with ordinary measure.

We use a weaker version of [N, Appendix A, (P1)]. For $0<r\le\pi$, on $(0,r)^2$ the kernel dominates the corresponding kernel with both arguments multiplied by $\pi/r$. Indeed $z\cot z$ decreases on $(0,\pi)$, so increasing the scale decreases the log ratio. The smaller operator on $(0,r)$ has positive first sine eigenfunction $\sin(\pi x/r)$ and eigenvalue $r/(3\pi)$. Restrict the equation and test against this function, using $p_0\ge\theta/2$ and $D(t)\le D(r)$ there. This yields $D(r)\ge r/(6\pi)$. Since $D\le a+\pi<4$, we have

$$
\tfrac16<1/(2e)\le C<12,\qquad
a^{2/3}\le q_0\le q<12,\qquad q_0<C.
\tag{1}
$$

Indeed the geometric mean of $x/(6\pi)$ on this interval is $1/(6e)$, and $C>3a$. These bounds require no limiting profile.

We recall two ingredients of [N, Lemmas 3.1 and 4.1]. First, with $z=(\log D)/3$, one has $Jz=-\theta$. The nonnegative-frequency trace $\exp(-z-iJz)$ gives $J(e^{-z}p_0)=e^{-\langle z\rangle}-e^{-z}j$. Since $(e^{2z})'=(2/3)e^{-z}p_0$ and $K e^{2z}\le 2e^{2z} Kz$, it follows that

$$
3D\theta'\le j-e^{-\langle z\rangle}D^{1/3}<j .
\tag{2}
$$

The convexity inequality follows by applying Jensen to the Poisson semigroup, subtracting from $e^{2z}$ and differentiating at time zero.

Second, write $f_1=1-\cos x$, $f_2=2\sin^2 x$, and $\operatorname{sinc} t=\sin t/t$ with value 1 at zero. Then

$$
\int f_1 j/D\le\int f_2\operatorname{sinc}(\theta)/D\le3\pi .
\tag{3}
$$

For the last bound put $b_0=\operatorname{sinc}(\theta)/D$. The compact symmetric operator $\sqrt{b_0}\mathcal K\sqrt{b_0}$ is nonnegative by its sine expansion and fixes $\sqrt{b_0}\theta>0$. Its largest eigenvalue has a nonnegative eigenfunction by taking the absolute value in the Rayleigh quotient, so the largest eigenvalue must be one by orthogonality. The first sine term alone is bounded by this operator in form order, giving the last bound.

For the comparison use $(f_1\sin x)'=f_2-f_1$. Integration by parts makes the difference of the two integrals equal to the integral of
$$
\frac{f_1\sin x\,p_0/D+f_1(1-j)-f_2(1-\operatorname{sinc}\theta)}{D}.
$$
Convexity gives $2(1-\operatorname{sinc}\theta)\le1-j\le p_0^2$. The numerator is at least $f_1[\sin x\,p_0/D-2\cos x(1-\operatorname{sinc}\theta)]$. On the first half of the interval use $(Dp_0)'\le p_0^2+j^2/3\le1$ by (2), hence $Dp_0\le x$ and $\sin x\,p_0/D\ge p_0^2\cos x$. On the second half the sign is immediate.

## 3. An effective deficit

For the weight in [N, Theorem 5.2] set

$$
W=\cot(x/2),\quad R=W/j,\quad V=3(D'R-DR')
 =\frac{3}{j}\left[\frac{D}{1-\cos x}+W(p_0-D\theta'\tan\theta)\right].
$$

By (2) the last parenthesis exceeds $2p_0/3$ in the interior. It follows that
$$
V\ge\frac{3D}{(1-\cos x)j}\ge\frac{1}{2\pi},\qquad
\frac{R^2}{V}\le\frac{4}{3a}.
\tag{4}
$$
Here $1-\cos x\le x$. Write $d=1-\langle 1/V\rangle$. As in [E, (A4)], (3) gives
$$
d\ge\frac1\pi\int\frac{(1-\cos x)j}{3D}
                 \frac{2\sin x\,p_0}{3D+2\sin x\,p_0}\,dx.
\tag{5}
$$

We need a lower bound in the parameter alone. Put $T=\int p_0$, $U=\int p_0\sin x$. Using $D\le a+T$ in (3) and $1-\operatorname{sinc}\theta\le p_0$ gives
$3\pi(a+T)\ge\pi-2T$, so $T\ge(1-3a)/4$.

In fact $\|p_0\|_\infty\le18T$. For $T\ge1/8$ this is immediate. Otherwise $(3+2/\pi)T\ge1-3a$ implies $a>1/6$. The sine expansion gives $\|\mathcal K\|_{L^2(dx)\to L^\infty}\le\sqrt{\pi/27}$ by Cauchy–Schwarz. Thus
$\|\theta\|_\infty\le3(\int\theta^2)^{1/2}$, whence $\|\theta\|_\infty\le9\int\theta\le18T$. Removing intervals of length $1/72$ at each end leaves mass at least $T/2$ where $\sin x\ge1/(36\pi)$. Consequently $U\ge(1-3a)/(288\pi)$.

The kernel satisfies $\mathcal K(x,t)\ge\sin x\sin t/(6\pi)$ by writing the logarithm as $\operatorname{artanh}(\sin x\sin t/(1-\cos x\cos t))$. The first sine identity from Section 2 yields
$p_0(x)\ge\theta(x)/2\ge U\sin x/(4\pi)$. With $j\ge1/2$ and $D<4$, (5) now gives
$$
d\ge\frac{U}{24\cdot7\cdot4\pi^2}\int(1-\cos x)\sin^2 x\,dx
=\frac{U}{1344\pi}\ge d_*.
\tag{6}
$$
For the linear estimates of Section 4 one can use $d$ in place of $d_*$ when available. The radii in Section 6 use $d_*$ as stated.

## 4. Inhomogeneous estimate in the profile variables

The residual in this section is allowed to have a constant mode. The following cancellation keeps its derivative out of the estimate.

Start with a smooth real even variation $(b,u)=(\delta C,\delta w)$ with $\ell(b,u)=0$ and put $f=Lu+bG$. In a smooth neighborhood set $v=1/|\chi|$, $\beta=q-Cv^2$ and $\mathcal M=X-YJ$, so $\mathcal M^*b_1=Xb_1+J(Yb_1)$. We recall the exact identities of [H, E],
$$
2F=\mathcal M^*\beta,\qquad
(\mathcal M^*)^{-1}=v^2(X-J(Y\,\cdot)).
\tag{7}
$$
Indeed $\mathcal M^*q=C+2F$ by expansion, and $1/\chi=v^2(X-iY)$ has constant 1 and no positive frequencies, so $\mathcal M^*v^2=1$. For real $k_1$, the real part of $(k_1-iJk_1)/\chi$ is $v^2\mathcal M k_1$. The trace is determined by its real part since its constant is real. Multiplying back by $\chi$ gives $\mathcal M^{-1}=(X+YJ)v^2$, and taking adjoints proves (7).

At the wave $\beta=0$. Define
$$
B=\frac{\delta\beta}{q}=\frac2C(Xf-J(Yf)),\qquad
h=\delta\log D=\frac{3(b-2u)}{2q}-\frac{b}{2C}.
$$
Here $D=q^{3/2}/(3\sqrt C)$ is defined also off the solution set. Thus $h(0)=0$. Since $B=\delta q/q-b/C-2\delta\log v$ and $\log v=J\theta$, we have
$$
h=b/C+3J\delta\theta+\tfrac32 B,\qquad
\langle h\rangle=b/C+\tfrac32\langle B\rangle .
\tag{8}
$$
Off the solution set $D'=-\sqrt{q/C}\,Y=(\sqrt{q/C}/v)\sin\theta$. The multiplier is one at the wave and its variation is $B/2$. Because $\delta\theta$ is odd, differentiation and (8) give
$$
3(Dh)'+jJh=\tfrac32 T_f,\qquad T_f=jJB+p_0 B .
\tag{9}
$$
In particular there is no $f'$ on the right. Since $Yf$ is odd, $J^2(Yf)=-Yf$. Using $j=vX$ and $p_0=-vY$ cancels the two local product terms and gives
$$
T_f=\frac{2v}{C}\big[XJ(Xf)+YJ(Yf)\big].
$$
The vector $v(X,Y)$ has length one. Applying the $L^2$ contraction of $J$ to each entry separately and using $X^2+Y^2=C/q$ gives
$$
\max\{\|T_f\|_2,|\langle B\rangle|\}
\le\frac{2}{\sqrt{Cq_0}}\|f\|_2\le5a^{-1/3}\|f\|_2 .
\tag{10}
$$

For clarity, the cotangent identity of [N, Lemma 5.1] in normalized form is
$2\langle WhJh\rangle=h(0)^2-\langle h\rangle^2$ for smooth real even $h$. Indeed $(h+iJh)^2$ has no negative frequencies, real coefficients and constant $\langle h\rangle^2$. Integrate its imaginary part against $W$ using $\pi^{-1}\int_0^\pi W\sin(nx)\,dx=1$ for $n\ge1$ (successive differences integrate to zero). Rapid Fourier decay justifies this operation.

Multiply (9) by $2Rh$ and integrate. The boundary term $DRh^2$ vanishes because $h(0)=0$ and $R(\pi)=0$. With $Z=\langle Vh^2\rangle$ we obtain
$$
Z-\langle h\rangle^2=3\langle RhT_f\rangle,\qquad
d Z\le3\sqrt Z\,\|R/\sqrt V\|_\infty\|T_f\|_2 .
$$
This uses $\langle h\rangle^2\le(1-d)Z$. Equations (4), (6), (10) imply
$$
\sqrt Z\le A\|f\|_2,\qquad \|h\|_2\le3A\|f\|_2.
\tag{11}
$$

Here are the remaining constants. From (8) and (10), $|b|/C\le(3/2)A\|f\|_2$ since $A\ge18a^{-1/3}$. Hence $|b|\le18 A\|f\|_2$. Solving for the profile gives
$$
u=b/2-\tfrac q3(h+b/(2C)),\qquad \|u\|_2\le24 A\|f\|_2 .
$$
From (9), $\|Dh'\|_2\le(4/3)\|h\|_2+\|T_f\|_2/2\le5 A\|f\|_2$. Since $|q'|\le2\sqrt{C/q_0}\le7a^{-1/3}$ and $q/D\le11a^{-1/3}$,
$$
\|u'\|_2\le \tfrac13(7\cdot 15/4+11\cdot5) A a^{-1/3}\|f\|_2
 \le28 A a^{-1/3}\|f\|_2.
$$
Together these prove the bound with $M$. The estimates extend by density to all $H^1_e$ variations in the slice. One may approximate $u$ by even polynomials and adjust their constant terms to preserve $\ell=0$ since evaluation is continuous.

### Fredholm step and the even gap

On $L^2$ with domain $H^1$,
$L=qK-[K,w]-X$ is self-adjoint, bounded below, with compact resolvent. In fact each smooth multiplier $z_1$ has bounded commutator with $K$ by the Fourier convolution estimate
$\|[K,z_1]\|_{2\to2}\le\sum_n |n||\widehat z_1(n)|$. Thus $L$ is a bounded symmetric perturbation of $\sqrt q K\sqrt q$, whose closed form has domain $H^{1/2}$ and whose operator domain is $H^1$ by invertibility of the multipliers. The same applies on each parity space. The map $L:H^1_e\to L^2_e$ is Fredholm of index zero by comparison with $q(K+1)$ and compact embedding. On adding the scalar input $b$ and the row $\ell$, the index remains zero by finite-rank perturbation. The bound just proved gives injectivity, hence surjectivity. Denote the inverse on data $(f,0)$ by $\mathcal T f=(b,u)$.

For $v_1\in H^1_e$ pair $v_1$ with $f=Lu+bG$ and take the supremum over unit $f$. This proves the dual bound of the theorem. In particular a normalized even kernel vector has $|\langle G,v_1\rangle|\ge1/(18A)$. Since $L1=-1-2G$, it has $|\langle v_1\rangle|\ge1/(9A)$. If two orthonormal eigenvectors lay in the stated open window, their span would contain a nonzero vector orthogonal to $G$, contradicting the dual bound. This controls multiplicities even when the even operator is invertible.

## 5. Removing the translation mode quantitatively

Write $r=-w_x$, so $Lr=0$ and $r>0$ on $(0,\pi)$. The argument below quantifies the odd-mode result of [BDT, §4.3]. On $(0,\pi)$, $r=\sqrt{C/q}\,p_0$. We first record
$$
\|r\|_{H^1}\le 4a^{-4/3},\qquad
r(x)\le16a^{-7/3}\|r\|_2\sin x .
\tag{12}
$$
Indeed $K\theta=p_0/(3D)$ gives $\|\theta'\|_2\le\|p_0\|_2/(3a)$ and by differentiation $\|\theta''\|_2\le4\|p_0\|_2/(9a^2)$. The bound $\|z_1\|_\infty\le2\|z_1\|_{H^1}$ follows by Cauchy–Schwarz since $\sum_{n\in\mathbb Z}(1+n^2)^{-1}<4$. Hence $\|\theta'\|_\infty\le2\|p_0\|_2/a^2$. The distance to the nearer endpoint is at most $\pi\sin x/2$, and $\sqrt{C/q_0}\|p_0\|_2\le\sqrt{\max q/q_0}\|r\|_2\le4a^{-1/3}\|r\|_2$. This proves the pointwise bound. The derivative formula
$r'=\sqrt{C/q}(j\theta'-p_0^2/(3D))$
gives the norm bound using $\sqrt{C/q}\le4a^{-1/3}$, $\|p_0\|_2\le1$ and $a+2/3\le1$.

For smooth odd $v_1=r y$, the quotient extends smoothly to the endpoints because $\theta$ vanishes simply there by the sine lower bound of Section 3. Let $d\omega=dx/\pi$ on $(0,\pi)$. The ground-state identity reads
$$
\langle v_1,Lv_1\rangle=
\frac12\iint
(C-w(x)-w(t))
\frac{\sin x\sin t}{(\cos x-\cos t)^2}
r(x)r(t)(y(x)-y(t))^2\,d\omega(x)d\omega(t).
\tag{13}
$$
Indeed the difference kernel of $K$ on the circle is $1/(1-\cos(x-t))$ with normalized measure, as is checked on Fourier modes using the integral of $(1-\cos(nx))/(1-\cos x)$. Folding odd functions gives half the difference of that kernel at $x-t$ and $x+t$, namely the displayed sine quotient. The off-diagonal coefficient of $L$ has the additional factor $C-w(x)-w(t)$. Subtract $\langle ry^2,Lr\rangle=0$ and symmetrize to get (13), cancelling all multiplication terms. Equivalently use symmetric circle cutoffs at separation $\varepsilon$ before folding and pass to the limit. The squared differences cancel the diagonal singularity, including the reflected pairs since $y$ extends evenly.

The first factor is at least $q_0$. The sine quotient is at least $\sin x\sin t/4$. By (12) the right side therefore dominates
$$
\gamma\left(\|v_1\|_2^2-\frac{|\langle r,v_1\rangle|^2}{\|r\|_2^2}\right).
\tag{14}
$$
Here the factor $1/\|r\|_2^2$ from the pointwise bound cancels the mass in the variance identity for the measure $r^2 d\omega$. Density gives (14) for $H^1_o$.

For $v_1\perp r$, this also yields
$$
\|v_1\|_{H^1}\le N_o\|Lv_1\|_2,\qquad N_o=14 a^{-2}/\gamma .
\tag{15}
$$
Indeed $\|v_1\|_2\le\|Lv_1\|_2/\gamma$, and $\|[K,w]\|_{2\to2}\le2\|r\|_{H^1}$ by the Fourier bound. Thus $\|v_1'\|_2\le a^{-2/3}(\|Lv_1\|_2+12a^{-4/3}\|v_1\|_2)$, proving (15).

## 6. Explicit exclusion of other arcs

Use $\|z\|=|b|+\|u\|_{H^1}$ for $z=(b,u)$. The residual at $(C+b,w+u)$ is exactly
$$
Lu+bG+\mathcal Q(z,z),\qquad
\mathcal Q(z,z)= bKu-uKu-\tfrac12 K(u^2).
$$
The symmetric polarization satisfies $\|\mathcal Q(z_1,z_2)\|_2\le4\|z_1\|\|z_2\|$. Indeed the symmetrized $uKu$ costs at most 2 times the product of the two profile norms, and $K(u_1u_2)/2$ costs at most 2 by the product rule and the embedding in Section 5. The mixed terms with scalar factors fit into the product of the sum norms.

Take
$$
R_e=\frac1{16M},\qquad
\rho=\frac{R_e}{4(1+8Ma^{-1/3})},\qquad
R_{\rm slice}=\min\{\rho/2,1/(16N_o)\}.
$$
For each $|t|\le\rho$ set $e_0=(0,1)$ and solve for even $z=t e_0+y$, $\ell(y)=0$, by the map
$$
y\longmapsto-\mathcal T\big(t L1+\mathcal Q(te_0+y,te_0+y)\big).
$$
Since $\|L1\|_2\le 1+2\|Kw\|_2=1+2\|r\|_2\le8a^{-1/3}$ by (1) and $\|r\|_2\le\sqrt{12}a^{-1/3}$, this maps $\|y\|\le R_e/2$ into itself. The two summands after applying $\mathcal T$ cost at most $R_e/4$ each. The Lipschitz constant is at most $8MR_e=1/2$. It defines a real analytic arc by the analytic implicit function theorem. Any even solution with $\|z\|<\rho/2$ has $|\ell(z)|\le2\|z\|<\rho$ by (1) and $0<k<1/2$, and $y=z-\ell(z)e_0$ lies in the contraction ball. Hence it lies on that arc. Moreover on any common $\ell$-fiber in the even ball of radius $R_e$, the distance between two points is at most $2M$ times the $L^2$ distance of their residuals, by the same Lipschitz estimate.

On the phase slice $\langle u,r\rangle=0$, decompose $z=z_e+(0,u_o)$ with $z_e=(b,u_e)$. The odd equation is
$Lu_o=-2\mathcal Q(z_e,(0,u_o))$. Thus (15) forces $u_o=0$ if $\|z\|<R_{\rm slice}$. For waves given without a phase condition, a smaller radius allows for translation.

Let $\widehat w(n)=\langle w(x)e^{-inx}\rangle$ and put
$$
W_1=|\widehat w(1)|=\pi^{-1}\int_0^\pi r(x)\sin x\,dx
\ge\frac{1-3a}{2592\pi^2}=:b_*,
\qquad
R_{\rm orbit}=\frac{R_{\rm slice}}{1+4\pi a^{-4/3}/b_*}.
$$
Here $\sqrt{C/q}\ge1/9$ by (1) and we used the bound on $U$ in Section 3. If a translate is within $\epsilon<R_{\rm orbit}$ in the sum norm, choose an additional shift $\alpha\in[-\pi,\pi]$ minimizing the $L^2$ distance to the reference wave. This minimum exists by compactness. Differentiating the squared distance, moving derivatives onto $w$ by translation, gives the phase condition. The triangle inequality gives
$W_1|e^{i\alpha}-1|\le\|w(\cdot+\alpha)-w\|_2\le2\epsilon$, hence $|\alpha|\le\pi\epsilon/b_*$. Its cost on the reference profile in $H^1$ is at most $|\alpha|\|r\|_{H^1}$, proving the assertion with $R_{\rm orbit}$. The first Fourier coefficient of the perturbed wave remains nonzero since $R_{\rm orbit}<b_*$. This excludes all proper subperiods of $2\pi$.

Finally $da(b,u)=-3a\ell(b,u)/q_0$ at the reference point. Thus $s$ is an analytic local parameter and the local solution arc is the primary arc. To justify the latter identification, on a small interval of the BDT trail the coordinate $s$ cannot repeat a value. A constant subinterval would repeat regular waves, and a nonconstant excursion returning to its starting level would repeat a level outside the countable set of singular levels, again contradicting regular injectivity. This is the local monotonicity argument of [E, §2.1]. The local orientations agree and the endpoint limits fix the increasing direction. The primary trail therefore fills a neighborhood of each base point on the arc.

For completeness, on the whole segment $|t|\le\rho$ the solutions constructed by contraction have norm of the increment at most $3R_e/4$, are nonflat and satisfy $q_{\rm new}(0)>0$ and $C_{\rm new}>0$. Indeed $R_e\le(1-3a)a^{7/6}/(16\cdot60\cdot18\cdot387072\pi^2)$ is less than $b_*$ and $q_0/10$, and the crest gap changes by at most $4R_e$. The part of the segment on the trail is relatively open by local uniqueness at each trail point and the preceding monotonicity argument. It is relatively closed since a sequence of such points has a subsequence with trail parameters tending to an interior parameter or to an end. The flat end and $a=0$ are excluded by the bounds just given. Thus the entire segment lies on the primary trail.

## 7. Signed spectral flow, including higher orders

The graph is analytic in $H^1_e$. Differentiating $F=0$ and its mean gives
$$
L\dot w=-\dot C G,\qquad m=-\langle w,Kw\rangle,\qquad
\dot m=-2\langle G,\dot w\rangle.
\tag{16}
$$
The extended derivative has one-dimensional kernel by Section 4, spanned by $(\dot C,\dot w)$ since $ds/ds=1$. Consequently $\ker L_e\ne0$ exactly at $\dot C=0$. There $\dot w\ne0$ spans the kernel and
$$
|\dot m|\ge\|\dot w\|_2/(9A)>0 .
\tag{17}
$$
This justifies the tangent argument $\phi$ in the theorem.

At such a point $s_*$ write $v_*=\dot w(s_*)$. The isolated eigenvalue has an analytic local continuation $\zeta(s)$ with an even real eigenvector $v(s)$, $v(s_*)=v_*$. Indeed the family is analytic $H^1\to L^2$ by the product bounds. Integrate the resolvent on a small enclosing circle, using its Neumann series there, and apply the rank-one projection to $v_*$. The remaining negative count is locally constant by compact resolvent and a locally uniform lower bound. For the latter, the local $H^1$ solution graph also agrees with the graph constructed in $H^2$ by the same implicit function theorem. The bordered derivative is an isomorphism there by bootstrapping $Ku=q^{-1}(f-bG+[K,w]u+Xu)$ at the smooth reference wave, using the smooth multiplier commutator bound on $H^1$. This gives locally bounded commutators and coefficients in the self-adjoint decomposition of Section 4.

Pair (16) with $v(s)$. Then
$$
\zeta(s)=\dot C(s)\left(-\frac{\langle G(s),v(s)\rangle}
                               {\langle\dot w(s),v(s)\rangle}\right)
=\dot C(s)\left(\frac{\dot m(s_*)}{2\|v_*\|_2^2}+O(|s-s_*|)\right).
\tag{18}
$$
The first equality is exact, including at the critical point. The second displays a nonvanishing factor. If
$C(s)=C_*+B_p(s-s_*)^p+O((s-s_*)^{p+1})$ with $p\ge2$ and $B_p\ne0$, the one-sided index difference (right minus left) is
$$
\Delta n_e=
\begin{cases}
-\operatorname{sgn}(B_p\dot m(s_*)), & p\ \text{even},\\
0,&p\ \text{odd}.
\end{cases}
\tag{19}
$$
Thus a two-sided change is equivalent to a strict turn. The speed parameter $\lambda=1/C$ has the same order and the opposite extremum type. When $p$ is odd there is no turn, even if the strict count at the point is smaller than on both sides. This statement allows such contacts without asserting they occur.

At a stationary point, differentiating (16) once more and using self-adjointness gives
$\ddot C\langle G,v_*\rangle=3\langle Kv_*,v_*^2\rangle$ there. Nonvanishing of this cubic is equivalent to quadratic order there. This recovers the conditional nondegenerate calculation in [DMP, §7.2]. Neither (18) nor (19) assumes that cubic is nonzero.

To fix the initial count, use the coefficient $t>0$ of $\cos x$ as the small-wave parameter. At $C=1$ the even derivative $K-1$ is invertible on the complement of $\cos x$. Solving the complementary equation and dividing the remaining scalar equation by $t$ gives an analytic speed graph, since the derivative in $C$ at the origin is one in first-cosine coordinates. The expansion is
$$
w=t\cos x+t^2(-1/2+\cos 2x)+O_{H^1}(t^3),\qquad
C=1+t^2+O(t^3).
$$
Indeed the quadratic forcing is $1/2+\cos 2x$. Its first mode vanishes, and at cubic order the first-mode coefficient of $wKw+K(w^2)/2$ is $1+0+0=1$ from the three products with the second-order profile. Thus $s=t+O(t^2)$ and $m=-t^2/2+O(t^3)$. Analyticity gives the initial quadrant in the theorem and excludes a locally constant speed anywhere by continuation. Singular points are isolated. The continuation of the even zero mode of the flat wave has negative eigenvalue for small $t>0$ by pairing $Lw_t=-C_tG$ with its eigenvector tending to $\cos x$. The numerator before the minus sign is $C_t(t/2+O(t^2))$ and the denominator tends to $1/2$. Together with the constant negative mode and the positive gap to the rest, this gives $n_e=2$.

Between vertical directions of $(\dot C,\dot m)$ both the index and the ceiling in the theorem are constant. Near $\phi_*=\pi/2+k_0\pi$, (18) says the small eigenvalue has the sign of $\dot C\dot m$, which is negative exactly when $\phi>\phi_*$ locally. At equality it contributes zero to the strict count. This is precisely the step of the ceiling, including tangencies from either side. Starting with the initial count proves the formula globally. As a consequence the lifted tangent tends to $+\infty$ by [BDT, §3.3], so the formula forces infinitely many strict turns. This last existence conclusion is already in [N].

All arguments use the deep-water multiplier at the prescribed period. No periodicity-doubling mode, truncated negative count or singular highest wave enters the proof.
