# Bulk disk excess with a variable equilibrium density

## 1. Statements

Use microscopic coordinates in the plane, with Lebesgue reference measure and density proportional to $\exp(-\beta H_N)$, where

$$
g(x)=-\log |x|,\qquad W(x)=N V(x/\sqrt N),\qquad
H_N=\sum_{i<j}g(x_i-x_j)+\sum_i W(x_i).
$$

Fix $\beta>0$, $\beta\ne2$. Suppose $V$ is smooth and grows at least as a positive power at infinity. Write $\mu$ for the probability equilibrium measure minimizing $\tfrac12\iint g\,d\mu\,d\mu+\int V\,d\mu$, $S$ for its support and $\zeta=g*\mu+V-\mathrm{const}$ for the effective potential, zero on $S$. Use the regular droplet hypotheses

* $\partial S$ is $C^{1,1}$ and $\Delta V$ is strictly positive on a neighborhood of $S$,
* $\zeta\ge c\min(1,\operatorname{dist}(\cdot,S)^2)$ for some $c>0$.

These are sufficient global assumptions for the thermal estimates below. In particular, in the bulk the blown-up equilibrium measure has density $b(x)=\Delta W(x)/(2\pi)$. Use $b$ also for the whole equilibrium density extended by zero outside $\sqrt N S$. Let $X=\sum_i\delta_{x_i}$, $B=B(z,R)$ and set

$$
 D=X(B)-\int_B b,\qquad Q=R^\alpha,\qquad
 I_B=\int_{\partial B}\sqrt{b(x)}\,ds(x).
$$

The centers $z/\sqrt N$ may vary in a compact subset of the interior of $S$. Unless stated otherwise take $R\to\infty$, $R=o(\sqrt N)$ jointly with $N\to\infty$. Our results are as follows.

**A. Superlinear excess.** For $1<\alpha<2$,

$$
 -\log P(D\ge Q)=(1+o(1))\,\frac{\beta\pi Q^3}{3 I_B^2}.
 \tag{1}
$$

In fact this holds for $Q/R\to\infty$, $Q/R^2\to0$ even if $R$ is of order $\sqrt N$, provided the entire rescaled closed disk stays in a fixed compact subset of the open droplet. Thus the coefficient can sample a genuinely nonconstant density along the circle. In the regime of PC-10363 it becomes $\beta/(12\pi b(z))$ multiplying $R^{3\alpha-2}$. At unit limiting density this coefficient is $\beta/(12\pi)$.

**B. Crossover.** For every fixed $x>0$ there are $0<c_x<C_x<\infty$ such that

$$
 c_x R\le -\log P(D\ge xR)\le C_x R .
 \tag{2}
$$

**C. Moderate excess.** Suppose in addition that $V$ is radial about the origin and $\inf_{\mathbb R^2}\Delta V>0$. For the disk at the origin, every $0<\beta<2$ and every $1/2<\alpha<1$,

$$
 c\,Q^2/R\le -\log P(D\ge Q)\le C\,Q^2/R.
 \tag{3}
$$

The right inequality also holds for displaced bulk disks in this radial model. For the general regular droplet and every fixed temperature considered here we obtain the right inequality in the particle-first sense

$$
 \liminf_{N\to\infty}P(D\ge Q)\ge \exp(-C Q^2/R)
 \quad\text{for all large }R.
 \tag{4}
$$

The joint conclusions also give the corresponding iterated bounds with lower and upper limits, by diagonal selection. For (1) normalize by the displayed leading cost before taking those limits. No uniqueness of a bulk process is needed. Constants can depend on the fixed model and bulk margins. The general moderate probability upper bound remains open here.

For example $V(y)=\pi |y|^2/2+\lambda |y|^4$ with $\lambda>0$ satisfies the assumptions and gives all three exponents at the origin for $0<\beta<2$. Indeed $rV'(r)$ increases from zero through one at the droplet edge. The disk density $\Delta V/(2\pi)$ up to that edge gives a constant total potential inside and derivative $V'(r)-1/r$ outside by radial integration, verifying the equilibrium and gap conditions. The centering is exactly $\pi R^2+4\lambda R^4/N$. Its second term can exceed $R^\alpha$ in the allowed joint limit.

### Relation to previous work

The [PC-90783 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5786) uses a quadratic trap. Bai [#6452](https://github.com/OpenRSI-Foundation/physics-commons/issues/6452) and Damböck [#6862](https://github.com/OpenRSI-Foundation/physics-commons/issues/6862), [#8825](https://github.com/OpenRSI-Foundation/physics-commons/issues/8825) have substantial results there. We use the ideas of integrated tilted first moments, localized translations, spectral transfer and annular transport from [Damböck's proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/tree/a898ea2aae0d02cb799fb1d65ba3ddc6cd713d42) (proof, bulk, linear and sign notes), and the smooth and discontinuous decomposition in [Bai's proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md). We give the estimates required here. No quadratic-trap tail theorem, universality conjecture or unverified extension above two is an input.

The [PCR-6452 thread](https://openrsi.foundation/openrsi-physics/data/records/threads/PCR-6452.json) also includes [#10643](https://github.com/OpenRSI-Foundation/physics-commons/issues/10643) on stationary DLR states and [#10961](https://github.com/OpenRSI-Foundation/physics-commons/issues/10961) on a prescribed point at $0<\beta<2$. If one accepts the fixed-window identification in the latter and the corresponding quadratic bounds, one can already transfer particle-first exponents in their common range. The deterministic threshold can be sandwiched using two fixed multiples of $Q$ before taking the radius limit. Fixed-window convergence alone gives no relative error on probabilities tending to zero for growing windows. Our proofs work directly with finite-volume laws, using a subsequential spectral argument only for (4).

The main changes are an angle-dependent screening width, flows preserving $b\,dx$ and a quantitative finite-volume centering argument for (3). The last uses the trace cancellation in Section 7 to estimate the mean without an infinite-volume identification. We claim no priority for the quadratic iterated-limit case.

## 2. Uniform local estimates

Use the following published inputs, with equation numbers from arXiv.

* [Armstrong–Serfaty, Thermal approximation, v5](https://arxiv.org/pdf/1912.13018v5), Lemmas 2.1–2.2, (1.11)–(1.12) and Theorem 1, especially (1.21)–(1.26).
* [Armstrong–Serfaty, Local laws, v3](https://arxiv.org/pdf/1906.09848v3), Theorem 1, (1.11)–(1.18), (5.16) and Appendix B. We call this paper AS.

Let $W_t=W-t\phi$, $0\le t\le1$, for smooth perturbations supported in the bulk, meaning a fixed compact subset of the open droplet in macroscopic coordinates. Require throughout that

$$
 b_t=b-t\Delta\phi/(2\pi)
 \quad\text{is bounded above and bounded away from zero on that compact set}.
 \tag{5}
$$

All bounds are uniform in $N,R,t$ for fixed bounds in (5). No higher derivative of the macroscopic tilted potential is presumed uniformly bounded. Use $P_t,E_t$ for this law and $m_t$ for its thermal density of mass $N$. The thermal parameter in macroscopic variables is $\beta N$. The two lemmas apply separately for each potential $W_t(\sqrt N\,\cdot)/N$ by smoothness and growth. Scaling the thermal equations gives

$$
 g*m_t+W_t+\beta^{-1}\log m_t=\mathrm{const},
 \qquad \Delta\log m_t=\beta(2\pi m_t-\Delta W_t).
$$

The densities are positive and smooth by the equation and interior regularity. Apply the uniform part of the thermal theorem only to the fixed $V$. Then $m_0$ is bounded globally, bounded below on $\sqrt N S$, and has mass $O(\sqrt N)$ outside it. Also $\int |x|^2 m_0(x)\,dx=O(N^2)$ by (1.21) and growth. In compact bulk regions $m_0=b+o(1)$ uniformly. For a direct verification, $u=\log(m_0/b)$ is bounded there and satisfies $(\Delta-a)u=-\Delta\log b$ with $a=2\pi\beta b(e^u-1)/u\ge c>0$ by continuity at zero. The right side is $O(N^{-1})$. On a square of half-side $d\asymp\sqrt N$ centered at the point in a slightly larger bulk region, compare $\pm u$ to
$C/N+C\sum_{j=1}^2\cosh(\sqrt c\,y_j)/\cosh(\sqrt c\,d)$ in centered coordinates. The maximum principle proves the assertion.

It follows that $a_t=1-t\Delta\phi/(2\pi m_0)$ lies between positive constants $c_0,C_0$ everywhere. For $w=\log(m_t/m_0)$,

$$
 \Delta w=2\pi\beta m_0(e^w-a_t).
$$

At fixed $N,t$ the function $w$ is bounded. Indeed the Euler equation, finite logarithmic moment and $|x-y|\le(1+|x|)(1+|y|)$ give $m_t(x)\le C_{N,t}(1+|x|)^{\beta N}e^{-\beta W_t(x)}$. Splitting at $|y|=|x|/2$ and using local integrability of $g$ now gives $g*m_t=-N\log|x|+O_{N,t}(1)$ at infinity. The same holds at zero tilt. Thus $(w-\log C_0)_+$ is a bounded subharmonic function on the plane, hence constant, and the equation rules out a strictly positive constant. Apply the same argument to $(\log c_0-w)_+$ to get $c_0 m_0\le m_t\le C_0 m_0$.

This verifies the AS assumptions on $\sqrt N S$. In (1.11) the exterior mass is $O(\sqrt N)$, in (1.12) Jensen's inequality and the second moment give the lower bound $-C N^2\log N$, and (1.13) follows from the moment and density bounds. Fixed sufficiently large squares in our bulk have distance of order at least $\sqrt N$ from the edge, sufficient for AS (1.16). Define $h_t=g*(X-m_t)$, with density times area understood in measure expressions. For each unit square $C$ there and fixed $p<\infty$,

$$
 \|X(C)\|_{L^p(P_t)}+
 \left\|\int_C|\nabla h_t|\right\|_{L^p(P_t)}\le C_p .
 \tag{6}
$$

Indeed AS (1.18) controls counts on a larger fixed square. The truncated field has bounded moments of its squared integral norm there by (5.16), equivalently (1.17) and (B.8) with the count correction. Each deleted field of radius at most one costs at most $2\pi$ in integrated absolute value and only particles in the enlarged square contribute. Use Cauchy–Schwarz for the truncated part.

In the bulk put $\sigma=X-b$, $H=g*\sigma$. The equilibrium identity gives

$$
 \nabla H=\nabla h_t+t\nabla\phi-\beta^{-1}\nabla\log m_t .
 \tag{7}
$$

The last term is bounded there by the unit-ball interior gradient estimate for Poisson's equation since both $\log m_t$ and its Laplacian are bounded. In particular (6) holds with $H$ for tilts of bounded gradient. For any $\phi$ satisfying (5), the field of $X-b_t$ has the bound (6), since $g*(-\Delta\phi/(2\pi))=\phi$. Consequently, for a smooth test $f$ supported in the bulk,

$$
 E_t\left| X(f)-\int f b_t\right|
 \le C\sum_C\sup_C|\nabla f|,\qquad
 E_t\left|X(B)-\int_B b_t\right|\le CR .
 \tag{8}
$$

Here $X(f)=\int f\,dX$ and the sum uses a unit grid. Integrate by parts once for the first inequality. For the second, smooth at width one and bound the correction by the count and background mass in that collar. The same proof applies to translated bulk disks of radius at least two.

## 3. The boundary integral in (1)

Write $s$ for arclength around the circle and $d=|x-z|-R$ for signed normal distance. Put

$$
 p(s)=2\pi b|_{\partial B}(s),\quad
 a=\frac{2\pi Q}{\int_{\partial B}\sqrt p\,ds},\quad
 h(s)=a/\sqrt{p(s)},\quad J=a^2 Q/6.
$$

Then $a\asymp Q/R\to\infty$, $a=o(R)$ and $J=\pi Q^3/(3I_B^2)$. Use a fixed smooth one-variable function $F$, constant sufficiently far to the left and zero sufficiently far to the right, with $F''\le1-\epsilon$ for some fixed $\epsilon>0$. Set

$$
 \phi=a^2 F(d/h(s)).
$$

It extends by constants outside the collar. We have $p'=O(R^{-1})$, $p''=O(R^{-2})$ by smoothness and $R=O(\sqrt N)$. In the collar $|d|=O_F(a)$ the area element is $(1+d/R)\,ds\,dd$, the tangential derivative of $\phi$ in an orthonormal frame is $O_F(a^2/R)$, and

$$
 \partial_d\phi=a\sqrt p\,F'(d/h),\qquad
 \Delta\phi=p F''(d/h)+O_F(a/R),\qquad
 2\pi b=p+O_F(a/R).
$$

Indeed the normal curvature term is $\partial_d\phi/(R+d)$ and the tangential term is $(1+d/R)^{-2}\partial_s^2\phi$. This verifies (5) for large $R$ with constants depending on $F$. Define $Y=X(\phi)-\int\phi b$ and $K=(4\pi)^{-1}\int|\nabla\phi|^2$. Changing normal variable to $u=d/h$ gives

$$
 K=\frac{a^2Q}{2}\int_{\mathbb R}(F')^2\,du+o_F(J).
$$

By (8), $E_t|Y-2tK|\le C_F R a^2$, since $\int\phi(b_t-b)=2tK$ and only $O_F(Ra)$ unit squares meet the gradient support. The derivative of $\log E e^{\beta tY}$ is $\beta E_tY$ at fixed finite $N$, so

$$
 \log E e^{\beta Y}=\beta K+O_F(Ra^2),\qquad
 E_1\left|\log(dP_1/dP)-\beta K\right|\le C_F R a^2.
 \tag{9}
$$

Both errors are $o_F(J)$, including when the ratio $Q/R$ grows slowly.

For the ideal profile let $G_L(u)=\tfrac12(L-u_+)_{+}^{2}$. Its distributional second derivative is $\mathbf{1}_{(0,L)}-L\delta_0$. Let $Z$ have a smooth probability density supported in $(0,1)$, used solely for convolution. For $0<\epsilon<1/10$ take

$$
 F_+(u)=(1-\epsilon)\mathbb E G_1(u-\epsilon Z),\qquad
 F_*(u)=(1-\epsilon)\mathbb E G_{1+4\epsilon}(u+\epsilon Z).
$$

Both meet the curvature condition. As $\epsilon\downarrow0$, both derivative square integrals tend to $1/3$ by dominated convergence. Thus $K/J$ tends to one in the successive large-radius and small-$\epsilon$ limits.

For $F_+$ the potential is constant inside the disk and nonnegative outside. On $D\ge Q$,

$$
 Y\ge a^2 Q F_+(0)-\int_{B^c}\phi b
 =a^2 Q\left(F_+(0)-\int_0^\infty F_+(u)\,du+o_F(1)\right).
$$

The difference in parentheses tends to $1/2-1/6=1/3$. Markov's inequality with (9) gives $\liminf(-\log P(D\ge Q))/J\ge\beta$.

For $F_*$ we have $-F_*'(0)\ge(1-\epsilon)(1+3\epsilon)\ge1+\epsilon$. The divergence theorem gives $\int_B(b_1-b)=-QF_*'(0)$ exactly. By (8) and $Q/R\to\infty$, $P_1(D\ge Q)\to1$. By (9) the log likelihood is at most $\beta K+\epsilon J$ with $P_1$-probability tending to one. Integrating $dP/dP_1$ on the intersection and then letting $\epsilon$ decrease gives the reverse bound in (1).

The same lower-probability construction works for $Q=MR$ with a sufficiently large **fixed** $M$. Fix $\epsilon$ first. All constants in (5), (8) and the $O_F(Ra^2)$ terms can be chosen independently of $M\ge1$ once $R$ is sufficiently large depending on $M$. The tilted miss probability is at most $C_F/(\epsilon M)$ and the likelihood failure probability at most $C_F/(\epsilon M)$. Choose their sum below $1/2$ and $M\ge x$. Since $K+J=O_M(R)$, this proves the right side of (2).

## 4. Localized variations in the inhomogeneous gas

In Sections 4–5 allow $W_t=W-t f$ with a smooth bulk cutoff $f$ of uniformly bounded first and second derivatives and $|t|$ small enough for (5). The constants may depend on those derivative bounds. In the bulk the one-point density is bounded and for $|x-y|\le 2$ the two-point factorial density satisfies

$$
 \rho_2(x,y)\le C |x-y|^\beta .
 \tag{10}
$$

To see the first assertion, before integrating out the other particles multiply the density in one variable by $\exp(C|x-x_0|^2)$ with $4C\ge\beta\sup\Delta W_t$ locally. Its logarithm is subharmonic, so the density with this multiplier is subharmonic as well. A unit-disk average and (6) suffice. For the second, first divide out the mutual factor $|x-y|^\beta$. Apply the same averaging in both variables, one over a unit disk and the other over an annulus of radii 5 and 6 about the respective evaluation points. The averaged variables are separated by at least two, so restoring the factor costs a bounded multiplier. Local second count moments give (10). Unit-disk averages without division also bound $\rho_2$ for any two bulk points.

For a smooth vector field $v$ supported in the bulk let $L_v=\sum_i v(x_i)\cdot\nabla_i$ and write

$$
 A_v=\tfrac12\iint_{x\ne y}\nabla g(x-y)\cdot(v(x)-v(y))\,d\sigma(x)d\sigma(y).
$$

Omit all atomic self-pairs. Expansion and $\nabla(g*b)=-\nabla W$ on the support give

$$
 L_v H_N=A_v+\int b v\cdot\nabla H,\qquad
 E_t L_v Y=E_t(Y S_v),\qquad
 S_v=\beta L_v(H_N-t X(f))-X(\operatorname{div}v).
 \tag{11}
$$

The last identity is change of variables along the simultaneous flow. In particular $E_t S_v=0$ and $E_t S_v^2=E_t L_v S_v$. At fixed $N$ logarithmic pair derivatives along smooth flows through second order are bounded by Lipschitz differences of velocities and accelerations. This justifies the identities by differentiation off the null collision set. If $\operatorname{div}(b v)=0$, the integral in the first identity vanishes and the flow preserves $b\,dx$. In this case

$$
 L_v A_w=A_{Dw\,v}+T(v,w),\qquad
 T(v,w)=\tfrac12\iint_{x\ne y}D^2g(x-y)[v(x)-v(y),w(x)-w(y)]\,d\sigma(x)d\sigma(y).
 \tag{12}
$$

Here $Dw$ denotes the Jacobian. Both the particles and background can be moved inside the double integral, whose differentiated kernel is bounded near the diagonal.

We give details of the size estimates used below. A field of scale $l\ge1$ is supported in $B(p,2l)$ with derivatives through order three bounded by $C_j l^{-j}$, including order zero. Take all enlargements used in the estimates in the bulk. For such fields,

$$
 \|A_v\|_2\le C l\log(2l),\qquad
 \|T(v,v)\|_2+\|A_{Dv\,v}\|_2\le C\log(2l).
 \tag{13}
$$

All norms here are under $P_t$. We first record a far-field bound. For a smooth scalar $k$ zero on $B(p,l)$, constant outside $B(p,2l)$, with $|k|+l|\nabla k|\le C$,

$$
 \left\|\sup_{B(p,l/2)}|\nabla^{j+1}g*(k\sigma)|\right\|_q
 \le C_{j,q} l^{-j}
 \quad(j\ge0,\ 1\le q<\infty).
 \tag{14}
$$

Convolve with a radial smooth unit-mass bump of radius $l/4$, which leaves the harmonic function unchanged on the indicated smaller ball. For the constant part of $k$ use the derivative of order $j$ of that bump against $\nabla H$. For the compact remainder integrate by parts once against $\sigma=-\Delta H/(2\pi)$. The source derivative of the mollified kernel times this weight, including differentiation of the weight, is bounded by $C_j l^{-2-j}$ by scaling. Both estimates now follow by (6)–(7) on $O(l^2)$ squares.

For (13) cut off each variable by a smooth $\xi$ equal to one on $B(p,4l)$ and zero outside $B(p,8l)$ at scale $l$. On this local part let $k=1$ for $A_v$ and $k=2$ for the other two kernels. Within distance two of the diagonal the kernel costs $O(l^{-k})$, giving $O(l^{2-k})$ in $L^2$ by local count moments. Use smooth dyadic shells of distances $s$ to $4s$ from one to $O(l)$ elsewhere. On each shell the mixed derivative in the two variables of the cut-off kernel is at most $C l^{-k}s^{-2}$. Indeed $v(x)-v(y)=O(s/l)$, the acceleration difference is $O(s/l^2)$, and differentiating the kernel of $g$ or the shell cutoff costs a factor $O(1/s)$. Integrate once by parts in each variable. At most $O(l^2s^2)$ pairs of unit squares contribute, each pair of integrated fields bounded in $L^2$ by (6)–(7) with fourth moments. This costs $O(l^{2-k})$ per scale.

In the remaining part only one velocity can be nonzero. By symmetry the resulting single integrals against $\sigma$ have integrands $v\cdot\nabla H_e$, $(Dv\,v)\cdot\nabla H_e$ or $D^2H_e[v,v]$ with $H_e=g*((1-\xi)\sigma)$. By (14) the suprema of their first derivatives are $O(l^{-k})$ in $L^4$. Integrating against $\sigma$ by parts once proves (13). The same argument gives bounds for two different fields on the same scale by polarization.

For a field of scale $l$ preserving $b\,dx$ we thus have at zero tilt

$$
 E S_v^2\le C\log(2l).
 \tag{15}
$$

Indeed (12)–(13) control $L_v^2 H_N$, and $L_v X(\operatorname{div}v)$ costs $O(l^{-2})$ per particle in the support. At nonzero tilt add at most $C|t|l^2$.

## 5. Vanishing tilts and the linear upper tail

We need a qualitative local fact. Along any sequence with $N\to\infty$, $t\to0$, and observation points $p$ in a compact bulk region such that $b(p)\to b_*$, every subsequential local limit seen from $p$ is stationary with intensity $b_*$. The cutoffs $f$ can vary subject to the bounds in Section 4. This is a finite-volume adaptation of the translation argument in the linear and sign notes of #6862.

Fix a unit vector $e$ and a smooth divergence-free field $u$ equal to $e$ on the unit disk and zero outside the disk of radius two. Take the rotated gradient of a cutoff times a linear function. Define

$$
 v_l(x)=\frac{b(p)}{b(x)}u((x-p)/l).
$$

Extend by zero. These are scale-$l$ fields with $\operatorname{div}(b v_l)=0$. For fixed $m\ge8l$, along the sequence,

$$
 |E_t S_{v_l} S_{v_m}|\le C l/m+o_{l,m}(1).
 \tag{16}
$$

Indeed use $E_t L_{v_l} S_{v_m}$ and (12). The tilt terms tend to zero at fixed scales. The term from $L_{v_l}X(\operatorname{div}v_m)$ tends to zero since on the smaller support $v_m$ tends in $C^2$ to $e$. Likewise $Dv_m\,v_l$ tends to zero there with its derivatives, so its $A$ term tends to zero by (13). In $T$ replace both fields by their unweighted versions $u_l,u_m$. For fixed scales the errors tend to zero by the same-scale bilinear bound at scale $m$ (the ratio $m/l$ is fixed here) and local smooth convergence of $b(p)/b$. Now $u_m=e$ on the smaller support, so the remaining expression is

$$
 \int d\sigma(x)\int d\sigma(y)\,
 D^2g(x-y)[u_l(x),e-u_m(y)] .
$$

There is no diagonal singularity. By (14) with scale $m$ the $x$ derivative of the integrand after the inner integration has supremum bounded in $L^2$ by $C((lm)^{-1}+m^{-2})$. Integration by parts in $x$ costs $O(l^2)$ by (6)–(7), proving (16).

Take $l_j=8^j l_0$, $H_M=\sum_{j=1}^M 1/j$ and $v=H_M^{-1}\sum_{j=1}^M v_{l_j}/j$. From (15)–(16),

$$
 \limsup E_t S_v^2\le C_{l_0}/H_M .
$$

The diagonal sum before normalization is bounded by $C_{l_0}\sum_{j\le M} j^{-1}$, and the off-diagonal sum by $C\sum_{j<k}8^{j-k}/(jk)<\infty$. Take the sequence limit before increasing $M$.

Local tightness and uniform integrability of counts follow from (6). In centered coordinates apply (11) to $Y=\exp[-X(F(\cdot-se))]$ for a nonnegative smooth compactly supported $F$, with its translates for bounded $s$ all inside the radius $l_0$ disk. There $v=e+o(1)$ uniformly, so $d E_tY/ds=-E_t L_vY+o(1)$ by the count bound. Integrate in $s$, pass to any local limit and then let $M\to\infty$. Laplace functionals are invariant under translations. The stationary intensity equals $b_*$ by (8) at fixed large disk radius $L$, division by $\pi L^2$ and then $L\to\infty$. In passing counts to the limit one may use that stationary finite intensity gives zero mass to circles.

We next show $E_t D=o(R)$ as $R\to\infty$, $t\to0$, when $\nabla f$ is supported in a collar of fixed width around $\partial B$. Let $F_L$ be a disk cutoff with transition in $|d|\le L$, with $j$th derivatives bounded by $C_j L^{-j}$ through order four. First hold $L\ge2$ fixed. In (11) use $w=\nabla F_L/b$, giving

$$
 L_w H_N=A_w+2\pi\int F_L\,d\sigma .
$$

A smooth scale-$L$ partition of unity on the collar splits $w$ into $O(R/L)$ fields of scale $L$ times $1/L$. Such a partition is obtained by normalizing a grid of overlapping translates of a smooth bump by their positive sum. By (13) the $A_w$ term costs $O(R\log(2L)/L)$ in mean absolute value. The divergence and tilt terms in (11) cost $O(R/L)$ and $O(|t|R/L)$ respectively. Therefore

$$
 \left|E_t\int F_L\,d\sigma\right|\le C R\log(2L)/L.
$$

The signed replacement error for the sharp disk is $o_L(R)$ with $L$ fixed. To see this, cover the collar by $O_L(R)$ unit grid squares. The error against $E_t X-b$ in each square tends uniformly to zero. Otherwise recenter at offending squares and extract a subsequence with converging normals, signed distances and background values. On the fixed square the tests converge off a straight line and the square edges, and the local expected measures converge weakly there to constant density by the preceding argument. The uniform one-point bound controls arbitrarily thin neighborhoods of the exceptional sets. This contradicts a nonvanishing error. Sending $L$ to infinity proves the mean assertion.

Use now a smooth majorant $f$ of $\mathbf{1}_B$ in $[0,1]$ with outer transition of fixed width $\lambda\le1$. The one-point bound preceding (10) can be taken independent of $\lambda$ by requiring $|t|\|\Delta f\|_\infty\le c$ and using fixed bounds in (5). Thus $E_t X(f)-\int_B b\le C\lambda R+o(R)$ along sequences $t\to0$ for each fixed $\lambda$. Choose $C\lambda<x/4$. There exists $t_*>0$ such that for all sufficiently large indices along any given joint sequence, and $0\le t\le t_*$, the difference is at most $xR/2$. Failure would give a subsequence with $t\to0$ contradicting this estimate. The constants may be taken uniform by the same contradiction over sequences. Integrate the logarithmic moment derivative for $\beta t(X(f)-\int_B b)$ to $t_*$ and use Markov. This gives $P(D\ge xR)\le\exp(-\beta t_*xR/2)$, completing (2).

## 6. Two estimates for the moderate range

For this section $0<\beta<2$. We include proofs to specify the uniformity in the external weight.

**A variance bound for bounded linear statistics.** For our finite-particle law, including any bounded one-body change to its energy,

$$
 \operatorname{Var} X(f)\le E X(f^2) - (E X(f))^2/N .
 \tag{17}
$$

This is the inequality from #6452, Theorem 2.2. Here is an alternative induction. On a finite set of distinct sites of size at least $N$ take any positive site weights, times the product of pair distances to power $\beta$, on ordered distinct samples. For two labels put $Kf(x)=E(f(x_2)\mid x_1=x)$. This is a self-adjoint Markov matrix for the common marginal. For $N=2$ the quadratic form of $K$ in this inner product is proportional to that of $(|x_i-x_j|^\beta)_{ij}$ on vectors multiplied by site weights. The latter form is nonpositive on the zero-sum hyperplane, by integrating $1-\exp(-s|x-y|^2)$ against a positive multiple of $s^{-1-\beta/2}ds$ (the Gaussian matrix is positive semidefinite by Fourier transformation). Thus the only positive eigenvalue is the constant mode.

For $N\ge3$ conditioning on one label leaves the same class with $N-1$ particles on the remaining sites. By induction the conditional covariance between $f$ on two different remaining labels is nonpositive. Consequently $\langle f,Kf\rangle\le\|Kf\|^2$ by exchangeability. Every eigenvalue satisfies $\lambda\le\lambda^2$. The eigenvalue one is simple since every off-diagonal entry is positive. This proves nonpositive covariance between distinct labels for centered $f$ and hence (17) by expansion. To pass to the plane first truncate to a box and discretize the one-body measure on a refining grid by assigning each cell mass to its center. Repeated labels have zero interaction weight. For bounded continuous $f$ convergence follows by uniform continuity on the box, then by dominated convergence as the box expands. Approximate bounded measurable $f$ in the one-point marginal's $L^2$ using bounded continuous functions.

For $|\psi|\le1$ supported on $A$, this implies

$$
 \log E\exp(t[X(\psi)-E X(\psi)])\le C t^2 E X(A),\quad |t|\le1 .
 \tag{18}
$$

Indeed the second derivative is bounded by the tilted mean of $X(A)$. The derivative of that mean is a covariance with $X(\psi)$, bounded in absolute value by the mean itself by (17) and Cauchy–Schwarz. Integrate twice.

**A gradient bound in a radial trap.** For a smooth radial microscopic trap $U$ with $\Delta U\ge c>0$ everywhere, and real symmetric observables $Y$,

$$
 \operatorname{Var} Y\le C_{\beta,c}\, E \sum_i|\nabla_i Y|^2 .
 \tag{19}
$$

Here and below symmetric means invariant under particle permutations. We use the rotation argument of [Boursier–Leblé, Sections 4.5–4.8](https://arxiv.org/pdf/2611.17174v1) and smooth regularization as in #6452. For clarity the needed estimate follows directly from the classical smooth weighted $\bar\partial$ inequality. Write $P(z)=\prod_{i<j}(z_i-z_j)$ of degree $d=N(N-1)/2$ and use reference weight $e^{-\Phi}$ on $\mathbb C^N$, where

$$
 \Phi=\beta\sum_i U(z_i)
       +\frac{2-\beta}{2}\sum_{i<j}\log(|z_i-z_j|^2+\eta^2),\qquad \eta>0.
$$

Its complex Hessian is at least $\beta c I/4$. Denote by $E_\eta$ expectation with weight $|P|^2 e^{-\Phi}$ normalized. For a smooth compactly supported symmetric function $Y$ in a single rotation mode $k\le0$ (it acquires the factor $e^{ik\theta}$), center it for $k=0$. Then $P Y$ is orthogonal in $L^2(e^{-\Phi})$ to all entire square-integrable holomorphic functions. Indeed only the antisymmetric part of degree $d+k$ can contribute by permutation and rotation symmetry. An antisymmetric polynomial is divisible by $P$, so the part vanishes or is a multiple of $P$ removed by centering.

The minimum-norm estimate for $\bar\partial$ on $\mathbb C^N$ therefore gives

$$
 E_\eta |Y|^2\le \frac{4}{\beta c}E_\eta\sum_i|\partial_{\bar z_i}Y|^2.
$$

For the classical estimate see [Raban, Lecture 28, Theorem 1.1 and its weighted duality proof](https://pillowmath.github.io/Math%20246C/Lec28.pdf). In brief, the squared adjoint and next differential norms on smooth compactly supported $(0,1)$ forms sum to the squared antiholomorphic derivative norms plus the integrated Levi form by parts. The latter dominates $(\beta c/4)$ times the weighted squared norm. Cutoffs and local smoothing give the estimate on the closed operator domains. Restricting to closed forms and using Hilbert space duality gives a solution with this reciprocal squared-norm bound. Orthogonality makes $P Y$ the minimal solution with datum $P\bar\partial Y$.

For a real function the squared norms of opposite modes agree. Sum the preceding bounds over nonpositive modes and double, using Parseval also for the gradient (rotation is isometric for the gradient inner product). Let $\eta\downarrow0$ by dominated convergence since $|P|^2e^{-\Phi}\le |P|^\beta e^{-\beta\sum U}$. This proves (19). Usual spatial cutoffs extend it to bounded smooth observables with finite right side. For example, cut off smoothly in the full configuration norm at scale tending to infinity. The extra gradient term tends to zero in square mean. We give the collision approximation for the one nonsmooth application below. This argument uses no decay of correlations.

## 7. A finite-volume centering bound

Assume now the radial and Laplacian conditions of C and $0<\beta<2$. We prove, even for displaced bulk disks,

$$
 |E D|\le C\sqrt R\,\log^{3/2}(2R).
 \tag{20}
$$

All estimates in this section are at zero tilt. Write $B_r=B(z,r)$. Let $\chi$ be a smooth disk cutoff equal to one inside $B_{R-1}$ and zero outside $B_{R+1}$, with bounded derivatives through order four. Put $w_j=\chi e_j$, using the two coordinate vectors $e_j$. We first establish

$$
 \operatorname{Var} A_{w_j}\le C R\log^2(2R).
 \tag{21}
$$

**Derivative estimate.** Fix $w=w_j$. At a particle $x=x_i$ the gradient in that particle of $A_w$ is

$$
 \int_{y\ne x}
 \left( D^2g(x-y)(w(x)-w(y))+(Dw(x))^\top\nabla g(x-y)\right)d\sigma(y).
 \tag{22}
$$

The velocity difference removes the contact term in the distributional Hessian. Equivalently, differentiate away from a small disk in the background integral. Its boundary term is $O(\text{radius})$ since the original kernel is bounded. At fixed $N$, $A_w$ is bounded and smooth off collisions, also by expanding the mixed terms as potentials of $b$ in the bulk and of the smooth compactly supported $wb$. To apply (19), cut out interparticle distances below $\eta$ with smooth symmetric cutoffs rising to one at $2\eta$. For fixed $N$ the probability of such a close pair is $O_N(\eta^{2+\beta})$ by the explicit pair factor, polynomial growth of the other pair factors and confinement. Thus the squared-gradient cost of the cutoff is $O_N(\eta^\beta)$. After the finite gradient estimate that follows, dominated convergence for the other gradient terms proves applicability of (19).

We estimate the mean sum over particles of the squared norm of (22). All constants hereafter are uniform. Use a smooth local cutoff for $|x-y|\le2$, equal to one below one. This piece vanishes away from a fixed collar. Its absolute kernel is bounded by $C/|x-y|$. Per unit square in the collar the expected sum of its squares after integration is bounded. Indeed the background is integrable against this singularity. For the particle part bound the sum of the squares by a constant times the local count times the sum over local ordered distinct pairs of $|x_i-x_k|^{-2}$ at distance at most two. For any $1<p<1+\beta/2$, the latter sum has bounded $L^{p'}$ norm for $1<p'<p$ by

$$
 \sum_{\text{pairs}} r^{-2}\le
 (\#\text{pairs})^{1-1/p}\left(\sum_{\text{pairs}}r^{-2p}\right)^{1/p},
$$

(10), all count moments and Hölder. This handles $O(R)$ squares.

For $x\in B_{2R}$ use first a smooth cutoff $\xi(y)$ equal to one on $B_{4R}$ and zero off $B_{8R}$ with derivatives at scale $R$. The complementary portion of (22) is bounded in supremum in $L^4$ by $C/R+C|Dw(x)|$ in the sense of separate coefficient bounds, by (14). For the part with $\xi$ away from the diagonal, integrate once in $y$ against $\sigma$ by parts. On a dyadic shell of radius $s\ge1$ to $4s$ the differentiated kernel, including the cutoffs, is bounded by

$$
 C s^{-3}|w(x)-w(y)|+
 C s^{-2}(|Dw(y)|+|Dw(x)|).
$$

On a unit square of $x$ values the possible $y$ values meet $O(s^2)$ unit squares, only $O(s)$ of them in the width-two transition band, by circle geometry. This last count follows by bounding the length of a circle inside a ball of radius $O(s)$ by $O(s)$ and thickening by a fixed amount. Thus by (6)–(7) the $L^4$ norm of the supremum over the $x$ square costs at most $C/s+C\sup|Dw|$ per shell. For distance $d_0$ of the square from the circle greater than ten, all shells with $4s<d_0-1$ vanish. Summing, the bound including the exterior is $C\log(2R)$ within distance ten and $C/(1+d_0)$ otherwise. Multiply the square of the supremum by the count and take expectation using Cauchy–Schwarz. Each unit interval of $d_0$ meets $O(R)$ squares, giving $O(R\log^2(2R))$.

For $r=|x-z|\ge2R$, only the Hessian times $-w(y)$ remains. Integration by parts over its support gives an $L^4$ supremum bound $C(R/r^2+R^2/r^3)$ on each shell $r\le|x-z|\le2r$, since $Dw$ is supported on $O(R)$ squares. For shells up to a small fixed multiple of $\sqrt N$ the count has $L^2$ norm $O(r^2)$ by (6), so the dyadic sum costs $O(1)$. For larger distances use the same supremum bound with lower radius $c\sqrt N$ and the deterministic count $N$, at cost $O(R^2/N)$. These estimates prove (21) by (19).

**Trace cancellation.** Choose two smooth fields $v_j$ preserving $b\,dx$, equal to $e_j/b$ on $B_{3R}$, supported in $B_{6R}$, using the rotated gradient construction of Section 5. They have scale $3R$, since $|\nabla^k b|\le C_k N^{-k/2}$ in this region. Therefore $\|S_{v_j}\|_2\le C\sqrt{\log(2R)}$ by (15). Put $u=\nabla\chi/b$. By (11)–(12),

$$
 E A_u=\sum_{j=1}^2 E[(A_{w_j}-E A_{w_j}) S_{v_j}]
              - E\sum_{j=1}^2 T(v_j,w_j).
 \tag{23}
$$

Indeed $\sum_j Dw_j\,v_j=u$. The first sum is $O(\sqrt R\log^{3/2}(2R))$ by (21). For the second, when both points are in $B_{3R}$, the summed integrand contains

$$
 (\chi(x)-\chi(y))(b(x)^{-1}-b(y)^{-1})\operatorname{tr}D^2g(x-y)=0
 \quad (x\ne y).
$$

When only $x$ is in the support of $\chi$ the term with $v_j(x)$ cancels for the same reason. By symmetry the remaining integral is
$-\int\chi(x) K(x)\,d\sigma(x)$, where

$$
 K(x)=\sum_j\int \omega(y)D^2g(x-y)[v_j(y),e_j]\,d\sigma(y)
$$

uses a smooth scale-$R$ cutoff $\omega$ vanishing on $B_{2R}$ and one outside $B_{3R}$, since the removed sum vanishes off the diagonal. There is no singular kernel in this cutoff definition. Integrate once by parts in $y$. The support uses $O(R^2)$ squares, the differentiated kernel is $O(R^{-3})$ and one further $x$ derivative costs $O(R^{-1})$ more. Hence $K,\nabla K$ on the support of $\chi$ have $L^2$ supremum bounds $C/R,C/R^2$. Integration by parts in $x$ now costs $O(1)$ in expectation, using $O(R)$ squares for $\nabla\chi$ and $O(R^2)$ for $\chi$. This proves the claimed control of (23).

For every bounded Lipschitz field $F$ with bounded first derivatives supported on a fixed-width collar, (11) applied to $X(b F_j)$ gives

$$
 E X(\operatorname{div} F)=
 \sum_j E[(X(bF_j)-E X(bF_j)) S_{v_j}]
             -E X(F\cdot\nabla\log b)
 = O(\sqrt{R\log(2R)}+R/\sqrt N).
 \tag{24}
$$

Here (17) bounds each variance by $O(R)$ and smooth approximation is allowed by the bounded one-point density. Use (24) with $F=u$. Now (11) at zero tilt yields

$$
 2\pi E\int\chi\,d\sigma=\beta^{-1}E X(\operatorname{div}u)-E A_u.
$$

Finally take $\chi$ to be the convolution of $\mathbf{1}_B$ with a smooth radial probability bump of radius one. The radial difference $k=\mathbf{1}_B-\chi$ has zero integral, so
$F(x)=e_r r^{-1}\int_0^r s k(s)\,ds$ with $r=|x-z|$ and outward unit vector $e_r$ is bounded Lipschitz, supported on the collar, and has divergence $k$ almost everywhere. Also $|\int b k|=|\int\nabla b\cdot F|\le CR/\sqrt N$. Another application of (24) proves (20). In particular the centering cost is $o(Q)$ throughout the moderate range.

## 8. Sharp-count concentration and the sign of the moderate deviation

In the setting of Section 7, (17) for $\mathbf{1}_B-\chi$ and (19) for $X(\chi)$ give $\operatorname{Var} X(B)\le CR$, even for displaced disks. For the concentric disk the weight tilted by $\exp(t X(\chi))$ stays radial with microscopic trap $W-t\chi/\beta$ of Laplacian bounded below by a fixed positive constant for $|t|\le t_0$. By (19) for this trap and the tilted count bound (6),

$$
 \frac{d^2}{dt^2}\log E\exp(t X(\chi))
 \le C E_{t/\beta} X(|\nabla\chi|^2)\le C R .
$$

Here $E_{t/\beta}$ uses perturbation $\chi$. Integrate twice and combine with (18) for the collar remainder by Cauchy–Schwarz at $2t$. This gives

$$
 \log E\exp(t[X(B)-E X(B)])\le C R t^2,\qquad |t|\le t_0/2
$$

after decreasing $t_0$ if needed. By (20) the target exceeds the mean by at least $Q/2$. Using a sufficiently small positive multiple of $Q/R$ as $t$ proves the left inequality in (3).

### A probability lower bound by transport

We give a common argument for (3) and (4). Let $\lambda=M Q/R=o(1)$ where $M$ is fixed sufficiently large that

$$
 \int_{B_{R+\lambda}\setminus B} b\ge 3Q .
$$

Here we use the uniform positive lower bound on $b$. In the radial model for $0<\beta<2$, (20) and the variance bound at radius $R+\lambda$ imply
$P(X(B_{R+\lambda})\ge \int_B b+Q)\to1$ by Chebyshev. Section 9 below gives the corresponding iterated assertion in the general model.

Take a smooth inward radial vector field $v=-e_r$ on $|r-R|\le1$ tapered to zero by $|r-R|=2$ with uniformly bounded derivatives through order two. The maps $T_\pm=\mathrm{Id}\pm\lambda v$ are diffeomorphisms for large $R$ and $T_+$ takes $B_{R+\lambda}$ to $B$. Let $P_\pm$ be the two pushforwards of $P$ on labeled configurations. We verify

$$
 \operatorname{Ent}(P_+\mid P)\le C R\lambda^2 .
 \tag{25}
$$

Sum both relative entropies, which are individually nonnegative. By change of variables the sum is the expectation of the centered second difference of $\beta H_N$ minus the two log Jacobians. The trap and Jacobian terms are $O(R\lambda^2)$ by bounded bulk Hessian, bounded $Dv$ and (6). For pairs with distance at most 100 the interaction second difference is $O(\lambda^2)$ by the Lipschitz difference of the velocities and $|D^2g(y)|\le C |y|^{-2}$. One particle must lie in the collar, so the expected number of relevant pairs is $O(R)$.

For more distant pairs split each change into the two changes from moving only one point and a mixed finite difference. The latter costs $C\lambda^2/|x-y|^2$ only when both particles lie in the collar. A distance shell of radius $s$ sees $O(s)$ collar area for each fixed first point. Summing dyadically and using the two-point bound after (10) costs $O(R\lambda^2)$.

For the single-point changes group moving particles by unit squares centered at $p$. Replace the distance cutoff on the other particle by a smooth $k$ zero within 20 of $p$ and one beyond 40. The discrepancy involves only bounded distances separated from zero, and costs $O(R\lambda^2)$ as above. The single-point second difference now uses the Hessian of $g*(kX)$ on $B(p,5)$. Its supremum has bounded $L^2$ norm. Use (14) on $k\sigma$ and write $g*(kb)=g*b-g*((1-k)b)$. The first Hessian is $-D^2 W$ here, and the second is bounded by placing one derivative on the compact smooth density and integrating $|\nabla g|$. Taylor's formula and Cauchy–Schwarz with the count in each square prove (25).

If $A=\{D\ge Q\}$, convexity of relative entropy on the partition $A,A^c$ gives

$$
 P_+(A)\log(1/P(A))\le \operatorname{Ent}(P_+\mid P)+\log 2 .
$$

Thus $P_+(A)\ge1/2$ suffices. This proves the right side of (3), including its displaced version. It is important here that the direction of the transport is fixed. The event is an excess.

## 9. Iterated lower bound at every fixed temperature

For completeness we adapt the spectral transfer in [#6862, sign note](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/a898ea2aae0d02cb799fb1d65ba3ddc6cd713d42/sign.md), related to [Lachièze-Rey, Theorem 4.1](https://arxiv.org/pdf/2606.22940v3). We need

$$
 \limsup_{N\to\infty} E D^2\le C R,\qquad R\ge2,
 \tag{26}
$$

where $R$ is fixed in the inner limit. We give the proof since the background varies at finite $N$.

First let $f$ be smooth supported in the unit disk, $f_l(y)=f((y-z)/l)$, $l\ge1$ fixed. Take $w=\nabla f_l/b$. By (13), $\|A_w\|_2\le C_f\log(2l)$. The divergence count $X(\operatorname{div}w)$ has bounded $L^2$ norm by (6), as $|D^k w|\le C_k l^{-1-k}$. We check $E S_w^2=O_f(1)$ without assuming preservation of the background.

Use (11) at zero tilt to compute $E L_w S_w$. The differentiated divergence costs $O_f(1)$ by counting. The acceleration in $L_w^2H_N$ is $L_{Dw\,w} H_N$, whose expectation is $\beta^{-1} E X(\operatorname{div}(Dw\,w))=O_f(1)$. The trap Hessian costs $O_f(1)$. For the pair Hessian cut off both particles by a smooth function one on $B_{4l}$ and zero beyond $B_{8l}$ with derivatives at scale $l$. The resulting term costs at most $C_f l^{-4} X(B_{8l})^2$ by Lipschitz differences, of bounded mean. The exterior term has only one moving point. The Hessian of the exterior potential has bounded $L^2$ supremum on $B_l$ by (14) and the background subtraction used for (25). Here the inner background cutoff times $b$ has derivative $O(l^{-1})$ and the integral of $|\nabla g|$ on a disk of comparable size is $O(l)$. Multiply by $X(|w|^2)$ of bounded $L^2$ norm. This proves the score bound, hence by (11)

$$
 \limsup_{N\to\infty}\left\|\int f_l\,d\sigma\right\|_2
 \le C_f\log(2l).
 \tag{27}
$$

Extract a local limit about $z$ with $b(z)\to b_*$. By Section 5 it is stationary of intensity $b_*$. For its centered random measure $Z$, the covariance is a positive definite tempered distribution by the uniform unit count moments and summation against Schwartz tests. Thus by the Bochner–Schwartz theorem there is a positive spectral measure $\nu$ with
$E|Z(F)|^2=\int|\widehat F(\xi)|^2\,d\nu(\xi)$ for smooth compactly supported $F$, using frequency convention $e^{-iy\cdot\xi}$. All moments needed in (27) pass at fixed $l$ by (6). Choose $\int f\ne0$. Since the transform scales as $l^2\widehat f(l\xi)$ in centered coordinates, testing at $l=c/s$ with small fixed $c$ gives

$$
 \nu(B(0,s))\le C s^4\log^2(2/s)\quad(0<s\le1),\qquad
 \nu(B(0,s))\le C s^2\quad(s\ge1).
$$

For $l\le1$ use $E|Z(f_l)|^2\le C l^2$ from the first two intensity bounds. Adjust constants on the bounded interval between cases.

The transform of a disk indicator is bounded by $C R^2(1+R|\xi|)^{-3/2}$. For example, use the divergence theorem in the frequency direction, gaining $1/|\xi|$, and split the circle at angular distance $(R|\xi|)^{-1/2}$ from the two stationary points when $R|\xi|\ge1$. The short arcs have that relative length and a single integration by parts on the remaining arcs gives the same bound. Apply the spectral formula first after mollification, then pass to the indicator by local moments and zero expected boundary count. Frequencies up to $1/R$ cost $O(\log^2(2R))$. Dyadic shells of radius $s$ between $1/R$ and one cost $O(Rs\log^2(2/s))$ each, and those above one cost $O(R/s)$ each. Their sum is $O(R)$. The constants are independent of the extracted limit, proving (26) by uniform integrability at fixed $R$. Chebyshev at $R+\lambda$ now gives $\liminf_N P_+(A)\ge1-C R/Q^2$. This completes (4) by (25).

The argument in this last section takes limits at fixed test sizes. It supplies no joint moderate estimate for general nonradial traps. Nor do the local estimates imply a matching general moderate upper tail.
