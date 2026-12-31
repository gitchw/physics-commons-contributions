# From thermal volume expansion to local Euler energy tests

## 1. Claims and assumptions

Work on $Q=(0,T)\times\mathbb T^3$ with normalized spatial volume $dx$ on the $2\pi$ torus. Write $dz=dt\,dx$. Use the common sharp Fourier cutoff in [Eyink and Peng, equations (5)–(10), Theorem 1 and Remark 3](https://arxiv.org/html/2409.13103v1). Let $v=v^\nu$ be the cut velocity, $\Pi$ the scalar cube projection at radius $K\asymp\nu^{-\alpha}$, and $P$ the Leray projector. Take the fixed initial law, positive thermal coefficient and smooth force in [PC-9271](https://openrsi.foundation/openrsi-physics/commons/p/PC-009271/). In particular assume

$$
 \sup_\nu \mathbb E\|v^\nu\|_{L^r_t B^\sigma_{p,\infty}}^2<\infty,
 \qquad 2<r,p<\infty,\quad 0<\sigma<1,\quad 3/4\le\alpha\le 1. \tag{1}
$$

Either convention on the outermost face works with $K$ the largest retained integer coordinate. The initial velocity is projected from one law on mean-zero solenoidal $L^p$. No moment of that law is assumed here. Use any subsequential limit in the topology of Theorem 1. We use its weak Euler conclusion, its almost sure Besov membership and its continuous projection to strong $L^r_tL^p_x$. All tests on $Q$ have compact support in time.

Put $M_\nu=\nu|\nabla v|^2dz$ and let $J_\nu$ denote the spatially constant thermal power in the kinetic energy equation. Write $e(u)=|u|^2/2$ and use the mean-zero pressure
$\nabla\pi=(I-P)(f-\operatorname{div}(u\otimes u))$.
The global deficit $G$ acts on time tests by

$$
 G(\eta)=\int_Q(e(u)\eta'+f\cdot u\,\eta)\,dz .
$$

When the flux is integrable, the local defect is

$$
 D(\phi)=\int_Q \big[e(u)\partial_t\phi+
       (e(u)+\pi)u\cdot\nabla\phi + f\cdot u\,\phi\big]\,dz . \tag{2}
$$

**Thermal estimate.** For each deterministic sequence of real smooth weights $a_\nu$ uniformly bounded in sup norm,

$$
 \sup_{I\subset[0,T]}
 \left[J_\nu\int_{I\times\mathbb T^3}(2a_\nu-1)\,dz
       -\int_{I\times\mathbb T^3}a_\nu^2\,dM_\nu\right]_+
   \longrightarrow 0\quad\text{in probability}. \tag{3}
$$

Here $I$ ranges over time intervals. There is no supremum over weights. At $\alpha=3/4$, pass further so $J_\nu\to J\in(0,\infty)$. The joint laws of velocity and $M_\nu$ are tight in strong $L^r_tL^p_x$ times weak finite measures on the closed cylinder. On the interior, every joint limit $M=\rho\,dz+S$, $S\perp dz$, satisfies almost surely

$$
 S\ge0,\qquad \rho>0\text{ a.e.},\qquad
 \int_{\mathbb T^3}\frac{J}{\rho(t,x)}\,dx\le1
 \quad\text{for a.e. }t. \tag{4}
$$

For $\alpha>3/4$ the corresponding constraint on fluctuations at scale $\sqrt{J_\nu}$ is given in §5. The thermal estimate is unconditional within (1).

**Local conclusions.** In all compatible regimes $G$ is almost surely a nonnegative measure. Below, $u\in L^3_{\rm loc}(Q)$ suffices for the flux. Section 4 specifies when (1) gives this automatically.

**Finite thermal power.** At $\alpha=3/4$, take $p,r\ge3$ and assume the tested projection correlations vanish as specified in §6. Write $\bar M=\bar\rho\,dz+\bar S$ for the conditional mean raw measure given the limit velocity. Then almost surely

$$
 D=\bar S+h\,dz,\qquad h=\bar\rho-J>-J,\qquad
 \int_{\mathbb T^3}\frac{h^2}{J+h}\,dx\le\int_{\mathbb T^3}h\,dx
 \quad\text{for a.e. }t. \tag{5}
$$

In particular, paths with $G\perp dt$ satisfy the full local inequality. More generally the negative part has a density whose squared spatial norm is bounded by $J\,dG_{\rm ac}/dt$. A sufficient spectral condition appears in §6.

**Motion of the exceptional set.** For any compatible $\alpha$, an $L^3_{\rm loc}$ path with local energy equality off one moving point satisfying the oscillation bound in §7 has

$$
 D(\phi)=\int\phi(t,X(t))\,dG(t). \tag{6}
$$

This includes every locally $1/2$-Hölder trajectory. It requires no assumption on projection errors. The proof allows a finite orbit with pathwise symmetry and gives a velocity-increment criterion for the off-trajectory hypothesis.

Both conclusions hold simultaneously for all tests on a single full-probability set for each limit law, under the indicated conditions. Neither condition is asserted for every limit. In particular (4) concerns the **raw** loss, and (5) by itself allows a negative density on part of space.

## 2. Dimensions, volume and previous results

The scaling, density estimate, obstruction and global inequality below build on Denis Titov’s [PC-4616 #658](https://github.com/OpenRSI-Foundation/physics-commons/issues/658), especially [Part I](https://github.com/DTitovAI/physics-commons-research/blob/23094f41b1b2ce7a8865cbf99fbc77a48d6ebf0a/pc-4616-thermal-cutoff/kernels.md), [Part II](https://github.com/DTitovAI/physics-commons-research/blob/23094f41b1b2ce7a8865cbf99fbc77a48d6ebf0a/pc-4616-thermal-cutoff/energy.md) and [Part III](https://github.com/DTitovAI/physics-commons-research/blob/23094f41b1b2ce7a8865cbf99fbc77a48d6ebf0a/pc-4616-thermal-cutoff/limits.md). Those results treat a fixed start, low-mode force and open cutoff range. We spell out the estimates used for an initial law, projected smooth force and endpoints. The new step in §3 uses arbitrary spatial weights in a change of drift.

Use real orthonormal solenoidal coordinates $x$ for the velocity in the SDE and matrix formulas. In physical integrals $dx$ continues to denote normalized spatial volume. With matrix $L=\nu(-\Delta)$ on the retained mean-zero space, the SDE reads

$$
 dx=(B(x)+F(t)-Lx)\,dt+\sqrt{2\theta L}\,dW,\qquad
 \theta=c\nu^{11/4},\quad c>0 .
$$

Here $B=-\Pi P\operatorname{div}(v\otimes v)$ and $F=\Pi P f$ in coordinates. Contracting the stress covariance with $k$ twice gives $|k|^2 I+kk^T/3$ before transverse projection. The longitudinal term drops out, and $2\theta\nu$ is proportional to $\nu^{15/4}$. The Euler drift satisfies $x\cdot B(x)=0$ and $\operatorname{div}_x B=0$. Indeed, in each real sine or cosine basis direction $b_i$ the transport contribution to the trace vanishes by incompressibility and the other term vanishes after integration by parts since $(b_i\cdot\nabla)b_i=0$. Summed sine and cosine squares give a constant even after gradient contraction. Thus

$$
 n=2[(2K+1)^3-1],\quad d_*=\|L\|=3\nu K^2,\quad
 J_\nu=\theta\operatorname{tr} L=2\theta\nu K(K+1)(2K+1)^3.
$$

In particular $b=n\theta\asymp\nu^{11/4-3\alpha}$ and $J_\nu\asymp\nu^{15/4-5\alpha}$. The subtraction in (5) matters even at the smallest allowed cutoff growth.

**Density input from Titov.** At each $s\ge\tau=1/d_*$ the ordinary law has a Lebesgue density bounded by $(C/\theta)^{n/2}$, uniformly over starts. For clarity, the determinant hypothesis in Part I holds because the fraction of modes with $L_{ii}/d_*\le y$ is at most $C y^{3/2}$ for $0<y<1$ by lattice counting. Integrating at $y=e^{-s}$ gives $(\det L)^{1/n}=d_g\ge c_0d_*$. Also $\tau\to0$, $J_\nu\tau\le b$ and $\operatorname{tr}L\,\tau\le n$.

Here is a recap of the ordinary kernel argument, to make the uniformity explicit. Kill on a ball. The forward equation and the reverse-time adjoint evolution have drift divergence of magnitude $\operatorname{tr}L$ and zeroth order coefficient $\operatorname{tr}L$ or zero. Positivity and the maximum principle for the dual bound their $L^1$ growth on length $\ell$ by $e^{\ell\operatorname{tr}L}$. In both evolutions the squared norm $Y=\|w\|_2^2$ obeys
$Y'\le\operatorname{tr}L\,Y-2\theta\int\nabla w\cdot L\nabla w$.
For a zero-extended Dirichlet function, split Plancherel at $\theta\xi^TL\xi=R^2$. The low portion is at most $(CR^2/(n\theta d_g))^{n/2}\|w\|_1^2$ by the unit-ball volume bound $(2\pi e/n)^{n/2}$, and the high portion at most $\theta R^{-2}\int\nabla w\cdot L\nabla w$. Setting the former bound to $Y/2$ gives dissipation at least $c n\theta d_g Y^{1+2/n}\|w\|_1^{-4/n}$. Integrating the inequality for $(e^{-t\operatorname{tr}L}Y)^{-2/n}$ yields the $1\to2$ bound $e^{3\ell\operatorname{tr}L/2}(c\theta d_g\ell)^{-n/4}$. Use it on both halves of the last $\tau$ by duality. The Dirichlet kernel is continuous inside the ball by fixed-dimensional ellipticity with smooth coefficients, so one can start from a point. Exhaustion removes killing by nonexplosion (the stopped squared norm has drift bounded above by a constant times $1+|x|^2$ at fixed cutoff). Mixtures retain the same bound.

For any $s\ge\tau$ the ellipsoid $\{x^TLx\le\epsilon^2 b d_*\}$ therefore has probability at most $(C'\epsilon)^n$, by the same volume and determinant bounds. But on the retained cube

$$
 x^TLx/d_*\le C K^{-2\sigma}\|v\|_{B^\sigma_{p,\infty}}^2 .
$$

Indeed sum dyadic derivative bounds $C2^{j(1-\sigma)}\|v\|_{B^\sigma_{p,\infty}}$ up to $2^j\lesssim K$, using $p>2$. Integrate in time and take expectations using (1). For fixed small $\epsilon$ this forces $bK^{2\sigma}=O(1)$, or $\alpha(3+2\sigma)\le11/4$. In particular $\alpha<11/12$ and $b|\log\nu|\to0$. This is the increment obstruction of Titov in gradient form. The argument includes $\alpha=1$, also discussed in the [community review by Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2027).

## 3. A local lower bound by tilting the drift

Let $a=a_\nu$ be as in (3). Define a symmetric matrix $H_a$ and a gradient map $U$ by

$$
 Ux=\sqrt{\nu}\nabla v,\qquad
 H_a=U^*aU,\qquad U^*U=L .
$$

Since $UL^{-1}U^*$ is an orthogonal projection and the diagonal sum of the squared basis gradients is constant,

$$
 |L^{-1/2}H_a x|^2\le x^TH_{a^2}x,\qquad
 \theta\,\operatorname{tr}H_a=J_\nu\int_{\mathbb T^3} a\,dx. \tag{7}
$$

This order of the factors is essential when $H_a$ and $L$ do not commute. The estimate uses only the sup norm of $a$.

For deterministic $\tau\le s<t$, put

$$
 R_{st}=\int_s^t |L^{-1/2}H_a x|^2\,dr,\quad
 N_{st}=\sqrt{2\theta}\int_s^t (L^{-1/2}H_a x)\cdot dW,\quad
 A_{st}=J_\nu\int_{[s,t]\times\mathbb T^3}(2a-1)\,dz .
$$

The stochastic exponential $Z_{st}=\exp((N_{st}-R_{st})/\theta)$ formally adds $2H_a x$ to the drift. For a ball of radius $R_0$, we claim

$$
 \mathbb E[Z_{st}\mathbf 1_{\{|x_t|\le R_0\}}]
 \le (C/\theta)^{n/2}(2R_0)^n e^{-A_{st}/\theta}. \tag{8}
$$

To verify this, stop the integrand on exit from a larger ball starting at $s$, restricting the expectation to paths that stay inside up to $t$. The stopped integrand in the exponential is bounded at each fixed cutoff. The bounded-integrand Girsanov theorem applies and preserves the starting law since the conditional mean of the stopped exponential given the past at $s$ is one. More explicitly the stopped shift is $b_r=\sqrt{2/\theta}\,L^{-1/2}H_a x_r$ until exit and zero thereafter. Its exponential is a true martingale by boundedness (localize its square and apply Gronwall). Under the stopped change of probability $W_r-W_s-\int_s^r b_l\,dl$ is Brownian relative to the original filtration on this interval. Indeed the product of the density process with this shifted process has zero drift by Itô's rule, giving a continuous local martingale under the new law with identity bracket rate. Brownian characterization gives independence of the new increments from the past at $s$. Until exit, the drift is $B+F-Lx+2H_a x$. Its phase divergence is the deterministic scalar $-\operatorname{tr}L+2\operatorname{tr}H_a$. For fixed new noise increments subtract the additive Brownian path to obtain an ordinary differential equation with a continuous time-dependent, spatially smooth vector field. On the open set of starts staying inside, the terminal map is injective by reverse uniqueness and has Jacobian determinant $\exp(A_{st}/\theta)$ by the variational equation. Integrating the bounded starting density over the preimage of the terminal ball proves (8) on the restricted event. Increase the stopping radius to infinity using positivity and nonexplosion of the original process. Only stopped drift changes enter (8).

We now remove the endpoint restriction and the martingale. By the squared martingale maximal inequality, (7), (1) and $\theta d_*=O(\nu^{15/4-2\alpha})$,

$$
 \mathbb E\sup_{t\le T}|N_{0t}|^2
 \le 8\theta\|a\|_\infty^2 d_*\,\mathbb E\int_0^T|x|^2dt=o(1). \tag{9}
$$

For $a=1$ the energy equation is exactly

$$
 E_t-E_s=\int_s^t x\cdot F\,dr + J_\nu(t-s)
          -M_\nu([s,t]\times\mathbb T^3)+N^{(1)}_{st},
 \qquad E_t=|x_t|^2/2 . \tag{10}
$$

The initial energies are tight by orthogonal projection of the fixed initial law and the absolute work is tight by (1). Dropping the loss gives $\sup E_t=O_{\mathbb P}(1+J_\nu)$, hence $\Pr(\sup|x_t|>\nu^{-2})\to0$.

Fix $\delta>0$. On $\{R_{st}<A_{st}-\delta,\ N_{st}\ge-\delta/2\}$ the exponential exceeds $e^{(-A_{st}+\delta/2)/\theta}$. By (8), adding $|x_t|\le\nu^{-2}$ bounds the probability by
$(C/\theta)^{n/2}(2\nu^{-2})^n e^{-\delta/(2\theta)}$.
This beats any polynomial since $n\theta|\log\nu|\to0$. Use a union bound over all pairs of multiples of $\tau$ starting at $\tau$ up to $T$. Equations (9) and (10) remove the discarded events simultaneously. On an arbitrary interval retain the largest internal grid interval. The omitted pieces cost at most $C(1+\|a\|_\infty)J_\nu\tau=o(1)$ on the right, even for intervals too short to contain a pair. The left cost $R$ is nonnegative and additive. Apply (7) to obtain (3).

For later use, (3) implies the same lower estimate integrated against any fixed smooth nonnegative time weight $\eta$ with compact support. Indeed decompose $\eta$ into its superlevel intervals. The integral over levels of the number of intervals is at most $\int|\eta'|$ by one-dimensional change of variables on the monotone pieces (or first use nonnegative polygonal approximations of bounded variation). Thus the error is at most the supremum in (3) times this variation.

## 4. Path-law passage and flux integrability

Taking $a=1$ in (3) and using (9)–(10) proves the familiar global result
$\sup_{s\le t}[E_t-E_s-\int_s^t x\cdot F\,dr]_+=o_{\mathbb P}(1)$.
In particular $\sup E_t$ is tight and $M_\nu([0,T]\times\mathbb T^3)=J_\nu T+O_{\mathbb P}(1)$. For any smooth time test $\eta$ supported inside $(0,T)$, (10) gives

$$
 \int\eta\, (dM_\nu-J_\nu dz)=G_v(\eta)+o_{\mathbb P}(1), \tag{11}
$$

where $G_v$ is defined as $G$ with velocity $v$, since $\langle v,\Pi P f\rangle=\langle v,f\rangle$. The martingale error vanishes by (9) and time integration by parts. Strong $L^r_t L^p_x$ convergence makes $G_v(\eta)$ continuous in the path. Thus (3) and (11) imply $G(\eta)\ge0$ almost surely for each nonnegative test. Intersect over a countable $C^1$-dense family on compact subintervals and use continuity to obtain positivity on all nonnegative tests. By positivity $G$ is a Radon measure. Also $u\in L^\infty_tL^2_x$ almost surely, by tightness of $\sup E_t$ and closedness of its sublevels in strong space-time $L^2$ (use essential supremum for equivalence classes). These steps use no expectation inequality on a limiting law.

If $p,r\ge3$, strong convergence in the projected topology controls $L^3(Q)$. For any $u\in L^3_{\rm loc}(Q)$ the mean-zero pressure lies in $L^{3/2}_{\rm loc}(Q)$, by the periodic double Riesz transform bound on $L^{3/2}$ applied to $u_i u_j$ and smoothness of the force potential. To check the singular integral hypotheses, the zero-mode-deleted Fourier multipliers $-k_i k_j/|k|^2$ have $L^2$ norm at most one. Their kernels off zero are second derivatives of the periodic Green function. Subtract a smooth cutoff times the Euclidean fundamental solution with matching mass near zero. The remaining Poisson source is smooth and mean zero, hence the remainder is smooth by Fourier summation. The kernel and its first derivatives thus satisfy the Calderón–Zygmund bounds $C|x|^{-3}$ and $C|x|^{-4}$ near zero and are bounded away from the singularity. The classical singular integral theorem applies since $1<3/2<\infty$. Thus the flux in (2) belongs to $L^1_{\rm loc}$ and (2) is continuous in strong local $L^3$. Here and below the torus is compact, so local integrability only excludes time endpoints.

Another sufficient range, including some $r,p<3$, follows if there is finite $q\ge3$ with $q\ge p$, $\sigma>3(1/p-1/q)$ and $q/(q-2)\le r$. Sum the dyadic bounds $C2^{j(3(1/p-1/q)-\sigma)}\|u\|_{B^\sigma_{p,\infty}}$ to get $u\in L^r_tL^q_x$. Interpolation with $L^\infty_tL^2_x$ gives
$\|u\|_3^3\le\|u\|_2^{3-q/(q-2)}\|u\|_q^{q/(q-2)}$
at almost every time, hence the claim. This extra range suffices for §7, which only uses the limiting flux.

For perspective, a stationary shear $u=(g(x_2),0,0)$ with $g$ a smoothly localized $|x_2|^{-1/3}$ minus its mean has zero pressure at zero force and fails the flux test. For $2<p<3$ its $L^p$ differences are $O(|h|^{1/p-1/3})$ by splitting at distance $2|h|$ and integrating the derivative bound outside. It is a weak Euler solution in the limiting function class for small $\sigma$, but its cubed modulus diverges locally in integral. The shear mechanism is classical (see [Bardos and Titi](https://arxiv.org/abs/0906.2029)). There is no assertion that the noisy approximations to this datum satisfy (1). [Qian’s #15848](https://github.com/QingyunQian/OpenProblemHunter/blob/4fac3448a61218761d029337864c56b3916e9d62/problems/fluid-dynamics/PC-009274-thermal-shear-besov-obstruction/submission/solution.md) shows why assuming such an estimate for arbitrary initial laws would be unsafe.

## 5. What the spatial tests imply

**Finite power.** At $\alpha=3/4$, the total mass bound gives the stated tightness by compactness of bounded positive measures on a compact cylinder. For a joint limit, (11) identifies the interior time projection of $M-Jdz$ with $G$. By (3) for fixed $a$ and its time-weighted version, the limit satisfies simultaneously

$$
 \int\eta a^2\,dM\ \ge\ J\int\eta(2a-1)\,dz
 \qquad(\eta\ge0). \tag{12}
$$

Indeed these functionals are continuous in the weak measure topology. Take countable uniformly dense sets of continuous weights and nonnegative time tests first, then use uniform approximation. For each such path the inequality extends to bounded measurable $a$ by density in $L^2(M+dz)$, since both measures are finite. This order of passage permits path-dependent choices **after** taking the limit.

Write $M=\rho dz+S$ on $Q$. Set $a=0$ on a null carrier of $S$, and elsewhere $a=\min(m,J/\rho)$ with value $m$ at $\rho=0$. Then $2Ja-\rho a^2$ increases to $J^2/\rho$ (infinite at zero). Monotone convergence in (12) gives (4). Conversely (4) implies (12) by completing the square. This is a harmonic-mean restriction on the density even when some raw loss concentrates.

**Diverging power.** When $3/4<\alpha<11/12$ is compatible with (1), define
$W_\nu(\psi)=\int\psi(dM_\nu-J_\nu dz)/\sqrt{J_\nu}$.
For every finite list of smooth interior tests these variables are tight. Along any joint subsequential limit with the velocity, they can be represented as pairings with a common random $w\in L^2_{\rm loc}(Q)$ satisfying almost surely

$$
 \int_{\mathbb T^3}w(t,x)\,dx=0,\qquad
 \left(\int_{\mathbb T^3}|w(t,x)|^2dx\right)dt\le G(dt). \tag{13}
$$

This is a statement about joint test limits. It does not identify the unscaled centered local loss with $D$.

To see it, first $M_\nu/J_\nu\to dz$ weakly in probability on the closed cylinder. Every weak law limit has mass $T$ by (10), and (3) with $a=1+\lambda\psi$ on the whole interval, divided by $J_\nu$, forces the linear term to vanish by both signs of small $\lambda$. A countable dense family identifies the deterministic limit. Now insert $a=1\pm\psi/\sqrt{J_\nu}$ in (3) on the whole interval. The centered total mass is tight and the quadratic terms converge to $\int\psi^2dz$, proving the asserted tightness. This also works for smooth tests on the closed cylinder.

Extend any given list to a countable rational algebra of smooth tests containing $1$, dense uniformly on the closed cylinder, and including smooth interior time cutoffs exhausting $(0,T)$ and a countable dense cone of nonnegative interior time tests. Include products with those time tests. Take a further joint limit in the countable product with velocity, retaining all linear identities. For each interior time weight $\eta$ of this cone, (3) with $a=1+\lambda\psi/\sqrt{J_\nu}$ and (11) give

$$
 G(\eta)+2\lambda W(\eta\psi)+\lambda^2\int\eta\psi^2dz\ge0
$$

simultaneously for all rational $\lambda,\psi$ in the indicated scalar and test families, hence all real $\lambda$. The resulting bound
$|W(\eta\psi)|^2\le G(\eta)\int\eta\psi^2dz$
holds also for the exhausting cutoffs chosen in the cone, equal to one on increasing compact intervals. On tests supported where such a cutoff is one we obtain a bounded $L^2$ functional. Include in the family products with smooth cutoffs supported in these regions and equal to one on smaller intervals, so these tests are dense locally. The Hilbert representation theorem on nested intervals gives consistent representatives $w$ (measurable via countable orthonormal expansions). For each $\eta$, take the supremum in the bound over a dense family in $L^2(\eta dz)$ to obtain (13), using uniform approximation in $\eta$ on compact intervals. The zero mean follows from (11) divided by $\sqrt{J_\nu}$ on time tests.

## 6. Transferring the finite-power bound to the Euler defect

In this section take $\alpha=3/4$, $p,r\ge3$. Define the projection remainder for a smooth spacetime test by

$$
 C_\nu(\phi)=\int_Q \phi v\cdot(I-\Pi)P\operatorname{div}(v\otimes v)\,dz .
$$

The extra condition along the subsequence is

$$
 \mathbb E\big[\Psi(v^\nu) C_\nu(\phi)\big]\longrightarrow0 \tag{14}
$$

for each smooth time test times a single spatial Fourier mode, and every bounded continuous scalar $\Psi$ on strong $L^r_t L^p_x$ vanishing outside some norm ball. Use real and imaginary parts separately. Vanishing in probability of the remainder on these tests suffices, as shown below. An unconditional mean alone would not justify conditioning.

The finite-dimensional local equation contains this term because the convection is projected. Indeed, undo the projection in convection and force, keeping the full pressure $\pi(v)$ of §1. The velocity drift becomes

$$
 -\operatorname{div}(v\otimes v)-\nabla\pi(v)+f+\nu\Delta v+
 (I-\Pi)P(\operatorname{div}(v\otimes v)-f).
$$

Applying Itô's rule to the tested kinetic energy therefore gives

$$
 \begin{aligned}
 D_v(\phi)={}&\int\phi(dM_\nu-J_\nu dz)-C_\nu(\phi)
     +\int_Q\phi v\cdot(I-\Pi)Pf\,dz\\
   &-\nu\int_Q e(v)\Delta\phi\,dz-\mathcal N_\nu(\phi).
 \end{aligned} \tag{15}
$$

The sign is fixed by moving the tested time and space derivatives to the other side. The Itô correction is constant by sine-cosine pairing. The martingale has second moment at most $2\theta d_*\|\phi\|_\infty^2\mathbb E\int |x|^2dt$, since its integrand uses the retained solenoidal projection of $\phi v$. The force tail and viscous test term vanish in probability by smoothness and (1).

Thus even without (14), along the joint limits of §5 all finite lists of remainder tests converge jointly in law with the velocity and loss to tests of $C=M-Jdz-D$. This distribution has zero time projection by (11), and the harmonic bound constrains $D+C$. For the diverging-power range with $p,r\ge3$, the same identity divided by $\sqrt{J_\nu}$ identifies the finite test limits of $C_\nu/\sqrt{J_\nu}$ with those of (13), since $D_v(\phi)$ is tight.

Return to finite power. To pass (14) through (15), choose a nonnegative smooth interior time test $\eta\ge\sup_x|\phi(\cdot,x)|$. Then $|M_\nu(\phi)|\le M_\nu(\eta)$. By (11) this upper bound is a sum of bounded terms on the norm ball of $\Psi$ and an error tending to zero in $L^2$ by (9). Also $D_v(\phi)$ is continuous and bounded on that ball by §4 and the pressure estimate. The remaining terms multiplied by $\Psi$ tend to zero in $L^1$. Thus both $\Psi(v)M_\nu(\phi)$ and $\Psi(v)C_\nu(\phi)$ are uniformly integrable, which proves the asserted sufficiency of convergence in probability. Weak convergence and truncation now give

$$
 \mathbb E[\Psi(u)(M(\phi)-J\int\phi\,dz-D(\phi))]=0 .
$$

Disintegrate the joint law given the velocity in the separable complete $L^r_t L^p_x$ space. On the interior let $\bar M(u)$ be the integral of the positive measure $M$ against this conditional law. Its local finiteness follows from (11), since the time projection is fixed at $Jdt+G(u)$ almost surely, using countably many tests. It satisfies (12) by linearity, first for a countable dense family, so (4) holds for its own density $\bar\rho$. Averaging can change the singular part, which is why we decompose only after averaging. The displayed identity implies
$D=\bar M-Jdz$ almost surely on $Q$. Indeed multiply arbitrary bounded continuous functionals by continuous radial cutoffs equal to one on successive norm balls. They determine finite signed measures there, forcing the conditional identity for each test. Take a countable dense set of time tests for each Fourier mode and then use smooth Fourier approximation. Further joint extraction leaves the original limiting velocity law unchanged. If the remainders vanish in probability, (15) also gives $M=\bar M$ in the interior almost surely.

Substituting $\bar\rho=J+h$ in (4) for $\bar M$ and using
$h^2/(J+h)=h-J+J^2/(J+h)$ gives (5). Write $\bar h(t)=\int h(t,x)dx$. We have $\bar h\ge0$ and
$G=\bar h\,dt+\operatorname{pr}_{t\#}\bar S$. Thus

$$
 \int_{\mathbb T^3}(h^-)^2dx\le
 J\int_{\mathbb T^3}\frac{h^2}{J+h}dx\le J\bar h\le J\,dG_{\rm ac}/dt .
$$

If $G\perp dt$, then $h=0$ a.e. and $D=\bar S\ge0$. This includes paths whose energy after subtracting the work is constant on the complementary intervals of a closed time-null set, in the a.e. sense. More generally a negative part is possible only through an absolutely continuous density with the displayed budget. For example, a raw density taking $3J/4$ and $3J/2$ on equal spatial halves saturates (4) while its centered value changes sign. These numbers test the inference only. They do not describe a constructed fluid solution.

**Sufficient thin-strip test for (14).** A fixed-viscosity antecedent of the boundary-strip idea is [Biryuk, Craig and Ibrahim, Theorem 5.1](https://math.mcmaster.ca/craig/BiryukCraigIbrahim_Rev.pdf). We give the estimate needed here with changing viscosity. Assume for every fixed $q\in\mathbb Z^3$ that

$$
 K^{1-\sigma}\|(I-\Pi)(e^{iq\cdot x}v)\|_{L^3(Q)}
       \longrightarrow0\quad\text{in probability}. \tag{16}
$$

Only a fixed-width strip next to the cutoff faces can contribute. Move $I-\Pi$ to the factor $\phi v$ in $C_\nu(\phi)$. Its remaining frequencies have Euclidean lengths between $K$ and $3K$ for all large $K$. Thus we can insert a smooth annular Fourier multiplier equal to one there and supported at lengths between $K/2$ and $4K$ on the other factor. Combined with $P\operatorname{div}$ it costs $O(K)$ on $L^{3/2}$ by rescaling and periodizing a smooth compactly supported symbol away from zero. Split $v=l+w$ by a smooth low pass supported in $|k|\le K/8$ and equal to one up to $K/16$. The $l\otimes l$ term disappears. The dyadic tail bound gives
$\|w\|_{L^3(Q)}\lesssim K^{-\sigma}\|v\|_{L^r_t B^\sigma_{p,\infty}}$.
Hölder bounds $|C_\nu(\phi)|$ by the left side of (16) times $C_\phi\|v\|_{L^r_t B^\sigma_{p,\infty}}^2$, a tight multiplier by (1). This proves convergence in probability and hence sufficiency. The Besov estimate alone gives no such rate by this argument.

To see the sign issue already at a fixed cutoff, take $v=(-\sin(x+y),\sin x+\sin(x+y),0)$, independent of the third coordinate. The full pressure is $-\cos y-\cos(2x+y)/5$. At $K=1$ the discarded projected convection is $(-1/10,1/5,0)\sin(2x+y)$. Hence the convective contribution $-C_\nu$ per unit time is zero for weight one and $\mp 3/40$ for $1\pm\cos x$. The script independently forms the retained drift from the sampled convection and evaluates the weak flux. This is an instantaneous calculation. It says nothing about persistence of the term as $K\to\infty$.

## 7. Local sign without a spectral hypothesis

This argument uses §4 for the global sign and does not identify local viscous and Euler defects. Fix one path with $u\in L^3_{\rm loc}(Q)$ and $G\ge0$. Suppose the local equality holds away from the graph of $X:(0,T)\to\mathbb T^3$, a continuous curve. In other words, (2) vanishes on tests compactly supported off that graph. Let

$$
 \omega_\ell(t)=\sup_{|s-t|\le 3\ell}d(X(s),X(t)).
$$

Assume for each compact interior time interval $I$ that along some sequence $\ell\downarrow0$,

$$
 \int_I(\omega_\ell(t)+\ell)^6dt\le C_I\ell^3 . \tag{17}
$$

The supremum is taken over interior times. Clearly a local $1/2$-Hölder bound suffices. The sixth-moment version also allows large oscillation on short time sets.

Compare [Shvydkoy, Theorem 3.2](https://arxiv.org/pdf/0803.2056), which removes the singularity for energy conservation under stronger conditions, including $L^3_tL^{9/2}_x$ near a $3/5$-Hölder point in three dimensions. Here the aim is to recover the whole distribution from its time projection, allowing a nonzero loss. No measure property of $D$ is assumed. This differs also from [dimension bounds for dissipation measures](https://arxiv.org/abs/2301.09603) and [negative Besov regularity of dissipation](https://arxiv.org/abs/2502.10032).

Choose a compact time interval containing the test support in its interior and a slightly larger $I$ in (17). Take a smooth nonnegative partition in time $\eta_j$ on the support, subordinate to mesh intervals $I_j$ of length $2\ell$ centered at $t_j=j\ell$, with bounded overlap and $|\eta'_j|\le C/\ell$. Translates of a bump positive on $[-1/2,1/2]$, supported in $(-1,1)$ and divided by their sum give this partition. Use only intervals meeting the time support. Put

$$
 x_j=X(t_j),\qquad R_j=\ell+\operatorname{osc}_{I_j}X
$$

with oscillation the diameter. Uniform continuity gives $\max_j R_j\to0$. For $t\in I_j$, $R_j\le\ell+2\omega_\ell(t)$. Let $\chi_j$ be a smooth spatial cutoff equal to one on the radius $R_j$ ball at $x_j$ and zero outside $2R_j$, with gradient at most $C/R_j$. By the support hypothesis,

$$
 D(\phi)-\sum_j G(\eta_j\phi(\cdot,x_j))
  =\sum_j D\big(\eta_j\chi_j[\phi(t,x)-\phi(t,x_j)]\big). \tag{18}
$$

The use of a **frozen** spatial point on each interval avoids differentiating $X$. The tests on the right have size $O_\phi(R_j)$, gradient $O_\phi(1)$ and time derivative $O_\phi(R_j/\ell)$ by the mean value estimate, including for $\partial_t\phi$. Their supports are in cylinders $A_j=I_j\times B(x_j,2R_j)$. The flux and force terms tend to zero by bounded overlap, shrinking volume and local integrability. For the energy term, Hölder on the disjoint indexed copies of the cylinders gives

$$
 \sum_j\int_{A_j}|u|^2 R_j/\ell\,dz
 \le\left(\sum_j\int_{A_j}|u|^3 dz\right)^{2/3}
 \left(C\sum_j |I_j| R_j^6/\ell^3\right)^{1/3}=o(1).
$$

Indeed the first factor vanishes by absolute continuity of the integral and the second is bounded by (17). Finally $\sum_j\eta_j(t)\phi(t,x_j)$ converges uniformly to $\phi(t,X(t))$, so positivity and local finiteness of $G$ give (6). Knowing the support alone would not justify this substitution for a distribution.

The same proof works for the union of the graphs $gX(t)$ for $g$ in a finite group of spatial isometries if **the path's defect** is invariant under the group. Average $\phi$ over the group first. Its values at all $gx_j$ then agree. Replace $\chi_j$ by one minus the product of the complementary cutoffs around these points. The gradient and volume bounds change only by fixed constants, also at collisions. Equation (6) uses the orbit average of the test. Symmetry in law alone would not justify this step.

**A velocity-only check away from the graph.** It is sufficient that on every compact subcylinder $A$ off the graph (or orbit) the spatial increments obey

$$
 \sup_{|y|\le\epsilon}\|u(t,x-y)-u(t,x)\|_{L^3(A)}
 =o(\epsilon^{1/3}).
$$

This is the usual local Onsager commutator argument. Spatial convolution with a smooth unit-mass bump at radius $\epsilon$ gives
$\|\nabla u_\epsilon\|_{L^3(A)}=o(\epsilon^{-2/3})$
by cancellation. The stress $(u\otimes u)_\epsilon-u_\epsilon\otimes u_\epsilon$ is the average of the tensor squares of increments minus the square of their average, so its $L^{3/2}(A)$ norm is $o(\epsilon^{2/3})$. Test the convolved momentum equation with the convolved velocity times a smooth test in $A$. The time product rule is legitimate since at fixed spatial smoothing the time derivative belongs locally to $L^{3/2}$ by the equation. Both stress terms vanish by the two bounds and Hölder. All other terms pass by strong local convergence of the smoothed velocity, pressure and force. A finite cover and partition of unity give equality off the graph.

**Quantifiers.** Section 4 fixes a full-measure set for each path law. On this set §7 is deterministic and holds for every eligible path and every possible witnessing curve. No random choice of a curve is needed. If the path hypotheses hold on a full-measure set, the conclusion is simultaneous for all nonnegative smooth tests. Section 6 has the same interpretation using its own countable extraction. Local $L^3$ membership and the conclusions on the defect are measurable in the velocity topology by restricting to compact time slabs, truncating to check integrability and approximating in $L^3$ by smoothings there, then using countably many tests. In §6 the singularity of $G$ is a property of a positive measure, testable by covers with finite unions of rational intervals on compact subintervals.

## 8. Scope

The comparison in §3 is a finite-dimensional drift change for vanishing viscosity. [Gess, Heydecker and Wu](https://arxiv.org/pdf/2311.02223) study large deviations with unit viscosity and a different joint limit. Their large deviation principle is not invoked. For the common Galerkin cutoff the issue of raw thermal power was also clarified in [#4547](https://github.com/OpenRSI-Foundation/physics-commons/issues/4547).

For unrestricted PC-9271 the Besov exponents may be too low for the embedding in §4. Neither (14) nor the geometry of §7 follows here from (1). Even with (14), an absolutely continuous rate of total energy loss can leave room in (5) for a signed local excess. No general affirmative answer, selected counterexample or example of nonzero anomalous dissipation is claimed.
