# Branching from nonnegative radial data in planar inviscid SQG

## 1. Result and provenance

Write $\Lambda=|D|$ and temporarily use
$V=(-\partial_2,\partial_1)\Lambda^{-1}$ on $\mathbb R^2$.
We solve
$$
 \partial_t\theta+\operatorname{div}(\theta V\theta)=0.                 \tag{1}
$$
For the convention of [Physics Commons PC-3527](https://openrsi.foundation/openrsi-physics/commons/p/PC-003527/), reflect the scalar by $J(x_1,x_2)=(x_1,-x_2)$. Indeed $(-V)(f\circ J)=J(Vf)\circ J$. The common limiting datum in the construction is radial.

**Theorem.** There is a compactly supported, continuous, nonnegative radial datum, smooth off the origin, with a stationary solution and uncountably many other global distributional solutions of (1). Each of these is nonnegative and uniformly bounded in $L^1\cap L^\infty$ for all forward times, has the datum as strong $L^2$ trace, and conserves the Hamiltonian $\frac12\|\Lambda^{-1/2}\theta\|_2^2$. Distinct members differ on a set of positive measure in every initial time interval. In particular the answer to the uniqueness question is **no**.

More precisely, let $F:[4,\infty)\to(0,\infty)$ be finite and nondecreasing. Consider stationary scalars $a\in L^2\cap L^3$ whose velocity $U=Va$ satisfies
$$
 \|\nabla U\|_p\le C F(p)\qquad(4\le p<\infty).                     \tag{2}
$$
Compare to distributional solutions with the same weak trace, in $L^\infty_t L^2_x\cap L^3_{t,x}$ on each finite time interval, with no admissibility condition.

* If $\int_4^\infty dp/F(p)=\infty$, every such stationary scalar is unique in this comparison class.
* If the integral is finite, one can choose the datum of the theorem to satisfy (2) and $\|\nabla a\|_p\le C F(p)$ as well.

This is a threshold for a guarantee over a class. The second assertion is existential. The first does not cover arbitrary finite-variance competitors. For example, $F(p)=p(\log p)^{1+\delta}$ permits branching for every $\delta>0$, whereas $p\log p$ gives the guarantee. Condition (2) in the construction applies to the stationary member only.

**Attribution.** The starting point is [Bo Chen, PCR-3028, fixed proof](https://github.com/bochencs/pc12959-sqg-bounded-weak-nonuniqueness/blob/c2e061e9ce2ad724f82cf098733964d404e8fecf/PROOF.md), especially Appendix A and §§2–5. The two jumps, fourth harmonic, use of transported labels with comparisons, weights constant on the active annuli, and nearly resonant moment transfer are due to that work. The [review record](https://openrsi.foundation/openrsi-physics/data/records/r/PCR-3028.json) leaves the nonlinear induction unchecked. We prove the estimates used here, without invoking the torus theorem. The one-vortex approach has antecedents in [Castro, Faraco, Mengual and Solera](https://arxiv.org/abs/2502.10274). The integral test and the idea of selecting scales from an envelope are inspired by the Euler result of [Hou, Qin, Song and Zhang, Theorem 1.3](https://arxiv.org/abs/2610.40552).

The changes here include a planar construction with a stationary branch, a variable-spacing induction allowing arbitrarily slow supercritical growth, a simultaneous test at all scales, and the converse via a relative Hamiltonian. For instance, the ratio of the two successive seed scales in §9 is $h_{j-1}/h_j=\exp(7(K_j-K_{j-1}))$, unbounded as $j$ increases. The estimates below keep the two adjacent spacings separate. A periodic solution extended by repetition has infinite plane variance unless it vanishes.

## 2. The uniqueness side

Any solution in the question has a weakly continuous $L^2$ representative up to time zero. Indeed the flux has bounded $L^1$ norm on finite intervals by the $L^2$ Riesz bound, giving Lipschitz pairings with smooth compact tests. Density and the uniform norm bound give the assertion.

Set $w=\theta-a$, $B=\theta V\theta-aU$ and $Y=\frac12\|\Lambda^{-1/2}w\|_2^2$. On $[0,T]$, $w(t)=-\operatorname{div}\int_0^t B(s)\,ds$, so $|\widehat w(t,\xi)|\le C_T|\xi|$ at low frequencies. Together with the $L^2$ bound this makes $Y$ finite even if the two individual Hamiltonians diverge. One has
$$
 Y(t)=\int_0^t\!\int B\cdot\nabla\Lambda^{-1}w\,dx\,ds
     =\int_0^t\!\int w U\cdot\nabla\Lambda^{-1}w\,dx\,ds.             \tag{3}
$$
To see this, apply a smooth real even band cutoff to the equation. The band-limited field is absolutely continuous into $L^2$ by the flux bound. Differentiate the quadratic form and remove the cutoff, using the low frequency estimate and Plancherel on the left. Take cutoffs given by a difference of two smooth dilates equal to one near zero. Their squares tend strongly to the identity on $L^3$. Use $B\in L^{3/2}_{t,x}$ and the $L^3$ Riesz bound on the right. The term $\theta Vw$ is pointwise orthogonal to $\nabla\Lambda^{-1}w$. The same proof for one solution with finite initial Hamiltonian gives conservation, since the low frequencies of its change obey the same estimate.

Here is the estimate specific to (3). At fixed time extend $\psi=\Lambda^{-1}w$ harmonically to $z>0$ by $\Psi=e^{-z\Lambda}\psi$ and put $G=\nabla_{x,z}\Psi$. Then
$$
 \int_0^\infty\|G\|_2^2\,dz=2Y,\qquad
 \int_0^\infty\|G\|_4^2\,dz\le C\int_0^\infty\|\Lambda^{1/2}G\|_2^2\,dz
 =C\|w\|_2^2.
$$
These follow from Plancherel and the plane homogeneous Sobolev inequality. Integrate the divergence of
$(\widetilde U\cdot G)G-\widetilde U|G|^2/2$ with $\widetilde U=(U,0)$ independent of $z$. The bottom boundary gives $\int wU\cdot\nabla\psi$ since $-\partial_z\Psi=w$ there. The interior gives only $\sum_{i,j=1}^2\partial_i U_j G_iG_j$ by harmonicity and incompressibility. For justification, $U$ is bounded by $U\in L^2$, $\nabla U\in L^4$ and local Sobolev embedding on unit balls. Smooth $U$ by convolution, and approximate $w$ in both $L^2$ and $\dot H^{-1/2}$ by Schwartz functions with Fourier support in compact annuli. For these inputs the infinity boundaries vanish by decay. The displayed estimates and interpolation give convergence of the products in $L^1_z L^{p/(p-1)}_x$ for each $p\ge4$. Mollified gradients converge in $L^p$, and bounded mollified velocities converge almost everywhere, enough for the boundary integral.

Thus for all integers $p\ge4$, simultaneously almost everywhere,
$$
 |Y'|\le C F(p)Y^{1-2/p}\|w\|_2^{4/p}.
$$
Normalize $y=Y/M$ with $M$ larger than $1+\sup_{[0,T]}(Y+\|w\|_2^2)$. For $0<y<e^{-4}$ choose $p=\lceil\log(1/y)\rceil$. Then $y'\le C e^2 y F(\lceil\log(1/y)\rceil)$. The reciprocal of this last majorant has divergent integral at zero by the integral test. Integrate between positive levels and send the lower level to zero to exclude departure from $y(0)=0$. This proves the divergent-integral assertion.

**Time-dependent variant.** The same uniqueness argument applies if $a$ is itself a time-dependent solution in the comparison class and $\|\nabla Va(t)\|_p\le A(t)F(p)$ for integers $p\ge4$ with a common $A\in L^1(0,T)$ on each finite interval. Indeed the difference equation and (3) are unchanged, the harmonic estimate is pointwise in time, and integrating between levels now gives an upper bound proportional to $\int_0^T A(t)\,dt$. The construction below uses only stationary reference solutions.

## 3. A growing mode with two nonzero couplings

We supply the one-vortex argument for use on the plane. Perturbations are invariant under a quarter turn and supported in $\mathcal A=\{1/3\le |x|\le 2\}$. Take $b=7/10$, radii $(R_1,R_2)=(b,1)$ and jumps $(a_1,a_2)=(b,-1)$. Let $\nu_l$ be the image of a smooth probability density positive on $(-1,1)$ and zero elsewhere under $t\mapsto R_l(1+dt)$, with the same small $d>0$ on both layers. Define
$$
 \Theta'(r)\,dr=\sum_l a_l\,d\nu_l(r),\qquad \Theta(\infty)=0.
$$
For $d<1/10$ this is a nonnegative smooth profile, constant on the inner disk, with transitions between $0.6$ and $1.1$.

The stream kernel is $1/(2\pi|x|)$. With angular variable $\phi$ put
$$
 I_n(v)=\int_{-\pi}^{\pi}\frac{\cos(n\phi)}{|v-e^{i\phi}|}\frac{d\phi}{2\pi},
 \qquad c_l=4^{-l}\binom{2l}{l}.
$$
Expanding the two binomial factors gives $I_n(v)=\sum_{l\ge0}c_lc_{l+n}v^{2l+n}$ for $0<v<1$, and $I_n(1/v)=v I_n(v)$. In particular these are positive and decrease with $n$. Near 1, for fixed $n$, $I_n(v)=\pi^{-1}\log(1/|1-v|)+O_n(1)$. Indeed on $|\phi|\le1$ replace the numerator by 1 and the denominator by $\sqrt{(1-v)^2+v\phi^2}$ with bounded integrated error. The difference $I_1-I_n$ extends continuously by dominated convergence and at 1 equals
$$
 D_n=\frac{2}{\pi}\sum_{l=2}^n(2l-1)^{-1},
$$
by integrating the successive cosine differences divided by $2|\sin(\phi/2)|$.

Commuting the gradient with the stream operator gives the angular velocity
$\Omega(r)=r^{-1}\int I_1(r/s)\Theta'(s)\,ds$.
Its constant term at zero is $\frac12\int\Theta'(s)\,ds/s=0$ by the common relative width and $\sum a_l/R_l=0$, so $\Omega(r)=O(r^2)$. Write $D=\partial_\phi$. The linearization is $\mathcal L=-\Omega D-\nabla\Theta\cdot V$. In mode $n>0$ acting on $\Theta'h(r)e^{in\phi}$ it induces $in A_n$ on $h$, where
$$
 A_n h(r)=\frac1r\int [I_n(r/s)h(s)-I_1(r/s)h(r)]\Theta'(s)\,ds.       \tag{4}
$$
The sign follows from the radial velocity $-r^{-1}D\Lambda^{-1}f$. In each fixed mode the scalar generator on $L^2(\mathcal A)$ is a multiplication by $-in\Omega$ plus a compact operator, since the stream potential gains one derivative locally. At low frequencies use integrability of $|\xi|^{-1}$ against the bounded Fourier transform of a compactly supported $L^2$ function. For eigenvalues off the imaginary axis division by the nonvanishing $\lambda+in\Omega$ shows that eigenvectors factor as above, and iteration gives smoothness. This applies inductively to generalized eigenvectors by including the previous vector on the right. Conversely multiplication by $\Theta'$ injects the layer space below into scalar $L^2$ at fixed $d$ and carries Jordan chains into scalar chains. Mode zero is stationary, and negative modes follow by conjugation.

For the support restriction, Sobolev norms throughout use zero extension to the plane. Use layer measures $r^2|a_l|d\nu_l$ and their direct sum. At fixed $d,n$ the kernel term is Hilbert–Schmidt on the layers by the integrable squared logarithm, and the multiplier is bounded. The two diagonal blocks of (4) are self-adjoint, with off-diagonal blocks $B,-B^*$ by $rI_n(r/s)=sI_n(s/r)$. Define
$$
 U_n=I_1(b)/b-D_n,\qquad W_n=D_n-b^2 I_1(b).
$$
For $n\ge k$ uniformly as $d\downarrow0$,
$$
 A_{11}\le U_k+o(1),\qquad A_{22}\ge W_k-o(1),\qquad
 \|B\|\le \sqrt b\,I_k(b)+o(1).
$$
In fact split the same-layer bracket into $I_n(h(s)-h(r))-(I_1-I_n)h(r)$, suppressing the argument. Its difference part contributes
$$
 -\tfrac12 a_l|a_l|\iint r I_n(r/s)|h(s)-h(r)|^2\,d\nu_l(r)d\nu_l(s)
$$
to the real form. Use $I_n\le I_k$ in the remaining estimates and take the limits in the continuous kernels. The two layer masses tend to $b^3,1$. The first-to-second and second-to-first coefficients on constants tend to $b^2 I_n(b)$ and $-I_n(b)/b$ for fixed $n$. Replacing the positive kernel by $I_k$ and applying Cauchy–Schwarz gives the cross bound $b^{3/2}I_k(b)/b+o(1)$.

The following open intervals suffice, with decimals interpreted as rationals.

| $I_1(b)$ | $I_4(b)$ | $I_8(b)$ | $D_4$ | $D_8$ |
|---|---|---|---|---|
| $(.445,.446)$ | $(.088,.089)$ | $(.015,.016)$ | $(.430,.431)$ | $(.650,.651)$ |

For example sum the first 24 terms with tail at most $b^{48+n}/(1-b^2)$ and use $3.14159<\pi<3.14160$. See the accompanying exact arithmetic check. A nonreal eigenvalue $\zeta$ requires equal norms on the two layers, since $\operatorname{diag}(1,-1)A_n$ is self-adjoint. With both norms set to one, inner products give
$$
 W_k-o(1)-\|B\|\le\Re\zeta\le U_k+o(1)+\|B\|,
 \qquad |\Im\zeta|\le\|B\|.
$$
For $k=8$ the lower bound exceeds the upper one. For mode 4 all nonreal eigenvalues lie in a fixed disk.

Project onto layer constants by $E$, and put $Q=1-E$. In the coordinates of constant values
$$
 EA_4E\to M=\begin{pmatrix}U_4&-I_4(b)/b\\ b^2 I_4(b)&W_4\end{pmatrix},
 \qquad \|QA_4E\|+\|EA_4Q\|=o(1).
$$
The difference term vanishes on constants, leaving uniformly converging coefficients, and the signed adjoint identity gives the reverse bound. On $Q$ the diagonal forms are respectively at most $-c\log(1/d)+C$ and at least $c\log(1/d)-C$ on unit vectors. Indeed the within-layer $I_4$ is bounded below by $c\log(1/d)-C$, and variance in $\nu_l$ controls the squared weighted norm there by equivalence of distances to constants. Thus $Q(A_4-\zeta)Q$ on $Q$ has inverse $O(1/\log(1/d))$ on any fixed disk for small $d$, by the diagonal resolvent bound and a Neumann series.

Elimination of $Q$ now gives an analytic two-dimensional Schur complement converging uniformly to $M-\zeta$. The discriminant $(U_4-W_4)^2-4bI_4(b)^2$ is strictly negative. On a disk containing the above bounds and both roots, Rouché's theorem on small circles and uniform convergence away from them give exactly two simple zeros. Block inversion gives simple rank-one poles, and the projections converge in layer norm to the corresponding matrix projections preceded by $E$ and lifted to constants.

Choose the root for the smoothed layers with $\Im\zeta<0$, put $\sigma=\Re(4i\zeta)>0$ and $\lambda=4i\zeta/\sigma=1+i\omega$. The only eigenmodes with positive growth in the quarter-turn space are the resulting scalar eigenfunction $g=\Theta'h e^{4i\phi}$ and its conjugate. Normalize $(Eh)_1=1$. Let $P$ be its coefficient in the growing mode-four projection, extended by taking that Fourier mode. This is a bounded complex functional on scalar $L^2(\mathcal A)$ by the fixed-mode compact perturbation argument. On factored inputs the layer and scalar projections intertwine by the resolvent identity on the small circle, with the eigenvalue parameter multiplied by $4i$.

Identify $y$ with $y_1+i y_2$. Define
$$
 {\cal M}(f)=\int\bar y^4 f(y)\,dy,\qquad
 m={\cal M}(g),\qquad
 c=\frac{35}{256\pi\sigma}P(4i\Theta'(r)r^{-6}e^{4i\phi}).
$$
Both numbers are nonzero for small fixed $d$. Indeed $m/(2\pi)=\int r^5h\Theta'\,dr\to b^6-h_2^*$ where $(1,h_2^*)$ is a nonreal eigenvector of $M$ with nonreal second component. The incoming factor without $4i$ has limiting layer coordinates $(b^{-6},1)$, a nonzero real vector with nonzero projection onto either eigenspace. Fix such a profile from now on.

## 4. A norm for the remaining modes

In local time $s$ consider
$$
 \sigma f_s=\mathcal L f-(Vf+H)\cdot\nabla f-H\cdot\nabla\Theta
$$
with smooth divergence-free equivariant external velocity $H$. Set $z=Pf$, $w=f-zg-\bar z\bar g$ for real $f$. There is a norm $W=W(w)$ equivalent to $H^5$ on the complement, such that with $p=|z|+W$, $e=\|H\|_{C^7(\mathcal A)}$, $G=\|H\cdot\nabla\Theta\|_{H^5}$ and $\alpha=1/2$,
$$
 \begin{aligned}
 z_s&=\lambda z-\sigma^{-1}P(H\cdot\nabla\Theta)+O((p+e)p),\\
 D_s^+ W&\le\alpha W+C((p+e)p+G),\\
 {\cal M}(\Theta+f)&=mz+O(W).
 \end{aligned}                                                       \tag{5}
$$
The first and last estimates follow from the projection bound and the harmonic of $g$. For clarity we prove the middle one using only a group estimate on $L^2$.

On the complexified complement let $S(t)$ be the group of $\mathcal L$ in unscaled time. The ambient space here is the quarter-turn subspace of $L^2(\mathcal A)$. The complement removes both the growing eigenspace in mode four and its conjugate. The group exists by bounded perturbation of the rotation generator, and the projections commute with it by the mode decomposition. Rotation by the radius-dependent angle $-t\Omega$ is unitary, and $T=-\nabla\Theta\cdot V$ is bounded. Its symmetric part on the annulus is compact. The kernel is a sum of odd Riesz kernels times differences of smooth coefficients, bounded by $C|x-y|^{-1}$, so cutting off a diagonal strip of width $u$ costs $O(u)$ by Schur's test and leaves a Hilbert–Schmidt kernel. The group on the whole symmetric space therefore differs from the unitary group generated by $-\Omega D+(T-T^*)/2$ by a compact operator at any fixed time. This follows from Duhamel, approximating the compact part by finite rank and using strong continuity of the groups and their adjoints.

The spectrum of the full time-one map outside the unit circle consists only of isolated eigenvalues of finite multiplicity by analytic Fredholm theory. The growing pair and its complement are invariant summands. Any exterior spectral point on the complement would also have a nonzero finite-dimensional eigenspace there, invariant under the full group. Its matrix generator would have an eigenvalue with positive real part. Taking a nonzero angular component contradicts §3. By the spectral radius formula and local boundedness, $\|S(t)\|_{2\to2}\le C_\epsilon e^{\epsilon t}$ for every $\epsilon>0$ and $t\ge0$.

On smooth supported functions use
$$
 |w|_*^2=\sum_{k+l\le5}\mu^{2k}\|\nabla^k D^l w\|_2^2
$$
with full Cartesian tensors, an equivalent $H^5$ norm. For $\epsilon=\sigma/8$ choose $\mu>0$ small enough to have
$$
 \Re(w,\mathcal Lw)_*\le\epsilon |w|_*^2+C_0\|w\|_2^2.
$$
Indeed commutation of Cartesian tensors with $D$ gives skew rotations of the tensor indices. Terms with derivatives on $\Omega$ lose at least one Cartesian derivative and gain at most one $D$, hence cost $O(\mu)|w|_*^2$. The operator $T$ commutes with $D$ by covariance. Terms with a Cartesian derivative on its coefficient are bounded by $C_\mu\|w\|_{H^4}|w|_*$. The leading forms involve the compact symmetric part above on the differentiated tensors. Both kinds give arbitrarily small multiples of $|w|_*^2$ plus $C\|w\|_2^2$. Otherwise a bounded sequence with $L^2$ norm tending to zero contradicts Rellich compactness and weak convergence of its tensors to zero.

Set $a_*=\sigma/2$ and add to $|w|_*^2$ the form
$$
 2C_0\int_0^{T_*} e^{-2a_* t}\|S(t)w\|_2^2\,dt
$$
to define $W^2$. Along the linear group the derivative of the added form equals $2a_*$ times itself plus $2C_0(e^{-2a_*T_*}\|S(T_*)w\|_2^2-\|w\|_2^2)$. The negative term cancels the lower order cost in $\frac12\frac{d}{dt}|w|_*^2$. The endpoint is absorbed for fixed large $T_*$ by the group estimate. Thus $\frac12(W^2)'\le a_* W^2$ for the linear part in unscaled time.

For transport of $w$ by $v=Vf+H$ the top terms in the star form integrate to zero by incompressibility. In every commutator the coefficients on the annulus are smooth, and products of derivatives on $v,w$ have total order at most six with at most five on either factor. Put the factor of order at most three in $L^\infty$ by $H^5$ embedding. The resulting form costs $C(p+e)W^2$. Subtracting the growing projection of $v\cdot\nabla w$ costs the same by the $L^2$ bound on $P$ and smoothness of $g$. The added form requires only an $L^2$ bound on projected transport. The terms transporting the eigenpair and forcing the profile have projected $H^5$ norms at most $C((p+e)p+G)$. This proves (5) after time scaling, also at $W=0$ by the equation.

## 5. Choosing the gaps from the envelope

Suppose $\int_4^\infty dp/F(p)<\infty$. Fix $\rho\in(3/4,1)$, eventually sufficiently close to one, and put $q=1/\rho$, $a_0=(1+q)/2$, $b_0=3/2$. We need gaps $K_i$ for $i=0,1,\ldots$ satisfying
$$
 K_i=L d_i,\quad d_0\ge1,\quad
 a_0 d_i\le d_{i+1}\le b_0 d_i,\qquad \sum_i\rho^i d_i<\infty.       \tag{6}
$$
Here $L$ is a common parameter to be taken large. Set
$$
 T_i=4+|\{p\ge4:F(p)\le q^{i+1}\}|,\quad
 B_i=\sum_{m\ge0} b_0^{-m} T_{i+m},\quad
 d_i=\max_{0\le l\le i} a_0^{i-l}B_l.
$$
Tonelli gives $\sum_i\rho^iT_i<\infty$ since for each $p$ the sum of $\rho^i$ over $q^{i+1}\ge F(p)$ is bounded by $C_\rho/F(p)$. Using $b_0\rho>1$ and $a_0\rho<1$ successively proves summability for $B_i,d_i$. The upper ratio follows from $B_{i+1}\le b_0 B_i$ and the lower one from the maximum. This construction permits jumps and long plateaux in $F$.

Define
$$
 k_i=e^{-K_i},\quad r_0=1,\quad r_{i+1}=k_i r_i,\quad
 \tau_i=\rho^i,\quad A_i=r_i/\tau_i,\quad h_i=k_i^7.
$$
Use $k_{-1}=k_0$ for bounds at the outer end. The proposed common datum is
$$
 a(x)=\sum_{i\ge0} A_i\Theta(x/r_i).                              \tag{7}
$$
This converges uniformly and in $L^1\cap L^2$ and has the stated positivity and support. Away from zero only finitely many terms remain locally. It is not radially decreasing, since on the inner transition of the outermost profile it increases and the smaller profiles vanish. Its velocity is tangential by radiality, so the flux integrates to zero against gradients by angular integration. For both gradients in the theorem, the $i$th term has $L^p$ norm at most $C q^i r_i^{2/p}$ uniformly for $p\ge4$. Indeed $\nabla\Theta$ and $\nabla V\Theta$ belong to $L^4\cap L^\infty$ by smoothness and decay. Let $n$ be the first nonnegative integer with $q^{n+1}\ge F(p)$. For $l\ge n$, $d_l\ge T_l\ge p$, hence $r_i^{2/p}\le e^{-2L(i-n)}$ for $i\ge n$. Summation gives $C_\rho q^n\le C_{\rho,F}F(p)$ for $L\ge1$. In particular the convergence is in each of the indicated Sobolev norms.

We record two estimates that follow directly from (6).
$$
 \sum_{l=0}^j K_l\le C_a K_j,\quad C_a=\frac{a_0}{a_0-1},\qquad
 \sum_{j\ge i}\rho^{j-i}K_j\le L q^i\sum_j\rho^j d_j.              \tag{8}
$$
The latter bound multiplied by $k_{i-1}^{\nu}$ tends to zero uniformly in $i$ as $L\to\infty$ for any fixed $\nu>0$, since $d_i\ge a_0^i$.

## 6. Smooth systems and comparison intervals

Use a finite cutoff $N\ge1$. Start with the summands of (7) up to $N$, adding $A_N h_N(g+\bar g)(x/r_N)$ to the last summand. Denote by $X_i$ the separately transported summands and by $X=\sum X_i$ their sum. All use the common velocity $u=V_\varepsilon X$, where $V_\varepsilon$ is $V$ convolved with a radial nonnegative smooth unit mass of radius $\varepsilon$. This is a global smooth approximation. Indeed the particle flow satisfies
$$
 \dot\Phi_t(x)=\int K_\varepsilon(\Phi_t(x)-\Phi_t(y))X(0,y)\,dy,
 \qquad \Phi_0(x)=x
$$
with a smooth bounded kernel with bounded derivatives. The right side is bounded and Lipschitz in the uniform norm of the displacement. The induced divergence-free flow is a smooth spatial diffeomorphism preserving area and symmetry. Thus $\|X_i\|_p\le C A_i r_i^{2/p}$ for $1\le p\le\infty$.

We work downwards from stage $j=N$ through $0$. At stage $j$ the comparisons still being followed are $Y_i=A_i(\Theta+f_i)(x/r_i)$, $0\le i\le j$, initialized at time zero by the corresponding $X_i(0)$ and continued until removal. Let
$$
 b=j+1,\quad B=\sum_{l\ge b}X_l,\quad E_i=X_i-Y_i,\quad
 Z=B+\sum_{i\le j}E_i.
$$
Here and below $b$ is an index. Take a smooth radial $0\le\chi\le1$, equal to one on $[1/5,3]$ and supported in $(1/10,4)$, and $\chi_i(x)=\chi(x/r_i)$. Evolve each comparison by divergence-free transport with velocity
$$
 u_i^*=V\sum_{l\le j}Y_l+V_\varepsilon((1-\chi_i)Z).                \tag{9}
$$
The external field $H_i(y)$ in (5) is $u_i^*(r_i y)/A_i-V(\Theta+f_i)(y)$, subtracting the **entire** self-field. Cell time is $\sigma t/\tau_i$. Use $p_i,z_i,W_i,e_i,G_i$ as in (5).

For fixed finite scales this comparison has smooth local solutions continued as long as the $H^5$ norms stay bounded. For detail, freeze the fields at the previous iterate and solve linear transports. The maps to velocities are bounded on $H^k$ for $k\ge0$ integral by the multiplier and smooth cutoff bounds with the known smooth input $X$. Commuting through order five gives a bound for the next norm by its initial value times $\exp(Ct(1+\sup\sum_i\|Y_i^{\rm prev}\|_{H^5}))$ on a fixed compact interval, with constants allowed here to depend on the finite system and input. Take a common bound twice the initial sum plus one on a short interval. In $H^4$ the velocity difference times a first derivative of the transported scalar is bounded by a constant times the previous $H^4$ difference, so the iteration contracts by $Ct e^{Ct}$ there. Higher norms persist by the transport product estimate, linear in the summed high norms when the fifth norms are bounded. This yields the smooth continuation and symmetry by uniqueness.

Put $t_{N+1}=0$. In stage $j$ use $s=\sigma(t-t_{j+1})/\tau_j$ and stop at the first $|z_j|=\eta$, calling the time $t_j$ and the stage length in $s$ units $S_j$. Remove comparison $j$ there. A waiting index $i\le j$ evolves at rate $\rho^{j-i}$ in these units.

**Parameter order.** Choose a small fixed $\eta$ using only the profile, then $\rho$ close enough to one. Put
$$
 \gamma=\frac{cm}{(1-\rho)\lambda},\quad H_* =|\gamma|\eta,\qquad
 H_j^0=\begin{cases}1&j=N,\\ H_*&j<N.\end{cases}
$$
We require $H_*$ large. Allow a provisional duration $7K_j+C_\rho$ with $C_\rho>2+|\log\eta|+|\log H_*|$. Fix $P_0>30+10C_a$ and then a large weight exponent as below. Take $L$ in (6) large after all these choices. The smoothing $\varepsilon=\varepsilon_N$ is chosen last, for each finite system, tending to zero. Unless indicated otherwise, $o(1)$ is uniform in all indices and $N$ as $L\to\infty$ for fixed preceding parameters. Constants with subscript $\rho$ may depend on the fixed choices including the envelope. Plain constants in terms used to choose $\eta,\rho$ depend only on the profile and fixed cutoffs.

The following estimates are made up to the provisional time limit while all $p_i$ are small (say $\le1$) and $f_i$ supported in $\mathcal A$. The continuity argument in §9 verifies these restrictions. At a switch the surviving $Y_i$ are unchanged.

## 7. Controlling the part no longer followed smoothly

Use a radial weight $w$ with $w_i=r_i^M$. On each gap $[r_{l+1},r_l]$ use the constant adjacent values on the first and last quarters in log radius, connecting them by slope $2M$ in log weight versus log radius. Extend constantly below $r_{N+1}$, and beyond 1 keep the value 1 up to $k_0^{-1/4}$, then increase with log slope $2M$ indefinitely. Each enlarged comparison annulus has constant weight. Let $v_l=\max(w,w_l)$ and set
$$
 {\cal E}=\|v_b B\|_2+\sum_{l\le j}\|v_l E_l\|_2,\qquad J_l=w_l A_l r_l .
$$
We claim for a fixed $K$ independent of $M$ that
$$
 {\cal E}\le k_j^{-K}J_b.                                           \tag{10}
$$
All weighted integrals for a finite system are finite by transport of compact sets over finite times. In the following bootstrap take $K$ as specified after the derivative estimate and $M>K$. Under (10), since $w_b/w_j=k_j^M$,
$$
 \sum_{l\le j}\|E_l\|_2\le k_j^{M-K}A_b r_b,\qquad
 \|Z\|_2\le C A_b r_b.
$$
Here $M>K$, and $\|B\|_p\le C A_b r_b^{2/p}$ by summing the label bounds. Also $\|E_l\|_\infty\le C A_l$ by transport. All these plain constants are uniform for $\rho>3/4$.

For a scalar $Q$ transported by $u$ with source $J$, the upper derivative of $\|v_lQ\|_2$ is bounded by $\|v_lJ\|_2+\|(u\cdot\nabla v_l)Q\|_2$. The estimate holds for the piecewise smooth weights by approximation. For $B$ the source vanishes. For $E_i$ it is
$$
 -\left(V_\varepsilon(\chi_i Z)+(V_\varepsilon-V)\sum_{l\le j}Y_l\right)\cdot\nabla Y_i.
$$
On both relevant supports $w=w_i$. Thus the first terms summed cost at most $C_1{\cal E}/((1-\rho)\tau_j)$ by $\|V_\varepsilon\|_{2\to2}\le1$, $\|\nabla Y_i\|_\infty\le C_1/\tau_i$ and $\|wZ\|_2\le{\cal E}$. The remaining sum is at most $J_b/\tau_j$ by choosing $\varepsilon_N$ small, since the active fields have a uniform $C^1$ bound after applying $V$ for these fixed scales. This choice uses no derivative of $X$.

For the weight derivative write $r=|x|$. Where $\nabla v_l\ne0$, $v_l=w$, $|\nabla v_l|\le2Mw/r$ and $r\ge r_l k_{l-1}^{-1/4}$, with the outer convention of §5. Three bounds suffice.

1. On a varying gap each larger comparison has radial speed at most $C A_i(r/r_i)^3$ and each smaller one has speed at most $C A_i(r_i/r)^2$. For the former, the profile is tangential and the annular perturbation gives a smooth field near zero. Its constant and quadratic terms vanish by half-turn symmetry. Its linear term commutes with a quarter turn and has trace zero, hence is tangential. The latter bound follows from separation and mass. Both bounds for the radial component hold also after radial smoothing, either by the same Taylor estimates or by taking $\varepsilon_N$ sufficiently small. Dividing by $r$ and summing gives at most $C k_0^{1/2}/((1-\rho)\tau_j)$.
2. On a dyadic annulus $R\le r<2R$ split $Z$ into its part on $R/2<|y|<4R$ and the rest. The latter gives speed at most $C\|Z\|_2/r$ by Cauchy–Schwarz on the separated kernel. Dividing by $r$ costs at most $C k_j^{1/2}/\tau_b$ since every varying region here has $r\ge r_b k_j^{-1/4}$.
3. The local velocity $U_{\rm loc}$ defined by the first part on each dyadic annulus satisfies $\|wU_{\rm loc}\|_2\le C_M\|w Z\|_2$ by bounded weight ratios on the enlargement, the ordinary $L^2$ bound and finite overlap. For $Q_l=E_l$ or $Q_b=B$, use $\|Q_l\|_\infty\le C A_l$. The cost per label is at most $C_M k_{l-1}^{1/4}{\cal E}/\tau_l$.

Thus after summing and changing time, for fixed $M$ and large $L$,
$$
 D_s^+{\cal E}\le C_*{\cal E}+\sigma^{-1}J_b,\qquad
 C_*=1+C_1/(\sigma(1-\rho)).
$$
Indeed their sum in stage units is bounded by $C_{M,\rho}(k_0^{1/2}+k_0^{1/4}){\cal E}$ since $\tau_j\sum_{l\le j+1}\tau_l^{-1}\le (1-\rho)^{-1}+q$. For fixed $M,\rho$ this fits within the added 1. Take $K=7C_*+3$. If the entry bound is $C_{\rm in}J_b$, Gronwall gives $C_\rho k_j^{-7C_*}J_b$, strictly improving (10). At the next stage $B_{\rm new}=B+E_j+Y_j$ and $v_j\le w_j+v_b$. Consequently the new sum is bounded by
$$
 C_2 J_j+w_j\|B\|_2+{\cal E}
 \le (C_2+Cq k_j^2+q k_j^{M+2-K})J_j,
$$
where $\|Y_j\|_2\le C_2 A_j r_j$. Take $C_{\rm in}=C_2+1$. The initial sum is zero, proving (10) with a reset independent of the number of stages.


### 7.1. Tails and fourth-moment control

Write $g_b(y)=B(r_b y)/A_b$. For $|y|\ge k_j^{-1/2}$ one has
$$
 v_b(r_b y)/w_b\ge |y|^{M/2}.
$$
Indeed through the first half-gap the log weight has gained $M K_j/2$ at its midpoint. In the second half it stays above half the average slope measured from the starting radius. Across each subsequent gap the accumulated excess at its start is at least half $M$ times the preceding total log distance, enough to cover the first flat quarter since the gaps decrease outwards. The same holds for the extra quarter beyond 1. Thus by (10),
$$
 \|g_b{\bf1}_{|y|\ge k_j^{-1/2}}\|_2\le k_j^{M/4-K},\qquad
 \int_{|y|\ge k_j^{-1/2}}(1+|y|)^{10}|g_b|\,dy
 \le C_M k_j^{(M/2-11)/2-K}.
$$
The latter follows by integrating $r^{21-M}$ after weighted Cauchy–Schwarz. Take $M$ large enough that both exponents and $M-K$ exceed $2P_0+20$.

We next prove that the following bound holds with a constant independent of $\rho$.
$$
 \int (1+|y|)^6 |g_b(y)|\,dy\le C(1+s)^6.                          \tag{11}
$$
Let $I$ denote the integral with weight $\langle y\rangle^6=(1+|y|^2)^3$. It starts at zero for stage $N$. On entering stage $j<N$, the newly discarded $Y_b$ contributes at most a fixed constant. For its error $E_b$, the preceding bound (10) gives
$\|v_b E_b\|_2/J_b\le q k_b^{M+2-K}$.
In $b$ units the $L^2$ norm of $\langle y\rangle^6 w_b/v_b(r_b y)$ is at most $C_M k_j^{-7/2}$ by splitting at $k_j^{-1/2}$ and using the preceding weight growth. Hence the error contributes $o(1)$ even at this change of floor. The old discarded part contributes at most $q k_b^3$ times its previous moment, which is $O(k_b^3(1+7K_b+C_\rho)^6)=o(1)$ assuming (11) in that stage.

For the differential estimate use transport of $|B|$. The velocity in these variables is $q u(r_b y)/(\sigma A_b)$. The part from $B$ itself has bounded $L^6$ norm by Riesz boundedness and the label bounds. Its contribution is $C I^{5/6}$ by Hölder applied to $\langle y\rangle^5 |g_b|$ and the uniform $L^\infty$ bound. The errors give $L^2$ velocity at most $C k_j^{M-K}$, multiplied by $\|\langle y\rangle^5 g_b\|_2\le C k_j^{-5/2}$ by the tenth-order tail bound and boundedness. For $|y|\le k_j^{-1/2}$, the active radial speed in these units is at most
$$
 C |y|^3\sum_{i\le j}\rho^{b-i}(r_b/r_i)^2\le C k_j|y|
$$
by the inner Taylor estimate. Elsewhere use $C_\rho |y|$ from the summed Lipschitz bounds and symmetry, and the tail bound. Thus $I'\le C(1+I^{5/6})+C_\rho k_j I$. Apply Gronwall to $(1+I)^{1/6}$, using $C_\rho k_j(7K_j+C_\rho)=o(1)$. With entry bound equal to the profile constant plus one, the resulting constant in (11) is independent of $\rho$, and the preceding small reset costs fit within one. This closes the induction.

## 8. Interactions at different spacings

Use $l>i$ for a smaller spatial scale and abbreviate
$$
 R_{il}=r_l/r_i,\qquad Q_{il}=q^{l-i} R_{il}^{7}.
$$
On stage $j$, with $b=j+1$, one has
$$
 \begin{aligned}
 e_i&\le C\left(k_{i-1}^2+k_i^3+\sum_{l<i}\rho^{i-l}p_l+k_j^{P_0}\right),\\
 G_i&\le C\left(\sum_{l<i}\rho^{i-l} R_{li}^2 p_l
           +\sum_{i<l\le j}Q_{il}p_l
           +{\bf1}_{j<N} Q_{ib}(1+s)^6+k_j^{P_0}\right).
 \end{aligned}                                                       \tag{12}
$$
Moreover the part of $-\sigma^{-1}P(H_i\cdot\nabla\Theta)$ from active $l>i$ is
$$
 Q_{il}\left(c\,{\cal M}(\Theta+f_l)+O(R_{il}^2p_l)\right).          \tag{13}
$$

Here are the bounds in detail.

* For $l<i$ the radial profile produces only a tangential field, of size $C\rho^{i-l}R_{li}^2$ after scaling since $\Omega(0)=0$. The perturbation contributes a rigid rotation of size $C\rho^{i-l}p_l$ and a remainder of size $C\rho^{i-l}R_{li}^2p_l$. Only the latter can act on $\Theta$. These estimates hold in $C^7$ on the observation annulus by Taylor expansion and separation from the perturbation. For derivatives of order above the Taylor degree use the extra scale factors from differentiation.
* For active $l>i$, the $C^7$ field bound by mass is $C q^{l-i}R_{il}^3$. For its action on $\Theta$, remove the radial part and expand the stream kernel at a source position $w$ in $i$ units. The two factors multiplying $1/(2\pi |y|)$ are $(1-w/y)^{-1/2}$ and its conjugate. The first positive angular harmonic surviving symmetry is
$$
 \frac{35}{256\pi}|y|^{-5} e^{4i\phi}\bar w^4 .
$$
Indeed $c_4=35/128$. The opposite harmonic is killed by $P$, the angular mean has tangential velocity, and further nonradial terms have degree at least six. Derivatives through order eight in $y$ have the same remainder order on the separated sets. The amplitude ratio is $q^{l-i}R_{il}$, the area factor $R_{il}^2$, and the fourth moment supplies $R_{il}^4$. Applying $r^{-1}\Theta'D$ to the stream and dividing by $\sigma$ proves (13). All nonradial terms involve only $f_l$.
* For $B$ on $|x|\le r_b k_j^{-1/2}$ the cutoff $1-\chi_i$ equals one. Use the same mass bound with $l=b$. The nonradial remainder of the stream expansion after degree three costs $C Q_{ib}(1+s)^6$ by (11). The tail and all $E_l$ appear through $1-\chi_i$, so their distance to the annulus is at least a fixed multiple of $r_i$. For a separated source $J$, the rescaled $C^7$ bound is $C\|J\|_2/(A_i r_i)$ by the differentiated kernel's $L^2$ bound away from zero. As $A_b r_b/(A_i r_i)=q^{b-i}R_{ib}^2\le1$, (10) and the tail estimates suffice. Replacing the smoothed kernel by the exact one on separated sets costs at most $k_j^{P_0}$ by choosing $\varepsilon_N$ small for the finite list of scales, using only the $L^2$ source bounds. All smoothing requirements so far are upper bounds on $\varepsilon_N$ independent of the actual comparison history.

Summing the mass and radial bounds as geometric majorants gives (12), including the uniform coefficient on the term from (11).


## 9. The nonuniform induction

Set
$$
 \beta=1+(1-\rho)/4,\qquad \nu=1-\beta\rho=(1-\rho)(1-\rho/4)>0,
 \qquad \delta_l=k_l^{7-\nu},\qquad
 D_{ij}=\prod_{l=i}^{j-1}\delta_l\quad (D_{jj}=1).
$$
At stage entry require
$$
 0.9 H_j^0 h_j\le |z_j|\le1.1 H_j^0 h_j,\qquad
 W_j\le0.1 H_j^0 h_j,\qquad p_i\le D_{ij}\delta_j\quad(i<j).         \tag{14}
$$
At $N$ this holds by the seed. We will prove
$$
 \log\frac{\eta}{2H_j^0h_j}\le S_j\le\log\frac{2\eta}{H_j^0h_j}.     \tag{15}
$$
For this stage write $x=h_j e^s$, $\xi=H_j^0 x$, $U_s=x+\delta_j e^{\beta\rho s}$, where the subscript denotes evaluation. Up to the earlier of the crossing and the upper bound in (15), use the candidate bounds
$$
 p_j\le4\xi,\qquad p_i\le 2D_{ij}U_s\quad(i<j).                     \tag{16}
$$
Here $\xi\le2\eta$ and $\delta_j e^{\beta\rho s}\le C_\rho k_j^{6\nu}=o(1)$. Under these bounds $e_i\le C_\rho k_{i-1}^2$ for $i\le j$ because in the rotation sum in (12), $D_{lj}$ for $l<i$ contains $\delta_{i-1}$. This estimate uses the gap immediately outside $i$ even if the stage index is much larger.

### 9.1. Waiting scales

For every $i<j$, $G_i=o(1)D_{ij}U_s$ uniformly. To verify this divide the second line of (12) by $D_{ij}U_s$.

* Larger scales give at most $2\sum_{l<i}\rho^{i-l}R_{li}^2D_{li}=o(1)$.
* Smaller waiting scales give at most $2\sum_{i<l<j}Q_{il}/D_{il}$. Each quotient is a product of factors $q k_n^\nu$, so the sum is $o(1)$. The current scale is covered by $4H_j^0 Q_{ij}/D_{ij}=o(1)$ at fixed $\rho$.
* The discarded part gives at most $q(Q_{ij}/D_{ij})e^{-s}(1+s)^6=o(1)$.
* By (8), $D_{ij}U_s\ge D_{ij}h_j\ge k_j^{7C_a}$, so even the last term is negligible. This is why no additive floor in (16) is required.

Equation (5) gives
$$
 D_s^+p_i\le \rho^{j-i}\big[(1+C(e_i+p_i))p_i+C G_i\big].
$$
Write $b_i(s)=2D_{ij}U_s$. Under (16), the right side is at most $\rho^{j-i}(1+o(1))b_i<b_i'$ since $b_i'\ge\beta\rho b_i$. Integrating from strict entry gives strict inequality throughout, including the endpoint. The norms along these smooth trajectories are locally absolutely continuous. At stage end $2U_{S_j}\le4\eta+o(1)<1$, so for all $i<j-1$ the bound becomes $p_i\le D_{ij}=D_{i,j-1}\delta_{j-1}$, precisely the next waiting condition.

### 9.2. Current growth and support

For $i=j$ the incoming forcing obeys
$$
 G_j\le C{\bf1}_{j<N} h_j(1+s)^6+C_\rho k_{j-1}x.                 \tag{17}
$$
Indeed the sum from larger scales is at most $C_\rho k_{j-1}^2\delta_{j-1} U_s$ for $j\ge1$. The ratio $U_s/x\le1+k_j^{-\nu}$ and $K_j\le b_0 K_{j-1}$ give the exponent $9-\nu-b_0\nu>1$ in $k_{j-1}$. The remainder $k_j^{P_0}$ also fits. The constant in the first term of (17) is independent of $\rho$ by (11).

Use the integrating factors $e^{-\lambda s}$ and $e^{-s}$ in (5). On the proposed interval,
$$
 \max\left\{|e^{-\lambda s}z_j(s)-z_j(0)|,\ e^{-s}W_j(s)-W_j(0)\right\}
 \le C H_j^0 h_j\,\xi(s)+ C {\bf1}_{j<N} h_j+o(H_j^0 h_j).          \tag{18}
$$
Here 0 denotes stage entry. The square term integrates to at most $16C(H_j^0 h_j)^2 e^s$, the polynomial to $Ch_j\int_0^\infty e^{-v}(1+v)^6dv$ when present, and the remaining relative cost is at most $C_\rho k_{j-1}(7K_j+C_\rho)=o(1)$. Choose $\eta$ small, $H_*$ large by taking $\rho$ close to one, then $L$ large so the three costs are each at most $H_j^0h_j/30$. Thus
$$
 .8\xi\le |z_j|\le1.2\xi,\qquad W_j\le .2\xi.
$$
This improves (16), and forces the first crossing within (15).

For support, the radial velocity in comparison units is at most $C(p_i+e_i)$ on $\mathcal A$ including the fixed time normalization. During stages $j>i$, $p_i\le C_\rho\delta_i$ by (16). Integrating over these stages costs at most
$$
 C_\rho(\delta_i+k_{i-1}^2)\sum_{j\ge i}\rho^{j-i}(7K_j+C_\rho)=o(1)
$$
by (8). During its own stage the cost is at most $C\eta+o(1)$ by integrating $4\xi$. Choose $\eta$ to keep the total below $1/10$. Characteristics carrying the two profile transitions and initial perturbation thus remain strictly in $\mathcal A$. The boundaries of the initially constant inner and outer regions have the same bound, so the plateaux persist on $r<1/3$ and $r>2$. With (10) and (16) strict before any possible exit, smooth continuation from §6 proves all these estimates through the crossing.

### 9.3. Transfer across a different gap

Fix $j\ge1$, set $i=j-1$ and $S=S_j$. We show
$$
 |z_i(S)-h_i\gamma z_j(S)|\le h_i H_*/10,\qquad
 W_i(S)\le h_i H_*/10.                                             \tag{19}
$$
The essential distinction is that $h_j$ fixes the growth time but $h_i$ fixes the outgoing size. For $l<j$, (16) gives
$$
 \sup_{0\le s\le S}p_l(s)+\int_0^S e^{\rho(S-s)}p_l(s)\,ds
 \le C_\rho D_{lj}.                                                \tag{20}
$$
Indeed the integral of $x$ is at most $x(S)/(1-\rho)$ and that of $\delta_j e^{\beta\rho s}$ is at most $C_\rho S k_j^{6\nu}=o(1)$.

Apply variation of constants to the equation for $z_i$ with time factor $\rho$. A source $J$ inside the right side of (5) contributes $\rho\int_0^S e^{\rho\lambda(S-s)}J(s)\,ds$. The following estimates also hold for the complementary inequality with growth $\alpha\rho$.

* The propagated entry, divided by $h_i$, is bounded by
$$
 C_\rho h_j^{-\rho}\delta_i\delta_j/h_i
 =C_\rho k_i^{-\nu} k_j^{7(1-\rho)-\nu}
 \le C_\rho k_j^{7(1-\rho)-2\nu}=o(1).
$$
* The quadratic and velocity errors cost $C_\rho(\delta_i^2+k_{i-1}^2\delta_i)=o(h_i)$ by (20), since $2/b_0-\nu>0$. The sum from larger comparisons costs at most $C_\rho\delta_i k_{i-1}^2=o(h_i)$ by the same bound.
* The discarded part costs at most $C_\rho h_i h_j e^{\rho S}\int_0^\infty e^{-\rho s}(1+s)^6ds=o(h_i)$. The uniform remainder costs at most $C_\rho k_j^{P_0} h_j^{-\rho}=o(h_i)$ since $h_j\le h_i$.
* The higher multipoles of the current comparison cost at most $C_\rho h_i k_i^2$ by integrating $p_j\le4\xi$ with the same kernel. For the complementary estimate use the whole current forcing with the smaller kernel, giving at most $C h_i\eta/(1-\alpha)$ since $\xi(S)\le2\eta$.

By (13) the leading term has factor $\rho Q_{ij}=h_i$. Therefore
$$
 z_i(S)=h_i c\int_0^S e^{\rho\lambda u}{\cal M}(\Theta+f_j(S-u))\,du+o(h_i),
 \qquad W_i(S)\le C h_i\eta+o(h_i).                               \tag{21}
$$
We detail the error in replacing the moment by $m e^{-\lambda u}z_j(S)$. In the current equations (5) the absolute sizes of the nonlinear and external terms are bounded by
$$
 C\eta^2 e^{-2u}+C_\rho k_{j-1} e^{-u}+C h_j(1+S)^6,\qquad u=S-s.
$$
This uses (17) and the fact that the projection of the forcing is bounded by $C G_j$. For $z_j$ integrate backwards from the exit, using the kernel $e^{-(u-v)}$ for $0\le v\le u$. The resulting difference is bounded by
$$
 C\eta^2e^{-u}+C_\rho k_{j-1}u e^{-u}+C h_j(1+S)^6.
$$
For $W_j$ integrate forwards, with $u\le v\le S$ and kernel $e^{\alpha(v-u)}$, including the propagated entry $O_\rho(h_j e^{\alpha(S-u)})$. This gives at most
$$
 C\eta^2 e^{-2u}+C_\rho k_{j-1}e^{-u}
 +C_\rho h_j(1+S)^7 e^{\alpha(S-u)}.
$$
Against $e^{\rho u}du$ the total cost is $C\eta^2/(1-\rho)+o(1)$. In particular the polynomial terms are bounded by $C_\rho h_j(1+S)^8 e^{\max(\rho,\alpha)S}=o(1)$, uniformly by (15). The discarded exponential tail in extending the principal integral to infinity costs $O_\rho(e^{-(1-\rho)S})=o(1)$. Consequently
$$
 |z_i(S)-h_i\gamma z_j(S)|\le C h_i\eta^2/(1-\rho)+o(h_i).
$$
Dividing by $h_i H_*$ bounds the leading relative cost by $C\eta|\lambda|/|cm|$. The analogous cost for $W_i$ is at most $C\eta/H_*$. These are compatible with the earlier choices, first decreasing $\eta$, then increasing $H_*$, then increasing $L$. This proves (19). As $|z_j(S)|=\eta$, the next instance of (14) follows. The induction is complete for every finite $N$.


## 10. A global limit with immediate departure

Keep the parameters fixed as just chosen. The smooth approximations $X=X^{(N)}$ exist for all positive times, also past the last comparison. Their $L^1,L^2,L^\infty$ bounds are uniform by volume preservation and summability. The initial data converge strongly in $L^1\cap L^2$ and uniformly to (7). For any compactly supported smooth test $\varphi$, the time Lipschitz constant of its pairing with $X$ is bounded by $\|\nabla\varphi\|_\infty\|X(0)\|_2^2$. A diagonal Arzelà–Ascoli argument on a countable dense family, followed by the uniform $L^2$ bound, gives convergence to $\theta$ uniformly on compact time intervals in every fixed weak $L^2$ pairing. Thus $\theta\in C_w([0,\infty);L^2)$ and $\theta(0)=a$. The $L^\infty$ and $L^1$ bounds pass by testing locally, then exhausting space. The negative part of the finite initial sum is bounded in $L^2$ by $2A_N h_N r_N\|g\|_2$ since (7) has nonnegative summands. Its norm is preserved under transport, giving $\theta\ge0$. For each $t$, $\|\theta(t)\|_2\le\|a\|_2$. Weak continuity and this bound imply strong $L^2$ convergence at zero. They make no assertion of norm monotonicity between arbitrary later times.

Here is the flux passage on the unbounded domain. For a component $T_\varepsilon$ of $V_\varepsilon$ and real test coefficient $b$ smooth with compact support, skew-adjointness gives
$$
 2\langle X,b T_\varepsilon X\rangle
 =\langle X,(b T_\varepsilon-T_\varepsilon b)X\rangle .
$$
The commutators converge in operator norm to the compact commutator with the exact Riesz component. Their kernels have factor $b(x)-b(y)$ times a kernel bounded by $C|x-y|^{-2}$ uniformly, by scaling near the smoothing radius and separation elsewhere. The part $|x-y|<v$ costs $O(v)$ by Schur. On the complement the kernels converge in Hilbert–Schmidt norm by domination, since one point lies in the compact support and $|x-y|^{-4}$ is integrable at infinity. This also identifies the limit with the exact commutator by strong convergence on fixed $L^2$ inputs. Thus the quadratic forms pass to the limit at each time. Integrate with $b$ a component of a spacetime test gradient, using the uniform flux bound for domination. This gives (1) with its ordinary integrable flux. The Hamiltonian is finite initially by $a\in L^1\cap L^2$ and conserved by §2 since $\theta$ belongs to $L^3_{t,x}$ on finite intervals.

For each fixed $j$ use the bounded linear functional
$$
 \mathcal P_j f=P\left({\bf1}_{\mathcal A}(y) f(r_j y)/A_j\right).
$$
At $t_j^{(N)}$ every larger comparison is constant on this annulus, hence invisible to $P$. The current profile is radial. The remainder $Z$ in these units has $L^2$ norm at most $C A_b r_b/(A_j r_j)=C q k_j^2$ by (10). Increasing $L$ in the original choices if needed gives
$$
 |\mathcal P_j X^{(N)}(t_j^{(N)})|\ge\eta/2 \qquad(N\ge j).
$$
The times satisfy
$$
 0<\frac{\tau_j}{\sigma}\log\frac{\eta}{2H_* h_j}
 \le t_j^{(N)}
 \le \sigma^{-1}\sum_{l\ge j}\rho^l(7K_l+C_\rho).
$$
The right side goes to zero with $j$ by (6). Extract one further diagonal subsequence so every fixed $t_j^{(N)}$ converges to $t_j^*>0$. Uniform convergence of the fixed pairings and weak continuity give $|\mathcal P_j\theta(t_j^*)|\ge\eta/2$ for all $j$. The order matters here. Each functional is fixed before passing to the limit in $N$, so its norm may depend on $j$.

Finally rotate $\theta$ by angles in $[0,\pi/2)$. Equation (1) commutes with these rotations and (7) is unchanged. Each pairing above acquires a fourth-harmonic phase, different for every two angles in this range. It vanishes identically on the stationary solution. For any initial time interval choose $j$ large so $t_j^*$ lies in its interior. Continuity preserves the distinction for an open time interval and therefore on a set of positive spacetime measure. Reflecting as in §1 gives the required family for the stated velocity convention. $\square$
