# Immediate nonuniqueness for bounded planar scalars throughout the intermediate SQG range

## 1. Result

Fix $0<\alpha<1$. On $\mathbb R^2$ use $\Lambda=|D_x|$ and $\nabla^\perp=(-\partial_2,\partial_1)$.

**Theorem.** There is a continuous, nonnegative, radial, compactly supported datum $a$, smooth off the origin, with a stationary solution and uncountably many other global distributional solutions of
$$
 \partial_t\theta+\operatorname{div}(\theta u)=0,
 \qquad u=-\nabla^\perp\Lambda^{\alpha-2}\theta.
$$
Any two differ on a set of positive measure in every initial time interval. All are nonnegative and bounded uniformly for $t\ge0$ in
$$
 L^1\cap L^\infty\cap\dot H^{(\alpha-2)/2}.
$$
They conserve the Hamiltonian. Their supports stay in a common ball on each bounded time interval. For some $\kappa>0$ and all sufficiently small $t>0$ they satisfy
$$
 \|\theta(t)-a\|_\infty\le \exp(-\exp(\kappa/t)).                    \tag{1}
$$
The datum belongs simultaneously to $W^{s,p}$ for $1\le p\le\infty$, $0\le s<\alpha+2/p$. The positive-order bounds concern the datum and the stationary solution only. For each moving solution we prove order zero.

**Endpoint convention.** For $p<\infty$ we obtain strong measurability into $L^p$ and the usual Bochner bound. For $p=\infty$ we obtain an essentially bounded spacetime scalar with weak-star measurable spatial slices, meaning that pairing with each spatial $L^1$ function gives a measurable function of time. This is the usual bounded-scalar interpretation. Strong Bochner measurability into $L^\infty$ would additionally require an essentially norm-separable range. We do not establish that property, even though (1) gives norm convergence at zero. If that stronger convention is required, this proof leaves that interpretation of the endpoint open.

Thus the same pair works at $s=0$ for every $p$ in [PC-12957](https://openrsi.foundation/openrsi-physics/commons/p/PC-012957/), including both endpoints. At $\alpha=1$ the [PC-3527 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/14759) already claims bounded plane solutions. We make no new claim there. At $\alpha=0$ the velocity and low-frequency estimates used here change, and the problem excludes this value.

**Relation to earlier arguments.** We use the concentric profiles, symmetry and near-resonant instability mechanism of [Chen, #3028](https://github.com/bochencs/pc12959-sqg-bounded-weak-nonuniqueness/blob/c2e061e9ce2ad724f82cf098733964d404e8fecf/PROOF.md), and the variable spacings and separation at all scales of [#14759](https://github.com/gitchw/physics-commons-contributions/blob/b42a452aad48b2408702892714275ab665119734/pc3527/proof.md). The former is periodic and the latter treats the classical kernel. See also the forced vortex construction of [Castro, Faraco, Mengual and Solera](https://arxiv.org/abs/2502.10274) and the Euler arrays of [Hou, Qin, Song and Zhang](https://arxiv.org/abs/2610.40552). We give the estimates here without assuming the correctness of either earlier submission. The main changes are a spectral certificate uniform over the exponent interval, a different limit for the thin layers, and direct confinement of all inner transported scalars. That confinement allows the argument to follow actual smooth labels, avoiding auxiliary comparison flows or any derivative bound once a label leaves the induction.

**Outline.** A small fourth harmonic at the innermost radius grows to a fixed size in that label's own units. Its fourth moment then excites the next larger label. The two growth rates are nearly equal, so the integrated signal dominates the later influence of the released inner labels. The physical stage lengths form a summable series. Removing the innermost cutoff leaves a detectable fourth harmonic at each fixed radius even though the initial perturbation disappears. Sections 2–4 establish the local estimates, §§5–8 propagate them and §9 passes to the plane equation.

For the proof initially take the positive velocity
$$
 V f=\nabla^\perp (K*f),\qquad K(x)=\frac{|x|^{-\alpha}}{2\pi}.
$$
With Fourier variable $\xi$ for the symbol $|\xi|$, the kernel of $\Lambda^{\alpha-2}$ is $b_\alpha K$ with $b_\alpha=2^{\alpha-1}\Gamma(\alpha/2)/\Gamma(1-\alpha/2)>0$. This follows by integrating the heat kernel $(4\pi s)^{-1}\exp(-|x|^2/(4s))$ against $s^{-\alpha/2}\,ds/\Gamma(1-\alpha/2)$. If $X$ solves the equation with $V$, then $X(b_\alpha t,Jx)$, $J(x_1,x_2)=(x_1,-x_2)$, solves the stated problem since $V(f\circ J)=-J(Vf)\circ J$. We use this conversion at the end. Constants may depend on the fixed exponent, with no uniformity required as it approaches an endpoint.

## 2. A spectral inequality for all exponents

Put $x=\alpha/2$, $b=7/10$ and define
$$
 I_n(v)=\int_{-\pi}^{\pi}|v-e^{i\phi}|^{-\alpha}\cos(n\phi)\,\frac{d\phi}{2\pi},
 \qquad c_0=1,\qquad c_m=\frac{x(x+1)\cdots(x+m-1)}{m!}.
$$
The binomial expansion gives $I_n(v)=\sum_{l\ge0} c_l c_{l+n}v^{2l+n}$ for $0<v<1$ and $n\ge0$. Also $I_n(1/v)=v^\alpha I_n(v)$. The formula extends continuously to 1 for $\alpha<1$ by domination by a multiple of $|\phi|^{-\alpha}$ near 1. The coefficients are positive and decrease in $n$. Write $D_n=I_1(1)-I_n(1)$ and
$$
 Z=\tfrac12 (b^{-1}+b^{1+\alpha})I_1(b).
$$
We will use exactly the following strict inequalities
$$
 |Z-D_4|< b^{\alpha/2} I_4(b),\qquad D_8-Z>I_8(b).              \tag{2}
$$

Here is a finite rational certificate, detailed to permit independent reproduction with or without [the script](verify.py). Normalize all terms in (2) by dividing by $x$. For $m\ge1$ put $d_m=c_m/x$, using $d_1=1$, $d_{m+1}=d_m(m+x)/(m+1)$ even at $x=0$. Both $d_m$ and $c_m$ are nondecreasing in $x$. Telescoping gives
$$
 \frac{D_n}{x}=(1-x)\sum_{l\ge0} c_l \sum_{i=1}^{n-1}\frac{d_{l+i}}{l+i+1}.
$$
The sum after multiplication by $1-x$ has tail from $l=N$ at most $2(n-1)/N$. Indeed $c_l\le c_l(1/2)\le1/\sqrt{l+1}$ by induction, and $d_m\le 2c_m(1/2)$. Compare the summands with $2(n-1)/(l+1)^2$. For $I_n(b)/x$ the tail after the first $R$ terms is at most $b^{2R+n}/(1-b^2)$ since $c_l,d_m\le1$. The normalized difference and off-diagonal bounds thus extend to the closed test interval. We never use a finite value for $I_n(1)$ at $\alpha=1$.

Use the 32 intervals $[u,v]=[j/64,(j+1)/64]$, $0\le j<32$. Take $N=512,R=48$. Evaluate the two positive finite sums at $u$ for lower bounds and at $v$ for upper bounds. For the diagonal sum multiply by $1-v$ and $1-u$, respectively, and include the indicated tail in each upper bound. To bound $Z/x$ multiply the bounds for $I_1(b)/x$ by $(b^{-1}+bB)/2$, taking $B=1-4v/5$ below and $B=1-3u/5$ above. These bounds on $b^{2x}$ follow from $e^{2/5}>10/7$, the tangent bound for the exponential and the chord on $[0,1/2]$. Use $b^x\ge4/5$. In the script, each recurrence for $d_m$ and $c_m=xd_m$ and each division by $l+i+1$ rounds down at the left and up at the right to multiples of $10^{-16}$. All further arithmetic is rational.

With $C=b^x I_4(b)$ the resulting minimum lower bounds, rounded down to millionths, are

| Expression | Lower bound |
|---|---:|
| $(C+Z-D_4)/x$ | 0.015926 |
| $(C+D_4-Z)/x$ | 0.037746 |
| $(D_8-Z-I_8(b))/x$ | 0.105202 |

This proves (2). No sampling assumption is used.

## 3. A smooth vortex and the two couplings

Let $R_1=b,R_2=1$ and $a_1=b^\alpha,a_2=-1$. Use two probability measures $\nu_l$ given by the images of the same smooth probability density, positive on $(-1,1)$ and zero outside, under $t\mapsto R_l(1+dt)$. Fix $d>0$ sufficiently small below. Define $\Theta(\infty)=0$ and
$$
 \Theta'(r)\,dr=\sum_{l=1}^2 a_l\,d\nu_l(r).
$$
This smooth radial scalar is nonnegative, constant near zero and supported inside the disk of radius $1.1$ for $d<1/10$. Its angular speed is
$$
 \Omega(r)=\frac1r\int s^{1-\alpha}I_1(r/s)\Theta'(s)\,ds,
$$
by moving the gradient onto the profile. The constant term $x\int s^{-\alpha}\Theta'(s)\,ds$ vanishes because $\sum_l a_l R_l^{-\alpha}=0$ and the widths are proportional. Hence $\Omega(r)=O(r^2)$.

Denote $\partial_\phi$ by $D$ and let $\mathcal A=\{1/3\le |y|\le2\}$. Work with quarter-turn invariant perturbations supported in this annulus. Their linear generator is
$$
 \mathcal L=-\Omega D-\nabla\Theta\cdot V.
$$
In mode $n>0$, on scalars $\Theta'h(r)e^{in\phi}$, it acts by $in A_n$ on $h$, where
$$
 A_n h(r)=\frac1r\int s^{1-\alpha}
 [I_n(r/s)h(s)-I_1(r/s)h(r)]\Theta'(s)\,ds .                 \tag{3}
$$
Indeed the radial component of $V$ is $-r^{-1}D(K*\,\cdot\,)$. Mode zero has generator zero. Negative modes follow by conjugation.

On $L^2(\mathcal A)$ the term $T=-\nabla\Theta\cdot V$ is compact. Cutting away distances below $\delta$ costs $O(\delta^{1-\alpha})$ by Schur's test, and the remaining kernel is square integrable. In each fixed mode, off the imaginary axis every spectral point is therefore an isolated eigenvalue of finite multiplicity. Every eigenvector there factors as above, by dividing its equation by the nonvanishing smooth multiplier $\lambda+in\Omega$. It is smooth since for compactly supported inputs $V$ gains $1-\alpha$ derivatives locally. Indeed the low-frequency $L^2$ bound follows from the Fourier $L^\infty$ bound and $\int_0^1 r^{2\alpha-1}dr<\infty$, and the high-frequency bound is the multiplier estimate. Iteration also works for Jordan chains, starting with the eigenvector. The factors are bounded on the layers by the divided equations. Conversely, at fixed $d$ multiplying by $\Theta'$ injects the layer space below into scalar $L^2$ and intertwines the generators.

Give layer $l$ the measure $r^2|a_l|d\nu_l(r)$. In their direct sum the diagonal blocks are self-adjoint and the off-diagonal blocks have the form $B,-B^*$, since
$r s^{1-\alpha}I_n(r/s)=s r^{1-\alpha} I_n(s/r)$.
Define
$$
 U_n=I_1(b)/b-D_n,\qquad W_n=D_n-b^{1+\alpha} I_1(b).
$$
Uniformly for $n\ge k$, as $d\downarrow0$,
$$
 A_{11}\le U_k+o(1),\quad A_{22}\ge W_k-o(1),\quad
 \|B\|\le b^{\alpha/2}I_k(b)+o(1).
$$
For the same-layer term write the bracket as $I_n(h(s)-h(r))-(I_1-I_n)h(r)$. The first term in the real quadratic form is
$$
 -\tfrac12 a_l|a_l|\iint r s^{1-\alpha}I_n(r/s)|h(s)-h(r)|^2\,d\nu_l(r)d\nu_l(s).
$$
Use its sign, monotonicity in $n$ and continuity for fixed $k$ for the rest. In the cross term the pointwise majorant tends to $I_k(b)/b$ for the map from layer two to one in probability measures. The limiting layer masses are $b^{2+\alpha},1$, giving the displayed norm by Cauchy–Schwarz. A nonreal eigenvalue requires equal layer norms by the signed adjoint identity. With both normalized to one the real parts give $W_k-o(1)-\|B\|\le U_k+o(1)+\|B\|$. This contradicts (2) for $k=8$.

For mode four identify the layer spaces with two fixed probability spaces by the affine radius maps. Their norms are uniformly equivalent to the fixed norms. By uniform continuity of the kernels in (3) the operators converge in norm to the following direct sum. On constants in each layer the matrix is
$$
 M=\begin{pmatrix} U_4&-I_4(b)/b\\ b^{1+\alpha}I_4(b)&W_4\end{pmatrix}.
$$
On the two mean-zero subspaces the operators are scalars $U_4-I_4(1)$ and $W_4+I_4(1)$, respectively, since the integral terms average to zero. By (2) the matrix has a simple conjugate pair of nonreal roots. Here $U_4-W_4=2(Z-D_4)$ and the product of the off-diagonal entries is $-b^\alpha I_4(b)^2$. The two real scalars are distinct since $I_4(1)>b^{\alpha/2} I_4(b)>|Z-D_4|$. Take disjoint small circles around these four points. Norm convergence and the resolvent identity confine the spectrum to these disks and give norm convergence of the contour projections. In each real disk the whole perturbed projection range has definite sign for the form given by the first squared layer norm minus the second. Indeed it is uniformly close to one coordinate subspace, and the weights converge to positive constants. This excludes nonreal eigenvalues in these two disks. Each nonreal disk retains rank one. This argument uses finiteness at the diagonal and does not need a divergent self-interaction.

Choose the lower root $\zeta$ of the perturbed operator and define $\sigma=\Re(4i\zeta)>0$, $\lambda=4i\zeta/\sigma=1+i\omega$. Normalize its factor $h$ by first-layer average one. Put $g=\Theta'h e^{4i\phi}$ and let $P$ take the coefficient of $g$ under the growing scalar spectral projection in mode four, so $Pg=1$. This is bounded on $L^2(\mathcal A)$ by fixed-mode spectral isolation. The scalar and layer spectral projections intertwine on factored inputs by the resolvent identity, with spectral variable multiplied by $4i$. The only growing modes in this symmetry class are $g,\bar g$.

Identify $y$ with $y_1+i y_2$. Set
$$
 \mathcal M(f)=\int \bar y^4 f(y)\,dy,\quad m=\mathcal M(g),\qquad
 c=\frac{c_4}{2\pi\sigma}\,P(4i\Theta' r^{-\alpha-5}e^{4i\phi}).
                                                               \tag{4}
$$
Both $m,c$ are nonzero. As $d\downarrow0$, $m/(2\pi)$ tends to $b^{5+\alpha}-h_2^*$, where $(1,h_2^*)$ is the limiting eigenvector of $M$ with nonreal second coordinate. The incoming real factor tends to $(b^{-\alpha-5},1)$ on the two layers. Its projection onto either nonreal eigenline is nonzero by conjugation. Fix the width from now on.

## 4. Estimates for a transported annulus

Let $V_\delta$ be $V$ convolved with $\chi_\delta(y)=\delta^{-2}\chi(y/\delta)$ for a fixed smooth radial nonnegative unit mass $\chi$ supported in the unit disk. On compactly supported $H^5$ inputs the velocity has bounded $H^5$ norm by the multiplier estimate of §3. Moreover
$$
 \|(V_\delta-V)f\|_{H^5}\le C\delta^{1-\alpha}\|f\|_{H^5}            \tag{5}
$$
by $|1-\widehat\chi(\delta\xi)|\le C\min(1,\delta|\xi|)$. A smooth radial profile has a tangential velocity even after smoothing.

In local time $s$ suppose $\Theta+f$ is transported with
$$
 \sigma f_s=-(V_\delta(\Theta+f)+H)\cdot\nabla(\Theta+f),
$$
where $H$ is divergence free and equivariant under quarter turns. We assume $f$ is real, smooth, symmetric and supported in $\mathcal A$. Write $z=Pf$, $w=f-zg-\bar z\bar g$, $e=\|H\|_{C^7(\mathcal A)}$ and $G=\|H\cdot\nabla\Theta\|_{H^5}$. We use zero extensions for supported Sobolev norms. The norm $\|H\|_{C^7}$ only involves values on the annulus. Products with supported smooth functions below may equivalently be estimated there by differentiating each factor. There is a norm $W=W(w)$ equivalent to $H^5$ on the complement such that with $p_f=|z|+W$ and $\mu_0=1/2$,
$$
 \begin{aligned}
 z_s&=\lambda z-\sigma^{-1}P(H\cdot\nabla\Theta)
       +O((p_f+e+\delta^{1-\alpha})p_f),\\
 D_s^+ W&\le\mu_0 W+C((p_f+e+\delta^{1-\alpha})p_f+G),\\
 \mathcal M(\Theta+f)&=mz+O(W).
 \end{aligned}                                                     \tag{6}
$$
The first bound follows from the $L^2$ projection and (5), and the last one follows by angular integration.

Here are details for the middle estimate. In unscaled time $\mathcal L$ generates a group on the symmetric $L^2(\mathcal A)$ space by bounded perturbation of the unitary differential rotation group. Its time-one map is a compact perturbation of a unitary operator by Duhamel's formula and compactness of $T$. Indeed the integrand with the compact operator in the middle is norm continuous by finite-rank approximation and strong continuity of the groups and their adjoints. Outside the unit disk the spectrum consists only of isolated eigenvalues of finite multiplicity by analytic Fredholm theory. The growing pair and its complement are invariant summands. An exterior eigenvalue on the complement would have a finite-dimensional eigenspace invariant under the whole group, whose generator there would have an eigenvalue of positive real part. Taking an angular Fourier component contradicts §3. Consequently for the restricted group $S(t)$ the spectral radius formula for $S(1)$ and local boundedness give
$\|S(t)\|_{2\to2}\le C_\epsilon e^{\epsilon t}$ for every $\epsilon>0$ and $t\ge0$.

For smooth supported $w$ use the norm
$$
 |w|_*^2=\sum_{k+l\le5}\mu^{2k}\|\nabla^kD^l w\|_2^2.
$$
With full derivative tensors this is equivalent to $H^5$ for fixed $\mu>0$. Choose $\mu$ small enough that
$$
 \Re (w,\mathcal L w)_*\le(\sigma/8)|w|_*^2+C_0\|w\|_2^2.
$$
Indeed commuting the tensors through $D$ gives skew rotations on their indices. Each derivative hitting $\Omega$ loses at least one Cartesian derivative for at most one extra $D$, hence costs $O(\mu)|w|_*^2$. The operator $T$ commutes with $D$. Its leading terms on differentiated inputs are compact on the annulus, and terms differentiating its coefficient are bounded by $C_\mu\|w\|_{H^4}|w|_*$. These cost an arbitrarily small multiple of the squared norm plus $C\|w\|_2^2$. Otherwise a sequence bounded in $H^5$ with $L^2$ norm tending to zero would contradict compactness, since its derivatives converge weakly to zero and converge strongly through order four.

Set $a_*=\sigma/2$ and add
$$
 2C_0\int_0^{T_*} e^{-2a_*t}\|S(t)w\|_2^2\,dt
$$
to $|w|_*^2$ to obtain $W^2$. Its added term differentiates along the linear group to $2a_*$ times that term plus
$2C_0(e^{-2a_*T_*}\|S(T_*)w\|_2^2-\|w\|_2^2)$. The negative part cancels the lower-order cost. For large fixed $T_*$ the endpoint fits in the remaining gap from $\sigma/8$ to $a_*$. This proves the linear estimate.

Beyond the linear part the transport velocity is $v=V_\delta f+H+(V_\delta-V)\Theta$. The extra source besides $-H\cdot\nabla\Theta$ is $-(V_\delta-V)f\cdot\nabla\Theta$, bounded in $H^5$ by (5). For transport of $w$ by $v$ the leading term in each differentiated energy vanishes by incompressibility. In the commutators the differentiated products have total order at most six, at most five on either factor. Put the factor with at most three derivatives in $L^\infty$ by $H^5$ embedding. Terms from angular coefficients have the same bounds on the annulus. The cost in the squared energy is $C(p_f+e+\delta^{1-\alpha})W^2$. Removing the growing projections costs the same by their $L^2$ bounds and smooth eigenvectors. The added form needs only $L^2$ control of projected transport. Transporting the two eigenvector terms costs $C(p_f+e+\delta^{1-\alpha})|z|$ in $H^5$. These bounds give (6) after time normalization, also at $W=0$ by the equation and the upper right derivative.

## 5. Scales and actual transported labels

Choose a small exit size $\eta>0$ depending on the profile, then $3/4<\rho<1$ sufficiently close to one. Write $q=\rho^{-1}$ and $d_*=6+\alpha$. Use
$$
 \gamma=\frac{cm}{(1-\rho)\lambda},\quad H_*=|\gamma|\eta,
 \qquad H_j^0=\begin{cases}1&j=N,\\H_*&j<N.\end{cases}
$$
We take $H_*$ large. Choose an integer $J_0$ large enough that $q(J_0/(J_0+1))^2>1$. For $j\ge0$ set
$$
 K_j=\frac{L q^j}{(j+J_0)^2},\quad k_j=e^{-K_j},\quad
 r_0=1,\quad r_{j+1}=k_j r_j,\quad
 \tau_j=\rho^j,\quad A_j=r_j^\alpha/\tau_j,\quad h_j=k_j^{d_*}.
                                                               \tag{7}
$$
In bounds put $k_{-1}=k_0$. Take $L$ large after all preceding choices. Consecutive $K_j$ ratios lie between a constant greater than one and $4/3$. We use
$$
 \sum_{l\ge j}\rho^{l-j}K_l=Lq^j\sum_{l\ge j}(l+J_0)^{-2}.
                                                               \tag{8}
$$
For every fixed $\epsilon>0$ the right side times $k_{j-1}^\epsilon$ tends to zero uniformly in $j$ as $L\to\infty$. Indeed $K_{j-1}\ge c_\rho L a_0^j$ for some $a_0>1$ including the outer convention. All $o(1)$ below are uniform in the cutoff $N$ and all indices in this limit at fixed preceding choices. Constants marked by $\rho$ can depend on those choices. Unmarked constants used to choose $\eta,\rho$ depend only on the exponent, profile and fixed cutoffs.

The datum is
$$
 a(y)=\sum_{i\ge0} A_i\Theta(y/r_i).
$$
We can arrange $A_{i+1}/A_i=q k_i^\alpha<1/2$. This gives the asserted support, continuity and smoothness off zero. Its tangential velocity makes it stationary by angular integration. For the usual integer or Slobodeckij norms, a summand has $W^{s,p}$ norm at most $C_{s,p} q^i r_i^{\alpha+2/p-s}$ by dilation, also at $p=1,\infty$ with $1/\infty=0$. The series converges for each strictly positive exponent of $r_i$. The same conclusion in the Bessel potential convention follows by the inhomogeneous dyadic estimate $\sum_{m\ge0}2^{sm}\|\Delta_m f\|_p$ with one low block, using an integer derivative of order greater than $s$ above the scale $r_i^{-1}$ and the undifferentiated bound below it for $s>0$. For $s=0$ simply use $L^p$.

At cutoff $N$ start with the sum through $N$, perturbing only the last profile by $h_N(g+\bar g)$ in its own coordinates. Transport each summand $X_i$ by the common velocity $V_{\varepsilon_N} X$, where $X=\sum_{i=0}^N X_i$. The mollifier radius is chosen last and can be arbitrarily small, with
$$
 \delta_i=\varepsilon_N/r_i,\qquad
 \delta_i^{1-\alpha}\le k_N^4\quad(0\le i\le N),\qquad \varepsilon_N\to0.
                                                               \tag{9}
$$
These are global smooth solutions of the regularized system. In fact the smoothed kernel $K_\varepsilon^V=\nabla^\perp K*\chi_\varepsilon$ has bounded derivatives of every order. Solve the flow equation
$$
 \dot\Phi_t(y)=\int K_\varepsilon^V(\Phi_t(y)-\Phi_t(y'))X(0,y')\,dy',
 \qquad\Phi_0(y)=y.
$$
It has bounded Lipschitz right side in the uniform norm of the displacement. The resulting smooth spatial flow preserves area and quarter-turn symmetry. In particular $\|X_i\|_p\le C A_i r_i^{2/p}$ for all times.

Start at $t_{N+1}=0$ and proceed downwards through stages $j=N,\ldots,0$. During stage $j$ write
$$
 X_i(t,r_i y)=A_i(\Theta+f_i)(y)\quad(i\le j),\qquad B=\sum_{l>j}X_l.
$$
The already released labels in $B$ are still transported. No differentiability estimate on them will be used. The local velocity unit for label $i$ is $A_i r_i^{1-\alpha}=r_i/\tau_i$. Define $H_i$ as the velocity in this unit from all labels except $i$. Thus (6) holds in time $\sigma t/\tau_i$ with smoothing $\delta_i$. Use $p_i,z_i,W_i,e_i,G_i$ for the quantities in (6). In stage time $s=\sigma(t-t_{j+1})/\tau_j$ the rate for label $i$ is $\rho^{j-i}$ times its local rate. Stop at the first $|z_j|=\eta$ and call the time $t_j$, with stage length $S_j$ in $s$ units. There is no change of any surviving label at a switch.

We provisionally work up to $d_*K_j+C_\rho$ where $C_\rho>2+|\log\eta|+|\log H_*|$, while the active perturbations are supported in $\mathcal A$ with $p_i\le1$. We verify these conditions below.

## 6. Confinement and interaction estimates

For $j<N$ put $b'=j+1$. At stage entry suppose $B$ is supported in $|y|\le2r_{b'}$ in physical coordinates. Then throughout the provisional interval its support lies in
$$
 |y|\le C(1+s)r_{b'}.                                             \tag{10}
$$
The constant is independent of $\rho$. The smallness threshold for $k_0$ can depend on $\rho$. To see this, the normalized scalar $B(r_{b'}\,\cdot\,)/A_{b'}$ has bounded $L^1$ and $L^\infty$ norms by label transport and geometric summation. Since $|\nabla K(y)|\le C|y|^{-1-\alpha}$, splitting at radius one bounds the velocity of this scalar in $L^\infty$ by the sum of these norms times $C_\alpha$, including after smoothing. In radius $r_{b'}$ and time $s$ units its contribution to speed is at most $Cq/\sigma$.

At physical radius $R\le r_j/8$, each larger profile is tangential. Its annular perturbation gives radial speed at most $C (r_i/\tau_i)(R/r_i)^3$. Indeed near zero the field is smooth by separation, is odd by symmetry, and its linear term commutes with a quarter turn and has trace zero, so is a rigid rotation. Derivatives through third order are uniformly bounded in local coordinates after smoothing by (9). Thus for $Y=R/r_{b'}$ the active contribution to outward speed in $s$ units is at most
$$
 C Y^3\sum_{i\le j}\rho^{j-i}(r_{b'}/r_i)^2\le C k_j^2 Y^3 .
$$
Up to $Y=k_j^{-1/2}$ this is at most $C k_j Y$. Integrating the resulting scalar inequality from $Y\le2$ gives (10) and strictly improves this provisional radius because $k_j^{1/2}(1+d_*K_j+C_\rho)=o(1)$. At release, the old $B$ therefore occupies a disk of radius $o(r_j)$, while the newly released $X_j$ is supported within $2r_j$. This proves the entry condition at the next stage. Initially $B=0$. This is the step using $\alpha<1$ essentially.

For $l>i$ put $R_{il}=r_l/r_i$, $Q_{il}=q^{l-i}R_{il}^{d_*}$. The following estimates apply to all active labels
$$
 \begin{aligned}
 e_i&\le C\left(k_{i-1}^2+k_i^{2+\alpha}+\sum_{l<i}\rho^{i-l}p_l\right),\\
 G_i&\le C\left(\sum_{l<i}\rho^{i-l}R_{li}^2p_l
          +\sum_{i<l\le j}Q_{il}p_l
          +\mathbf{1}_{j<N}Q_{i,j+1}(1+s)^4\right).
 \end{aligned}                                                    \tag{11}
$$
For an active $l>i$ its contribution to $-\sigma^{-1}P(H_i\cdot\nabla\Theta)$ equals
$$
 Q_{il}\left(c\,\mathcal M(\Theta+f_l)
         +O((R_{il}^2+\delta_i)p_l)\right).                        \tag{12}
$$

We give the details of (11)–(12).

**Larger radii.** A larger profile, $l<i$, has angular speed vanishing to order two at the origin before smoothing. Smoothing changes the linear coefficient by $O(\delta_l)$ by smoothness. Its tangential field in the observation units costs $C\rho^{i-l}(R_{li}^2+\delta_l)$ in $C^7$. For its perturbation the linear term costs $C\rho^{i-l}p_l$, and the cubic remainder costs $C\rho^{i-l}R_{li}^2p_l$. The linear term has zero action on the radial profile. The estimates hold after differentiation in observation coordinates by the chain rule and separation. For the summed smoothing error use $\delta_l=\delta_i R_{li}$ and (9).

**Smaller radii.** A smaller label in $i$ coordinates contributes a stream with prefactor $(A_l/A_i)R_{il}^2=q^{l-i}R_{il}^{2+\alpha}$ times the integral of $K(y-R_{il}w)$ against its local scalar, with the kernel mollified at radius $\delta_i$. This follows by homogeneity and the velocity unit in §5. The mass bound suffices for $e_i$. For $G_i$ the radial part contributes zero. Expand the stream on the separated annulus in the source point. All nonradial terms through degree three vanish by symmetry. At degree four the positive harmonic of the exact kernel is
$$
 \frac{c_4}{2\pi} |y|^{-\alpha-4}e^{4i\phi}R_{il}^4\bar w^4 .
$$
This follows by multiplying the binomial series of $(1-R_{il}w/y)^{-x}$ and its conjugate. The opposite harmonic is killed by $P$. The next nonradial terms have degree at least six by half-turn symmetry. These Taylor estimates hold through eight observation derivatives by separation. For the smoothed kernel rotation invariance still removes the lower nonradial terms, and the fourth coefficients change by $O(\delta_i)$ in these norms. More explicitly the source moments of degree below four are isotropic or zero, hence give radial functions when contracted against derivatives of a radial kernel. Applying $\sigma^{-1}r^{-1}\Theta'D$ to the stream yields (12), including the exponent $2+\alpha+4=d_*$. All nonradial errors use only the perturbation and thus carry $p_l$.

**Released labels.** For $B$ the same mass bound applies with $l=j+1$. Estimate the Taylor remainder after degree three by (10) and the bounded normalized mass, which costs $C Q_{i,j+1}(1+s)^4$. All source points remain separated. Geometric summation of the mass and radial contributions gives (11).

## 7. Uniform induction and the first crossing

Write
$$
 \beta=1+(1-\rho)/4,\quad \nu=1-\beta\rho=(1-\rho)(1-\rho/4)>0,
 \quad d_i'=k_i^{d_*-\nu},\quad D_{ij}=\prod_{l=i}^{j-1}d_l'
 \quad(D_{jj}=1).
$$
At entry require
$$
 0.9H_j^0 h_j\le |z_j|\le 1.1H_j^0 h_j,\quad W_j\le0.1H_j^0 h_j,
 \qquad p_i\le D_{ij}d_j'\quad(i<j).                              \tag{13}
$$
This holds for $j=N$ by construction. We prove
$$
 \log\frac{\eta}{2H_j^0 h_j}\le S_j\le \log\frac{2\eta}{H_j^0 h_j}.
                                                                    \tag{14}
$$
Put $F_s=h_j e^s$, $\xi_s=H_j^0 F_s$, $U_s=F_s+d_j'e^{\beta\rho s}$. Up to the earlier of the first crossing and the upper bound of (14) use the provisional estimates
$$
 p_j\le4\xi_s,\qquad p_i\le 2D_{ij}U_s\quad(i<j).                 \tag{15}
$$
They hold strictly at entry. Here $\xi_s\le2\eta$ and
$d_j'e^{\beta\rho s}\le C_\rho k_j^{(d_*-1)\nu}=o(1)$.
For $l<i$ the product $D_{lj}$ contains $d_{i-1}'$, so (9), (11) and (15) imply $e_i+\delta_i^{1-\alpha}\le C_\rho k_{i-1}^2$ throughout.

**Waiting labels.** For $i<j$, divide the second line of (11) by $D_{ij}U_s$. The contribution from larger labels is bounded by $2C\sum_{l<i}\rho^{i-l}R_{li}^2D_{li}=o(1)$. The smaller waiting labels cost at most $2C\sum_{i<l<j}Q_{il}/D_{il}=o(1)$ because each quotient is a product of factors $q k_n^\nu$. The current label costs at most $4CH_j^0 Q_{ij}/D_{ij}=o(1)$. The inner group costs at most $Cq(Q_{ij}/D_{ij})e^{-s}(1+s)^4=o(1)$. Thus $G_i=o(1)D_{ij}U_s$. By (6),
$$
 D_s^+ p_i\le \rho^{j-i}\big[(1+C(p_i+e_i+\delta_i^{1-\alpha}))p_i+C G_i\big].
$$
At or below the proposed barrier $2D_{ij}U_s$ the right side is bounded by $\rho(1+o(1))$ times that barrier, strictly less than its derivative since $U_s'\ge\beta\rho U_s$. All norms along the smooth trajectories are locally absolutely continuous. This proves strict control. At exit $2U_{S_j}\le4\eta+o(1)<1$, giving $p_i\le D_{ij}=D_{i,j-1}d_{j-1}'$ for $i<j-1$.

**Current label.** For $i=j$ we have
$$
 G_j\le C\mathbf{1}_{j<N}h_j(1+s)^4+C_\rho k_{j-1}F_s .              \tag{16}
$$
In fact the larger labels contribute at most $C_\rho k_{j-1}^2 d_{j-1}' U_s$ if $j\ge1$. Use $U_s/F_s\le1+k_j^{-\nu}$ and $K_j\le(4/3)K_{j-1}$, so the exponent of $k_{j-1}$ can be taken as $2+d_*-\nu-4\nu/3>1$. The constant for the inner group is independent of $\rho$ by (10). Integrate (6) with the factors $e^{-\lambda s}$ and $e^{-s}$. With 0 denoting entry, this gives
$$
 \begin{aligned}
 \max\{ |e^{-\lambda s}z_j(s)-z_j(0)|,\ e^{-s}W_j(s)-W_j(0)\}
 \le C H_j^0h_j\,\xi_s+C\mathbf{1}_{j<N} h_j+o(H_j^0 h_j).
 \end{aligned}                                                     \tag{17}
$$
Indeed the square integrates to at most $16C(H_j^0 h_j)^2e^s$, the polynomial term uses $\int_0^\infty e^{-v}(1+v)^4dv<\infty$, and the other relative cost is $O_\rho(k_{j-1}(d_*K_j+C_\rho))=o(1)$. By decreasing $\eta$, increasing $H_*$ via $\rho$, then increasing $L$, take the three terms at most $H_j^0 h_j/30$ each. We obtain
$$
 0.8\xi_s\le |z_j(s)|\le1.2\xi_s,\qquad W_j(s)\le0.2\xi_s.
$$
This improves (15) and forces the first crossing within (14).

**Support.** In its local units label $i$ has radial speed on $\mathcal A$ bounded by $C(p_i+e_i)$ because the regularized radial profile is tangential. Through waiting stages $j>i$ the bound $p_i\le C_\rho d_i'$ applies. The total radial movement there and the external-field cost in its own stage are bounded by
$$
 C_\rho(d_i'+k_{i-1}^2)\sum_{j\ge i}\rho^{j-i}(d_*K_j+C_\rho)=o(1)
$$
by (8). In its own stage the remaining movement is at most $C\eta$ by integrating $4\xi_s$. Take the total below $1/10$. The initial transitions and seed are between radii $0.6$ and $1.1$, since the eigenfunction is supported on the transitions. Circles just inside and outside that band remain strictly in $\mathcal A$ under transport, with the inner disk and exterior carrying the same constant states by the flow homeomorphism fixing zero. Thus the perturbation has strictly interior support. Together with (10), the strict improvements of (15) and smallness of $\eta$ exclude any premature failure of the provisional assumptions by continuity. In applying (6) at the beginning of a stage the actual labels have been transported without interruption since time zero.

## 8. Passing the fourth harmonic to the next label

For $j\ge1$ let $i=j-1$ and $S=S_j$. We prove the remaining entry bounds via
$$
 |z_i(S)-h_i\gamma z_j(S)|\le0.1 h_i H_*,
 \qquad W_i(S)\le0.1h_i H_*.                                     \tag{18}
$$
The distinct powers $h_i,h_j$ in the estimates below refer to the outgoing and incoming gaps, respectively.

For $l<j$, (15) implies
$$
 \sup_{0\le s\le S}p_l(s)+\int_0^S e^{\rho(S-s)}p_l(s)\,ds
 \le C_\rho D_{lj}.                                                \tag{19}
$$
In fact $F_s=F_S e^{s-S}$, so
$$
 \int_0^S e^{\rho(S-s)}F_s\,ds
 =F_S\frac{1-e^{-(1-\rho)S}}{1-\rho}\le\frac{F_S}{1-\rho}.
$$
The other term costs at most $C_\rho S k_j^{(d_*-1)\nu}=o(1)$ since $\beta\rho>\rho$. Use variation of constants in (6) for $i$, with source kernel $\rho e^{\rho\lambda(S-s)}$. The following error bounds apply also with the smaller growth rate $\mu_0\rho$ for $W_i$.

The propagated entry divided by $h_i$ is at most
$$
 C_\rho h_j^{-\rho}d_i'd_j'/h_i
 \le C_\rho k_j^{d_*(1-\rho)-2\nu}=o(1).
$$

The quadratic, external transport and self-smoothing errors are $O_\rho((d_i')^2+k_{i-1}^2d_i')=o(h_i)$ by (19) and $2(3/4)-\nu>0$. The forcing from $l<i$ costs $O_\rho(k_{i-1}^2d_i')$ by summing (19) with the coefficients in (11).

The inner group costs at most $C_\rho h_i h_j e^{\rho S}\int_0^\infty e^{-\rho s}(1+s)^4ds=o(h_i)$. The error of (12) from $j$ costs $C_\rho h_i(k_i^2+\delta_i)=o(h_i)$ by integrating $p_j\le4\xi_s$ against the same growth kernel.

For $W_i$ the entire contribution from $j$ costs at most $C h_i\eta/(1-\mu_0)$ since $\xi_S\le2\eta$ and its kernel grows only as $e^{\mu_0\rho(S-s)}$.

As $\rho Q_{ij}=h_i$, what remains is
$$
 z_i(S)=h_i c\int_0^S e^{\rho\lambda u}
       \mathcal M(\Theta+f_j(S-u))\,du+o(h_i),
 \qquad W_i(S)\le C h_i\eta+o(h_i).                               \tag{20}
$$
We estimate the error in replacing the moment by $m e^{-\lambda u}z_j(S)$. With $u=S-s$, the inhomogeneous terms in (6) for $j$ are bounded by
$$
 C\eta^2 e^{-2u}+C_\rho k_{j-1}e^{-u}+C h_j(1+S)^4
$$
by (15)–(16). Integrating the $z_j$ equation backwards from the exit with kernel $e^{-(u-v)}$ for $0\le v\le u$ gives
$$
 |z_j(S-u)-e^{-\lambda u}z_j(S)|
 \le C\eta^2e^{-u}+C_\rho k_{j-1}u e^{-u}+C h_j(1+S)^4.
$$
For $W_j$ integrate forwards with kernel $e^{\mu_0(v-u)}$ for $u\le v\le S$, including the propagated entry. This gives
$$
 W_j(S-u)\le C\eta^2e^{-2u}+C_\rho k_{j-1} e^{-u}
           +C_\rho h_j(1+S)^5e^{\mu_0(S-u)} .
$$
After integration against $e^{\rho u}$, the cost in the moment integral is at most $C\eta^2/(1-\rho)+o(1)$. In particular the polynomial terms cost $O_\rho(h_j(1+S)^6e^{\max(\rho,\mu_0)S})=o(1)$ by (14). Extending the principal exponential integral to infinity costs $O_\rho(e^{-(1-\rho)S})=o(1)$ by the lower bound in (14). Hence
$$
 |z_i(S)-h_i\gamma z_j(S)|\le C h_i\eta^2/(1-\rho)+o(h_i).
$$
The main relative error after division by $h_i H_*$ is at most $C\eta|\lambda|/|cm|$. The relative bound for $W_i$ is at most $C\eta/H_*+o(1)$. These conditions are compatible with (17), taking $\eta$ small first, $\rho$ close to one second and $L$ large last before (9). This proves (18). Since $|z_j(S)|=\eta$, it gives the current-label conditions of (13) for the next stage. This completes the induction, with all constants independent of the number of labels.

## 9. Limit, Hamiltonian and distinctness

Write $X^{(N)}$ for the full transported scalar, continued for all time after the last stage. Its $L^1,L^\infty$ bounds are uniform by area preservation. Its initial values converge uniformly and in $L^1$ to $a$. The negative part tends to zero uniformly because only the seed can be negative and its sup norm tends to zero. The uniformly bounded velocity estimate used for (10), now in physical coordinates for the whole scalar, yields a common support ball of radius $2+Ct$.

Every smooth compact test pairing is uniformly Lipschitz in time by the flux bound. By diagonal Arzelà–Ascoli and the uniform $L^2$ bound we obtain convergence uniformly on compact time intervals in each fixed weak $L^2$ pairing, with limit $\theta\in C_w([0,\infty);L^2)$ and $\theta(0)=a$. At each time the support, nonnegativity and bounds pass by weak closure. This representative has measurable spacetime realizations, for instance by strong measurability into separable $L^2$ and the uniform bounds. Its slices are weak-star measurable in $L^\infty$ by density of bounded compact tests in $L^1$. For each finite $p$ they are strongly measurable in $L^p$. For example, on the common support ball take spatial averages over successive dyadic partitions of a containing square. These finite-dimensional maps are continuous in time by weak $L^2$ continuity. The averages converge in $L^p$ at every time by density and contractivity, including for $p=1$.

On each bounded time interval restrict inputs and outputs of $V$ to a ball containing the supports. This operator is compact on $L^2$ by the truncation argument of §3. The regularized operators converge in operator norm on that ball by local $L^1$ convergence of the convolved velocity kernel and Young's inequality. Thus at each time the velocities converge strongly in local $L^2$ and the fluxes converge in test pairings. Dominated convergence in time gives exactly
$$
 \int_0^T\!\int\theta(\partial_t\varphi+V\theta\cdot\nabla\varphi)
       =-\int a\,\varphi(0)
$$
for smooth tests compactly supported up to the initial time and vanishing near $T$. The flux is locally integrable.

For the required homogeneous norm, Fourier splitting at radius one gives for every time
$$
 \|\Lambda^{(\alpha-2)/2}\theta\|_2^2
 \le C\|\theta\|_1^2\int_0^1 r^{\alpha-1}dr+C\|\theta\|_2^2
 = C\|\theta\|_1^2/\alpha+C\|\theta\|_2^2.                         \tag{21}
$$
The norm is uniformly finite. The range $1\le p\le\infty$ follows for the scalar by interpolation of the two uniform endpoint bounds. On compact time intervals this representative is also continuous in the Hamiltonian norm. Indeed the stream kernel on the common ball is compact on $L^2$ by the same argument, so the quadratic form of differences goes to zero under weak convergence there. For the approximations the quadratic form with stream kernel $K*\chi_{\varepsilon_N}$ is constant. Differentiation and integration by parts give zero because the velocity is the perpendicular gradient of that stream. These stream operators converge in norm on each common ball to the compact operator with kernel $K$. The quadratic forms thus pass at every fixed time, proving conservation after multiplication by $b_\alpha/2$.

At the exit of each fixed stage $j$ evaluate the bounded $L^2$ functional
$$
 \mathcal P_j f=P\big(\mathbf{1}_{\mathcal A}(y) f(r_j y)/A_j\big).
$$
All larger labels are constant on that annulus by their inner plateaux. The inner group has disjoint support by (10), and the profile is radial. Hence $|\mathcal P_j X^{(N)}(t_j^{(N)})|=\eta$ for every $N\ge j$. Extract a further diagonal subsequence for which all these times converge to $t_j^*$. By (14), increasing $L$ first if needed,
$$
 c_1 L\sum_{l=j}^N (l+J_0)^{-2}\le t_j^{(N)}
 \le C_1 L\sum_{l=j}^N(l+J_0)^{-2}.
$$
Indeed $t_j^{(N)}=\sigma^{-1}\sum_{l=j}^N\rho^l S_l$ and $S_l$ lies between fixed positive multiples of $K_l$. Consequently $t_j^*\asymp L/(j+J_0)$ decreases strictly to zero, since each fixed stage also has a positive lower duration. Uniform convergence of the fixed pairings and weak continuity give $|\mathcal P_j\theta(t_j^*)|=\eta$. Each functional is fixed before taking $N\to\infty$. In particular the argument does not require a uniform operator norm as $j\to\infty$.

To see (1), during stage $j$ the current label changes from its radial profile by at most $C A_j$ in sup norm by (15). The labels of index greater than $j$, together with the corresponding initial tail of $a$, cost at most $C A_{j+1}$ by transport. For $i<j$ use (15) and
$$
 A_i D_{ij}/A_j=\rho^{j-i}(r_j/r_i)^{6-\nu}.
$$
Thus $\|X^{(N)}(t)-a\|_\infty\le C_\rho A_j$ throughout that stage. For any fixed $t$ strictly between $t_{j+1}^*$ and $t_j^*$ the estimate passes by weak closure, and extends to both endpoints by weak continuity. Since $t\ge c_1' L/(j+1+J_0)$, we have $j\ge c_2/t$ for sufficiently small $t$. Also $A_j=q^j\exp(-\alpha\sum_{l<j}K_l)\le\exp(-\exp(c_3 j))$ for large $j$, by (7). Reducing the positive constant in the outer estimate gives (1). The bounded support then gives strong attainment in every finite $L^p$ as well.

Finally rotate the moving solution through angles in $[0,\pi/2)$. This preserves the equation and the radial datum and multiplies each nonzero fourth-mode pairing by distinct phases. The stationary solution has zero such pairings. For any initial interval some $t_j^*$ is interior, and weak continuity preserves each pairwise distinction on an open interval around that time. Reflection and the positive constant time change of §1 preserve these conclusions, with a change of $\kappa$ in (1). This proves the theorem. $\square$

## Appendix. A separate arithmetic check

[The second script](crosscheck.py) checks (2) without using the diagonal series truncation in §2. Here is the identity behind it. For $0<x<1/2$ expand one binomial factor in the beta integral to obtain
$$
 I_n(1)=\frac1{\Gamma(x)\Gamma(1-x)}
 \int_0^1 t^{n+x-1}(1-t)^{-2x}\,dt
 =\frac{\Gamma(n+x)\Gamma(1-2x)}
        {\Gamma(x)\Gamma(n+1-x)\Gamma(1-x)}.
$$
Indeed expanding $(1-t)^{-x}$ against $t^{n+x-1}(1-t)^{-x}$ gives terms $c_l c_{l+n}$. Subtract consecutive coefficients and use $\Gamma(z+1)=z\Gamma(z)$. Euler's product for the gamma function gives
$$
 \frac{D_n}{x}=
 \frac{1-x}{2-x}
 \prod_{i=2}^{\infty}\left(1+\frac{x^2}{i(i-2x)}\right)
 \sum_{j=1}^{n-1}\prod_{i=1}^{j-1}\frac{i+x}{i+2-x}.
$$
In detail, the first difference divided by $x$ is $\Gamma(2-2x)/((1-x)(2-x)\Gamma(1-x)^2)$. The first gamma-product factor at index one combines with $1-2x$ to give $(1-x)^2$. The ratio of consecutive differences is $(j+x)/(j+2-x)$. The resulting product representation is continuous at both test endpoints. Beyond $i=M$ the sum of the positive increments is at most $x^2/M$ by comparison with $x^2/(i(i-1))$. The omitted product lies between one and $(1-x^2/M)^{-1}$.

The script uses $M=40$, 48 equal intervals in $[0,1/2]$ and exact rational arithmetic. Evaluate the decreasing prefactor and the increasing remaining factors at opposite endpoints. Enclose $b^x$ at each endpoint by integer comparison of 96th powers on a grid of step $10^{-9}$. In the radial series start at $b^n d_n$ and multiply by $b^2(l+x)(l+n+x)/((l+1)(l+n+1))$ from term $l$ to term $l+1$. Bound the tail from term 24 by that term divided by $1-b^2$. The same three normalized margins as in §2 have lower bounds $0.048789$, $0.058521$ and $0.115617$ by this calculation.
