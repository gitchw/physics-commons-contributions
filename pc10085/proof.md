# An explicit interval above two for every deterministic bulk center

## 1. Statement and scope

Use the hard disk, background density one and Gibbs factor of [PC-10085](https://openrsi.foundation/openrsi-physics/commons/p/PC-010085/). Write $B_r$ for the open disk centered at zero. Boundaries have zero probability for the finite systems. Write $\tau_x$ for translation by $-x$.

**Theorem.** Fix $0<\beta\le 2+10^{-8}$. There is a unique stationary intensity-one minimizer $P_\beta$ of the planar specific free energy $\mathcal F_\beta$ defined below. For every deterministic sequence $x_N$ with

$$
\liminf_{N\to\infty}N^{-1/2}\operatorname{dist}(x_N,\partial B_{\sqrt{N/\pi}})>0,
\qquad x_N\in B_{\sqrt{N/\pi}},
$$

the law of $\tau_{x_N}X_N$ converges weakly for the vague topology to $P_\beta$ along the full sequence. For $\beta\le2$ this is $\mathrm{Gin}_\beta$ of Boursier and Leblé. Section 6 also gives a quantitative inequality for the unaveraged Laplace functional of any stationary competitor.

This is a partial result. There is no assertion here at larger inverse temperatures or about the optimal endpoint. In particular the explicit number does not compare the size of our interval with the unspecified interval of Damböck. See [the priority and source notes](README.md). We follow his shifted-weight collision approach and the concentration strategy of Boursier and Leblé. Our quantitative ingredients are a one-body transport operator on an antisymmetric two-particle space, a magnetic estimate on the original tilted density and a continuous average over annuli. We do not assume the qualitative collision estimate, the earlier Commons variational implications, or decay condition (G3).

The proof uses an auxiliary soft gas for the estimate on free energy. The last section transfers it to the prescribed hard disk, including off-center limits. The separation is important because hard-wall boundary conditions are absent in the magnetic calculation.

## 2. A finite-dimensional estimate

In this section through Section 5 use complex coordinates $z_j$ with bulk density $1/\pi$. Put $a=\beta/2$, $\gamma=\beta-2$, $d_j=\partial_{\bar z_j}=(\partial_{x_j}+i\partial_{y_j})/2$ and $V=\prod_{j<k}(z_j-z_k)$. Let $T$ be smooth, bounded for each $N$, real, symmetric and invariant under simultaneous rotations, with

$$
\max_j\|\nabla_j T\|_\infty\le \tau,\qquad
\sup_Z\|\nabla^2 T(Z)\|_{\rm op}\le \tau,\qquad
\tau=\min(10^{-3},a/2).
$$

The Hessian here is real. The probability under consideration is proportional to

$$
|V|^\beta \exp\left(-a\sum_j|z_j|^2+T\right)dZ .
$$

For smooth bounded real symmetric rotation-invariant $S$ with bounded derivatives we will prove

$$
\operatorname{Var}_T(S)\le C_\beta\,\mathbb E_T\sum_j|\nabla_j S|^2,\qquad
C_\beta=1/(4c_\beta),\qquad
c_\beta=\begin{cases}a/2&\beta<2,\\1/4&2\le\beta\le 2+10^{-8}.\end{cases}
\tag{1}
$$

In particular the same constant works under a family of extensive tilts meeting the derivative bounds. The proof is uniform in $N$.

Choose a smooth nonnegative radial probability density $\psi$ supported in the unit disk with $\pi\|\psi\|_\infty\le1.1$. One may smooth the uniform law on the disk of radius $0.96$ with a smooth radial probability supported in radius $0.03$. Write $\psi_\epsilon(z)=\epsilon^{-2}\psi(z/\epsilon)$, $l=\log|\cdot|*\psi_\epsilon$, $0<\epsilon<10^{-4}$. Then $\Delta l=2\pi\psi_\epsilon$, $0\le rl'(r)\le1$, and $l(r)=\log r$ above $\epsilon$, by radial integration. Set

$$
\Phi=a\sum_j|z_j|^2-\gamma\sum_{j<k}l(z_j-z_k)-T,\qquad
d\mu=e^{-\Phi}dZ,\qquad Q_{jk}=(\gamma/4)\Delta l(z_j-z_k).
$$

The regularized physical measure is proportional to $|V|^2d\mu$. For an alternating $(0,1)$-form $u$, permutations act on both positions and indices with the sign character. Thus $u_i$ is antisymmetric in all indices other than $i$. Denote the scalar $\bar\partial$ by $d$, the next $\bar\partial$ by $d^{(1)}$ with components $d_i u_j-d_j u_i$ for $i<j$, and take adjoints and norms in $\mu$. Expanding both squares and using $[d_i,d_j^*]=\partial_{\bar z_i}\partial_{z_j}\Phi$ gives, on smooth compactly supported forms,

$$
\|d^*u\|^2+\|d^{(1)}u\|^2
\ge \sum_{i,j}\|d_j u_i\|^2+(a-\tau)\|u\|^2
-\int\sum_{i<j}Q_{ij}|u_i-u_j|^2\,d\mu .
\tag{2}
$$

Indeed $d_j^*=-\partial_{z_j}+\partial_{z_j}\Phi$ and the Levi matrix of $T$ has norm at most $\tau$ by realification. When $\gamma\le0$ the last term is nonnegative. For $\gamma\ge0$ use $|u_i-u_j|^2\le2(|u_i|^2+|u_j|^2)$.

Fix an index $i$ called the mark. For a smooth compactly supported scalar $F$ alternating in the other indices, set $\Psi=e^{-\Phi/2}F$ and $M=\int|\Psi|^2dZ$. In the rest of the collision estimate all unqualified integrals are in $dZ$. Write $p\sim q$ if exactly one of $p,q$ is $i$. Define

$$
E_p=4\int |d_p F|^2\,d\mu-4\sum_{q\sim p}\int Q_{pq}|\Psi|^2 .
$$

The factor four is useful for real polar coordinates. Each edge contributes at **both** ends. For $F=u_i$, summing the $E_p$ and dividing by four gives $\sum_p\|d_p u_i\|^2-2\sum_{j\ne i}\int Q_{ij}|u_i|^2d\mu$, precisely the component bound needed in (2). We prove for $0\le\gamma\le10^{-8}$ that

$$
\sum_p E_p\ge -2.95 M . \tag{3}
$$

This suffices in (2) since $a-\tau-2.95/4>1/4$. The scalar estimates below are for each mark separately. Empty sums vanish and missing nearest distances are infinite.

## 3. Isolated pairs and the magnetic energy

Let $r_j=|z_j-z_i|$ for $j\ne i$, with two smallest values $r_{(1)},r_{(2)}$. Put $b=5\epsilon$, $n_b=\#\{j\ne i:r_j\le b\}$ and define the two costs

$$
H=\int_{\{r_{(2)}\le1,\ r_{(1)}\ge r_{(2)}/5\}}
       r_{(2)}^{-2}|\Psi|^2,\qquad
B=b^{-2}\int n_b{\bf1}_{n_b\ge2}|\Psi|^2 .
$$

Coincidences and ties can be discarded as Lebesgue null sets. These integrals are finite at fixed $N,\epsilon$ by local integrability in the four relative coordinates of two neighbors.

When moving $p$ with its partner $q$ frozen set

$$
d_{pq}=\min\left(1,\min_{k\notin\{p,q\}}|z_k-z_q|\right).
$$

In a one-coordinate calculation abbreviate this radius by $d_0$. Use an isolated disk $r=|z_p-z_q|<d_0/2$ if $d_0>4\epsilon$ for $p=i$, or if $d_0>b$ for $p\ne i$. For the moving mark these disks have disjoint interiors. In each, all interactions with the remaining frozen points are harmonic. The regularized curvature of the pair is supported in the inner quarter, so $Q_{pq}=0$ for $r\ge d_0/4$. A nonisolated edge with $Q_{pq}\ne0$ has at least two unmarked particles within $b$ of the mark. For the moving mark this uses $4\epsilon+\epsilon=b$. Thus for either choice of moving end the unremoved $4Q$ costs at most $55\gamma B$ after summing that end, since $4Q\le 2.2\gamma/\epsilon^2$.

### 3.1. Direct one-coordinate lower bound

For each isolated disk the part of $E_p$ there is bounded below by

$$
-3\gamma\int_{r<d_0/2}|\Psi|^2
-\frac{24\gamma}{d_0^2}\int_{d_0/4<r<d_0/2}|\Psi|^2 . \tag{4}
$$

To see this, absorb the harmonic part of the log weight, including the linear terms of the quadratic and of $T$, into the squared modulus of a holomorphic nonvanishing multiplier. This is possible on the disk by harmonic conjugation and preserves the $\bar\partial$ derivative after multiplication of $F$. In the new variable $f$ the weight is $W e^v$, where

$$
W=e^{\gamma l(r)-A r^2},\qquad A=a+\tau/2,\qquad 0\le v\le \tau r^2 .
$$

Indeed the remainder of $T$ about the center has magnitude at most $\tau r^2/2$. Keep the lower weight $W$ in the derivative term. The added loss from $4Q(e^v-1)W$ is at most $0.003\gamma W$ on its support. Expand $f$ into angular Fourier modes with radial coefficient $u(r)$ and integer index $n$. After dropping the common $2\pi$, the derivative integral is $\int|u'-nu/r|^2 rW\,dr$.

Take $\chi=1$ up to $d_0/4$, zero from $d_0/2$, linear in $r^2$ between. For $n=0$, completing the square with $u'+\gamma\chi l' u$ shows that the derivative minus $\gamma\Delta l$ times the mass is at least the integral against $|u|^2 rW\,dr$ of

$$
\gamma\chi' l' -2A\gamma r\chi l'
     +\gamma^2\chi(1-\chi)(l')^2 .
$$

There is no endpoint term since $rl'\to0$ at zero. Use $|\chi'|/r\le 32/(3d_0^2)$ on the annulus. For $n\ne0$ use the same cutoff. In the energy with weight $\chi$ the integrated cross term gives

$$
\int\chi |u'-nu/r|^2rW\,dr
=\int\left[\chi|u'|^2+
  \left(\chi(n^2+n rW'/W)+n r\chi'\right)|u|^2/r^2\right]rW\,dr .
$$

There is no boundary term since $u(0)=0$. The coefficient $n^2+n rW'/W$ is nonnegative throughout since $|rW'/W|<0.51$ and is at least $0.999 n^2$ on $r\le\epsilon$. There $\Delta l\le 2.2/r^2$. Thus the potential integral is bounded by $\gamma(2.2/0.999)n^{-2}$ times the sum of the full derivative integral and $32|n|/(3d_0^2)$ times the annular mass. The first term is absorbed and the annulus coefficient is below $24\gamma/d_0^2$. Summing modes gives (4).

### 3.2. Keeping kinetic energy in the unmarked coordinates

Let $J$ be positive quarter-turn, $D_j=\nabla_j-\mathrm i J\nabla_j\Phi/2$ and $w_j=w(r_j)$ with $w(r)=\operatorname{sech}((r-1)_+)$. Put $d_j'=d_{ji}$ and

$$
\Omega_j=\{d_j'\le b\}\cup\{r_j\ge d_j'/5\},\qquad
K=\sum_{j\ne i}\int_{\Omega_j}|D_j(w_j\Psi)|^2,\qquad
L=\sum_{j\ne i}\int w_j^2|\Psi|^2.
$$

The scalar $\mathrm i$ in the magnetic derivative denotes the imaginary unit. We will also use a second bound for the sum of the unmarked $E_j$. It keeps $0.9K$ at a cost $3.01L$ and the same upper allowances for the pair losses as specified below.

The magnetic estimate acts on the original weight including $T$. For a fixed unmarked $j$, split the derivative square by the multipliers $w_j$ and $\tanh((r_j-1)_+)$. Their squared sum is one, and the sum of their squared gradients is at most $w_j^2$. The product rule thus permits keeping just $4\int |d_j(w_j F)|^2\,d\mu$ at cost $\int w_j^2|\Psi|^2$. Lipschitz cutoffs are valid by approximation. Direct expansion and integration by parts give

$$
4\int |d_j(w_j F)|^2\,d\mu
=\int |D_j(w_j\Psi)|^2-\tfrac12\int(\Delta_j\Phi)w_j^2|\Psi|^2 .
$$

Since $\Delta_j\Phi=4a-4\sum_{k\ne j}Q_{jk}-\Delta_j T$, the remaining negative potential for the marked pair is only $2Q_{ji}$, and the total mass cost so far is at most $(1+2a+\tau)L\le3.01L$. All other pair terms have favorable sign. For $d_j'\le b$ keep all the kinetic energy and use the cluster allowance above.

Inside an isolated disk $w_j=1$. Write $U=\Psi$, $d_0=d_j'$, and complete the radial covariant derivative square with the added real coefficient $v_r=(\gamma/2)\chi l'$. Its radial divergence is $2Q_{ji}+(\gamma/2)\chi'l'$. Thus the radial square minus $2Q_{ji}$ times the mass integrates to the modified square plus the integral of $((\gamma/2)\chi'l'-v_r^2)|U|^2$. The magnetic radial term is imaginary and does not affect this integration by parts.

On each circle the tangential energy is at least $\operatorname{dist}(\lambda,\mathbb Z)^2/r^2$ times the mass there. Indeed an angular gauge removes the mean-zero part of the tangential connection, leaving the Fourier multiplier $n-\lambda$, with $\lambda$ the circulation of $J\nabla_j\Phi/2$ divided by $2\pi$. In fact the circulation divided by $2\pi$ equals $(4\pi)^{-1}\int_{B_r(z_i)}\Delta_j\Phi$. By the disk divergence theorem,

$$
\lambda=ar^2-(\gamma/2)r l'(r)+e(r),\qquad |e(r)|\le \tau r^2/2 .
$$

The other logarithms are harmonic there. Since $|\lambda|<1/2$, this supplies at least $(\gamma l'/2)^2-1.01\gamma$ per unit mass by expansion. Use this on $r<d_0/5$ to cancel $v_r^2$. On $r\ge d_0/5$ keep the angular energy and use $|x+y|^2\ge0.9|x|^2-9|y|^2$ on the modified radial square. The cost there in addition to the cutoff derivative is at most $10v_r^2\le62.5\gamma^2/d_0^2$. Hence the mass loss on the disk is at most $3\gamma$ per unit mass and the extra loss on $d_0/5\le r\le d_0/2$ is bounded by $24\gamma/d_0^2$. Outside the isolated disk one keeps the full kinetic energy since the marked potential vanishes there. This proves the second bound with $0.9K$ retained.

### 3.3. Combining the two bounds

On each of the indicated annuli the relevant unmarked particle is nearest to the mark up to ties. For the moving mark, $r_{(1)}\ge d_0/4$, $r_{(2)}\ge d_0/2$ and $r_{(2)}\le d_0+r_{(1)}\le 3d_0/2$ if $d_0<1$. For a moving unmarked particle, $d_0=\min(1,r_{(2)})$ and $r_{(1)}\ge d_0/5$. Thus when $r_{(2)}\le1$ all annuli charge $H$, with factors at most $9/4$ and $1$ respectively. For $r_{(2)}>1$ the same factors multiply $M$. There is no multiplicity in the disk mass term at either end, since an unmarked particle in its disk is uniquely nearest. Keep (4) on the mark and mix the unmarked bounds with weight $\alpha=1/3500$ on the second. This gives

$$
\sum_p E_p\ge
\alpha(0.9K-3.01L)-\gamma(84M+78H+110B). \tag{5}
$$

## 4. Exchange and occupation estimates

We need the following explicit bounds.

$$
B\le14 K,\qquad H\le111 K+4M,\qquad L\le3400 M+0.17 K .\tag{6}
$$

### 4.1. A two-particle bound from a transport operator

Let $S$ be a disk of radius $s$, a square of side $s$, or a circular annulus $s/4<r<s$, with $s\le1$. Its location may depend on the frozen mark. Freeze all but two unmarked particles $j,k$. For any smooth function $U$ antisymmetric in these two positions we claim

$$
2\int_{S^2}|U|^2\le C_S s^2\int_{S^2} (|D_j U|^2+|D_k U|^2),
\qquad C_S=14,\ 7,\ 38
\tag{7}
$$

respectively, with Lebesgue integrals over the two positions. The bound for $U$ requires no boundary condition. In particular the connection includes the tilt.

Use normalized uniform measure $\nu$ on $S$ for the proof. Connect $x$ to $y$ in $S$ by a path $c_{xy}(t)$ in unit time. Use the straight segment on the convex regions. On the annulus interpolate radius linearly and angle along the shortest angular arc, both at constant rate. The reverse path retraces the forward one almost surely. Squared speeds are bounded by $A s^2$ with $A=4,2,11$, respectively, since the angular change is at most $\pi$.

Let $A_0$ be the common one-body part of the connection $J\nabla_j\Phi/2$ in either moving coordinate. It includes confinement and all interactions with the frozen particles. Omit the interaction between the two moving coordinates and omit the tilt. Define

$$
b(x,y)=\exp\left(-\mathrm i\int_{c_{xy}} A_0\cdot dz\right),
\qquad (\mathcal T g)(x)=\int_S b(x,y)g(y)\,d\nu(y).
$$

Reversal makes $\mathcal T$ self-adjoint, and its Hilbert–Schmidt norm is one because $|b|=1$. For independent $x,y,p$ with law $\nu$, expanding a square gives

$$
\mathbb E |U(x,p)-b(x,y)U(y,p)|^2
=2\|U\|_2^2-2\langle U,(\mathcal T\otimes I)U\rangle
\ge (2-\sqrt 2)\|U\|_2^2 .
$$

All norms in this step use the appropriate product of $\nu$. Indeed the two coordinates give the same quadratic form by antisymmetry. In an orthonormal eigenbasis including the kernel, the sum of the two operators on the antisymmetric subspace has eigenvalues $\lambda_h+\lambda_l$, $h\ne l$, at most $\sqrt2$ by $\sum_h\lambda_h^2=1$. This bound is uniform even for large fields generated by the frozen particles.

Restore the actual connection along the path with stationary partner $p$. The tilt changes its phase by at most $\tau\sqrt{11}s/2$. The mutual term changes it by at most $\gamma/2$ times the total variation of the angle about $p$, since $rl'(r)\le1$. Almost surely the path misses $p$. For a straight path this variation is at most $\pi$. For the polar path it is at most $4\pi$. In fact with $r=r_0+ut$ and angle $\theta_0+vt$, $|v|\le\pi$, the tangent angle is $\theta_0+vt+\arg(u+\mathrm i vr)$. When $v\ne0$ it is monotone with total change at most $2\pi$ since the derivative is $v+u^2v/(u^2+v^2r^2)$. Projection on the normal of almost every line through $p$ thus has at most two interior critical points and at most three zeros after subtracting the projected value at $p$. Integrating the number of intersections over line directions modulo $\pi$ bounds the angular variation by $3\pi$ (split the angle into monotone pieces). Radial straight paths also obey the stated bound.

Consequently the total phase error is at most $\tau\sqrt{11}/2+2\pi\gamma<0.002$. The $L^2$ norm of the endpoint difference with the actual transport is at least $(0.765-0.002)\|U\|_2$ by the triangle inequality, since $\sqrt{2-\sqrt2}>0.765$. Here the endpoint error is bounded pointwise by $0.002|U(y,p)|$, so no independence from the phase error is needed.

At time $t$ the moving point is independent of $p$. Its density relative to uniform is bounded by $\max(t,1-t)^{-2}$, whose integral on $[0,1]$ is two. On a convex region condition on the endpoint with smaller coefficient and use the planar Jacobian. On the annulus the interpolated angle is uniform, independent of the radii, by common rotation symmetry. Conditioning on the radius with smaller coefficient, the density in radius is at most the target radial density times $\max(t,1-t)^{-2}$ because the original density is proportional to radius and the interpolated radius is at least the larger coefficient times its own endpoint radius.

The derivative of the transported function is the transported covariant derivative along the path. Cauchy–Schwarz in time and the density bound give

$$
0.763^2 \|U\|_2^2
\le A s^2\int_0^1\mathbb E |D_j U(c_{xy}(t),p)|^2\,dt
\le 2A s^2\|D_j U\|_2^2 .
$$

The same holds for $k$. Adding and converting to Lebesgue measure proves (7) since $2A/0.763^2<C_S$ in all three cases. This also applies to the $C^1$ weighted functions below. The two-body perturbation is used only after the spectral estimate, since its phase can depend on $p$.

Write $n_S$ for the unmarked count. Condition the Lebesgue integration on the precise subset of indices in $S$. For $m=n_S\ge2$ sum (7) over the pairs in the subset and divide by $m-1$. With $U=\Psi$ this gives

$$
\int n_S{\bf1}_{n_S\ge2}|\Psi|^2
\le C_S s^2\sum_{j\ne i}\int_{\{z_j\in S,\ n_S\ge2\}} |D_j\Psi|^2 .\tag{8}
$$

For weighted counts use $U=w_j w_k\Psi$ in each pair inequality. Divide by $(\inf_S w)^2$, where $w$ is centered on the mark. The left side for that pair then dominates $(w_j^2+w_k^2)|\Psi|^2$, and on the right the derivative acts on $w_j\Psi$ or $w_k\Psi$ with additional factor at most $(\sup_S w/\inf_S w)^2$ after squaring and division. The same pair summation therefore works for the sum of $w_j^2$ in place of the count.

### 4.2. Applying the exchange

Use (8) on the disk of radius $b$. On multiple occupancy every contributing coordinate has $d_j'\le b$ and $w_j=1$, giving $B\le14K$.

For $H$ charge the part with $r_{(2)}>1/2$ to $4M$. On $r_{(2)}\le1/2$ first restrict to $r_{(1)}\ge r_{(2)}/2$, calling this part $H_1$. For each $s$ between $r_{(2)}$ and $2r_{(2)}$ both nearest points belong to the annulus $S_s=[s/4,s]$ in radius. Multiply (8) by $s^{-3}$ and integrate from zero to one. The left side dominates $(3/4)H_1$ since $2\int_r^{2r}s^{-3}ds=3/(4r^2)$. Every contributing particle on the right belongs to $\Omega_j$ because some other unmarked radius is at most four times its own. Here $w=1$. For each radius the integral of $ds/s$ over the contributing scales is at most $\log 4$. This yields $H_1\le(4/3)\cdot38\log(4)K$.

For the rest with $r_{(2)}\le1/2$, freeze all except the unique nearest particle $j$, put $d_0=r_{(2)}\le1/2$ fixed by those others, and integrate its radius $r$ from $d_0/5$ to $d_0/2$. For $d_0/2<t<d_0$ on the same ray, using $\left|\partial_r|\Psi|\right|\le |D_j\Psi|$ yields

$$
|\Psi(r)|^2\le2|\Psi(t)|^2+
2\log 5\int_{d_0/5}^{d_0}|D_j\Psi(u)|^2 u\,du.
$$

Average $t$ with density proportional to $t$, then integrate in $r\,dr/d_0^2$. The mass coefficient on the comparison annulus is $2(1/4-1/25)/(1-1/4)=0.56$, and the derivative coefficient is $(1/4-1/25)\log 5<0.34$. Throughout this comparison $j$ stays nearest, $w=1$ and $\Omega_j$ holds. Summing gives $H\le4M+1.56 H_1+0.34 K\le4M+111K$.

Finally tile by squares of side $s=9/100$ and use all squares meeting $r\ge2s$. Within any such square the radii have ratio at most $1+\sqrt2/(2-\sqrt2)<5$. On multiple occupancy the derivative terms therefore lie in $\Omega_j$. The squared weight ratio is at most $\exp(2\sqrt2s)<1.30$. The total weight of singly occupied squares is bounded by $1.30s^{-2}\int_{\mathbb R^2} w^2$, with the integral equal to $\pi+2\pi(1+\log 2)<14$. Denoting by $L_{\rm out}$ the part of $L$ on radii at least $2s$, the weighted version of (8) gives

$$
L_{\rm out}\le 1.30\left(14s^{-2}M+7s^2 K\right).
$$

Inside radius $h=2s$, charge the nearest particle to $M$. For another particle, on its frozen slice integrate from the smallest other radius to $h$. Compare along rays to $h<t<2h$ as above, now using
$|\Psi(r)|^2\le1.5|\Psi(t)|^2+3\log(2h/r)\int_r^{2h}|D_j\Psi(u)|^2u\,du$.
The particle has another at smaller radius throughout, so the kinetic energy is included in $K$. The comparison costs at most $0.5 L_{\rm out}$ by the ratio of areas, plus $3h^2((\log2)/2+1/4)K<0.059K$. Summing proves (6).

By (5) and (6) the coefficient left on $K$ is at least

$$
(0.9-3.01\cdot0.17)/3500
-10^{-8}(78\cdot111+110\cdot14)=3137/350000000>0 .
$$

The loss on $M$ is bounded by $3.01\cdot3400/3500+(84+4\cdot78)\cdot10^{-8}<2.95$. This proves (3).

## 5. From forms to variance

At fixed $N,\epsilon$ the smooth compactly supported estimate (2) with lower bound $c_\beta\|u\|^2$ extends to alternating forms in the joint domains of $d^*$ and $d^{(1)}$. Use the maximal distributional differentials. The sign projection commutes with the complex by permutation invariance of the weight. Thus the adjoint on that subcomplex is the restriction of the full adjoint, as one can first project each scalar test onto the sign character. First multiply by smooth radial cutoffs tending to one with gradient tending uniformly to zero. The commutators are bounded by the gradient times the form. On compact sets convolution approximates in the graph norms since the principal terms have constant coefficients and the weight and its derivatives are smooth there. Use radial mollifiers or average over permutations with sign. The same density argument on scalars identifies the distributional adjoint.

In the alternating complex, let $A$ be the closed scalar differential and let $\Pi$ project onto its kernel. For $u$ in $\operatorname{Dom}(A^*)$ project onto $\overline{\operatorname{ran} A}$. The projection $u_0$ still has $A^*u_0=A^*u$ since the discarded part is in $\ker A^*$. It is closed under $d^{(1)}$ because $d^{(1)}A=0$. Thus $\|u_0\|\le c_\beta^{-1/2}\|A^*u\|$. Pair $Af$ with $u_0$ and use density of $\operatorname{ran} A^*$ in $(\ker A)^\perp$ in the estimate $|\langle f,A^*u\rangle|=|\langle Af,u_0\rangle|\le c_\beta^{-1/2}\|Af\|\,\|A^*u\|$ to obtain

$$
\|(1-\Pi)f\|^2\le c_\beta^{-1}\|Af\|^2 .
$$

Take $f=V(S-\mathbb E S)$ with expectation in the regularized physical law. It is in the scalar domain by Gaussian tails. Its holomorphic projection is zero. Indeed distributional holomorphy gives an entire function, and the rotational character forces its degree to equal $\deg V$. Alternation forces divisibility by every $z_j-z_k$ and hence by $V$. Centering excludes the remaining multiple of $V$. Since $V$ is holomorphic, this proves (1) at fixed $\epsilon$ by $|d_j S|^2=|\nabla_j S|^2/4$ for real $S$.

Remove $\epsilon$ at fixed $N,T$. For $\gamma\ge0$ the pair factor is bounded by $r^2(r+1)^\gamma$, and for $\gamma<0$ by $r^\beta$ since $l(r)\ge\log r$. Dominated convergence with the Gaussian proves (1).

## 6. Tagged tests and quantitative uniqueness

We now work with the unit-intensity free energy in the notation of Leblé–Serfaty [LS] and Boursier–Leblé [BL] as listed in the [references](README.md),

$$
\mathcal F_\beta(P)=\tfrac\beta2\widetilde{\mathbb W}(P,1)
+\operatorname{ent}[P\mid\Pi^1],\qquad m_\beta=\min_P\mathcal F_\beta(P),
$$

on stationary point processes of intensity one. Here $\Pi^1$ is unit Poisson, the entropy is specific and the first term uses the electric energy of [LS, §§2.7–2.8]. We use [LS, Theorem 1] for the soft and hard disks. In macroscopic variables $y_j=z_j/\sqrt{\pi N}$ the potential is $\pi|y|^2$ on the plane for the soft gas, and the same on the closed disk $\Sigma=\overline{B}_{1/\sqrt\pi}$ with value $+\infty$ outside for the hard gas. The exponent in [LS] has factor $-\beta/2$ on the ordered interaction plus $N\sum_j V_{\rm LS}(y_j)$. In microscopic unit-intensity variables $x_j=\sqrt N y_j$ the hard background indeed gives $\pi|x_j|^2/2$ per particle up to a constant by the disk potential formula.

Both potentials are lower semicontinuous, bounded below, finite on a disk of positive capacity and satisfy growth and tail integrability (H1), (H2), (H5). The equilibrium measure is $dy$ on $\Sigma$ of area one. Its logarithmic potential plus $V_{\rm LS}/2$ is constant there and has derivative $\pi r-1/r>0$ outside in the soft case, with the hard case immediate by restriction. The density on its support is constant and the smooth circular boundary has exponent zero in (H3)–(H4). The hard-wall empirical field specialization is also used in [BL, §7.1].

The tagged field is

$$
\bar L_N=\int_\Sigma \delta_{(y,\tau_{\sqrt N y}\{\sqrt N y_j\}_j)}\,dy.
$$

Its speed-$N$ good rate on stationary fibers $dy\,P^y$ is
$\int_\Sigma\mathcal F_\beta(P^y)\,dy-m_\beta$. This follows from [LS, (1.6), (1.8), §§2.7.4 and 2.8, Lemmas 3.2 and 3.9]. Finite energy forces unit intensity almost everywhere, and both terms are bounded below. Constant families attain the same infimum as all tagged laws. The good rate attains zero, so taking a minimizing fiber justifies the minimum. Rotations preserve the stationary free energy. For instance, the exact simultaneous rotation symmetry of tag and configuration in the soft system implies this by uniqueness of the good rate function applied to constant families.

Let $0\le f\in C_c^\infty(\mathbb R^2)$ be supported in $B_D$, $D>0$, and write $p_f(P)=\mathbb E_P e^{-X(f)}$. Set $U_y$ equal to the rotation taking the positive horizontal direction to $y/|y|$, with any choice at zero. Test the tagged measure against

$$
G_f(y,X)=\exp[-X(f\circ U_y^{-1})].
$$

This bounded function is continuous away from $y=0$ by vague continuity and common compact support. Every relevant tagged law has first marginal $dy$, so integration is continuous there by the bounded almost-everywhere continuity criterion. In the soft ensemble

$$
S=N\bar L_N(G_f)=
\int_{|x|<\sqrt N}\exp\left[-\sum_j f\left(U_x^{-1}(z_j-x)/\sqrt\pi\right)\right]\frac{dx}{\pi}.
\tag{9}
$$

The whole statistic is rotation invariant by changing $x$ along with $Z$. This retains the orientation relative to the tag.

Here are explicit constants for the estimate. Put $A_f=\pi D^2$, $b_f=\|\nabla f\|_\infty/\sqrt\pi$, $h_f=\|\nabla^2 f\|_\infty/\pi$ (operator norm), and

$$
t_f=\frac{\tau}{1+A_f(b_f+3h_f)},\qquad
V_f=C_\beta A_f^2 b_f^2,\qquad
k_f=\min\{t_f,(1+V_f)^{-1}\}.
$$

The measure $dx/\pi$ of centers involving one specified particle is at most $A_f$. Therefore $\|\nabla_j S\|_\infty\le A_f b_f$. For a fixed center write $q_j$ for the summands in the exponent before the minus sign, $q=\sum q_j$, and $\chi_j$ for membership in the support disk. Taylor's inequality and nonnegativity give $|\nabla q_j|^2\le 2h_f q_j$. Thus for real displacements $v_j$,

$$
|\nabla^2 e^{-q}[v,v]|
\le h_f(1+2q)e^{-q}\sum_j\chi_j|v_j|^2
\le 3h_f\sum_j\chi_j|v_j|^2 .
$$

Integration gives the required real Hessian bound for $T=tS$ whenever $|t|\le t_f$. Differentiation under the integral is valid for each fixed $N$. By (1), $\operatorname{Var}_{tS}(S)\le NV_f$, and integrating twice,

$$
\log\mathbb E_0 e^{t(S-\mathbb E_0 S)}\le NV_f t^2/2 . \tag{10}
$$

Take any subsequential limit $p$ of $\mathbb E_0 S/N\in[0,1]$. For **any** stationary unit-intensity $P$ of finite free energy, use the tagged family $P^y=(U_y)_*P$. It is measurable with rate $\mathcal F_\beta(P)-m_\beta$ and gives $G_f$ expectation $p_f(P)$. Apply the LDP lower bound on a neighborhood where the integral differs from $p_f(P)$ by less than $\eta$. Restrict the exponential moment in (10) to that neighborhood, divide its logarithm by $N$, take the subsequence and then $\eta\downarrow0$. This gives

$$
\mathcal F_\beta(P)-m_\beta
\ge t(p_f(P)-p)-V_f t^2/2 .
$$

Choose $t=k_f(p_f(P)-p)$. Every minimizer has $p_f(P)=p$. Smooth nonnegative compactly supported tests determine point process laws by uniform approximation on a common compact set and uniqueness of finite-dimensional Laplace transforms. Hence there is just one minimizer $P_\beta$, and we have the promised stability estimate

$$
\boxed{\quad\mathcal F_\beta(P)-m_\beta
\ \ge\ \tfrac12 k_f\, |p_f(P)-p_f(P_\beta)|^2 .\quad} \tag{11}
$$

The inequality holds trivially for infinite cost. The minimizer is rotation invariant by uniqueness. For $\beta\le2$ its identification follows from [BL, Theorem 2]. The argument above concerns free energy. We still have to rule out a different law at a prescribed location.

## 7. Transfer to deterministic centers in the hard disk

We give the details to isolate the dependencies on earlier work. This step is an alternative verification of the bulk implication in Damböck's notes, using a neutral disk of random size as in the related work of Huang. No temperature restriction is used here except uniqueness of the minimizer at the last step.

### 7.1. Boundary interaction

Take any subsequential bulk limit $P$. Tightness, stationarity, canonical DLR with the fixed smooth dyadic cutoff, bounded two-point density, finite local count moments and bounded second moments of smooth fluctuations at scale $R$ are the inputs from Leblé [L, §1.1, (1.5), Theorems 0–1, Corollary 1.1, Lemmas 4.3 and 4.6, Corollary 4.7]. Tightness is recalled there from Armstrong–Serfaty. For the technical correction to the translation argument see [BL, proof of Proposition 2.4 and Lemma B.5]. Only fixed windows before taking the particle limit are needed. Stationarity and the smooth fluctuation bound on $f(\cdot/R)$ with nonzero integral imply intensity one by division by $R^2$. In particular we use (G1)–(G2) of [BL], without rotation invariance of $P$.

Write $Z=X-dx$, $\Gamma=\delta_0+(\rho_2(0,u)-1)du$ for the reduced covariance, and $\sigma$ for its positive spectral measure normalized by
$\mathbb E|Z(f)|^2=\int|\widehat f|^2d\sigma$, Fourier phase $e^{-ik\cdot x}$. Thus $\Gamma(g)=\int\widehat g\,d\sigma$ on smooth compact tests, by polarization and an approximate identity. This is the stationary covariance representation of [BL, §2], with Fourier constants absorbed into $\sigma$. Here $\rho_2(0,u)$ denotes the almost everywhere displacement density supplied by stationarity, with no pointwise evaluation of a null slice. We record the bounds

$$
\sigma(B_s)\le C\begin{cases}s^4& s\le1,\\s^2&s\ge1,\end{cases}
\qquad \operatorname{Var}_P X(B_R)\le CR\quad(R\ge1).
\tag{12}
$$

Indeed use a fixed smooth compact bump with Fourier modulus bounded below near zero. Rescaling by $R$ gives the small-ball estimate by (G2) since the Fourier amplitude is of order $R^2$. Modulating the fixed bump by an arbitrary frequency gives a uniform mass bound on translates of a fixed small ball by the local count second moment. Covering gives the large-ball bound. For the disk use
$|\widehat{\mathbf1}_{B_R}(k)|\le C R^2(1+R|k|)^{-3/2}$. This follows by the divergence theorem and the circle oscillatory integral bound of order $(R|k|)^{-1/2}$ for $R|k|\ge1$ (remove arcs of length $(R|k|)^{-1/2}$ at the two stationary angles and integrate by parts on the rest). Smooth approximation of the disk is valid in the count second moment since its boundary has zero intensity. Integrating the squared bound uses $\int |k|^{-3}\,d\sigma<\infty$ by dyadic shells. This gives (12).

Fix $R\ge2$ and put $m=\pi R^2$, $n=X(B_R)$. Let

$$
h(x)=\int_{|y|>R}\log\frac{|y|}{|y-x|}\,dZ(y),\qquad
Y=\sum_{x\in X\cap B_R} h(x).
$$

Use the dyadic convention of [L]. The potential is harmonic with $h(0)=0$. Here are details on truncation. On a distant smooth shell of scale $D\ge8R$, the kernel times the cutoff, with up to two $x$ derivatives, has $y$ derivatives through order three bounded by $C_R D^{-1-j}$ at order $j$, for $x$ in $B_R$. By (G2) the corresponding fluctuations have $L^2(P)$ norm at most $C_R/D$. Integrating in $x$ and using $H^2(B_R)\subset L^\infty(B_R)$ proves the same for the norm of the supremum. This gives almost sure uniform convergence of the distant series and, by Cauchy–Schwarz with $n$, convergence after summation in $L^1(P)$. The bounded part is integrable after summation by the two-point bound and local logarithmic integrability. Almost surely there are no exterior points on the circle and the Lebesgue contribution near the disk is regular (the cutoff equals one there for large truncation radius). In particular $h$ is bounded on the disk for almost every exterior.

To compute the mean first pass from the partial sum of the prescribed dyadic partition to $\theta_D(y)=\theta(y/D)$ with a fixed smooth compactly supported $\theta$ equal to one on the unit disk. At matching dyadic scales their difference is supported in a distant annulus, with $y$ derivatives through order three bounded by $C_j D^{-j}$ by [L, §2.1]. Since this difference is independent of $x$, the preceding shell estimate gives an $O_R(D^{-1})$ error in the summed $L^1$ pairing. Now the rescaled cutoff has the derivative bounds to all orders. In the sum over interior points it can be replaced by $\theta_D(y-x)$ with vanishing $L^1$ error as $D\to\infty$. The difference times the kernel is supported in a distant annulus and satisfies the same derivative bounds just used, including the mixed derivatives with at most two in $x$ and three in $y$. This replacement is only in the pairing with $dZ(y)$, after fixing the DLR potential. For finite cutoff the expectation of that pairing against $dX(x)$ has density $\rho_2(x,y)-1$ on the two disjoint regions. Hence with $u=y-x$,

$$
\mathbb E_P Y=\int J_R(u)\,d\Gamma(u),\quad
J_R(u)=\int_{x\in B_R,\ x+u\notin B_R}\log\frac{|x+u|}{|u|}\,dx,\quad J_R(0)=0.
$$

Indeed the cutoff on $u$ multiplies $J_R$ and is identically one on its support for large $D$. For $|u|>2R$ the mean-value property gives zero. Use [BL, Lemma 6.4 and Appendix B.7] for continuity, scaling and the bound
$|\widehat J_R(k)|\le C R^{3/2}|k|^{-5/2}$.
This deterministic lemma has no correlation hypothesis. Since $\int |k|^{-5/2}d\sigma<\infty$ by (12), mollifying $J_R$ gives the spectral identity by uniform convergence on common compact support and Fourier domination. In particular

$$
|\mathbb E_P Y|\le C R^{3/2}. \tag{13}
$$

### 7.2. Comparing directly with a neutral gas

Let $Q_{n,R}$ be the neutral $n$-particle hard gas of area $n$, dilated to $B_R$. For zero particles take the empty configuration. Its density for $n>0$ is proportional to the pair factor times $\exp[-(\beta n/2)\sum |x_j|^2/R^2]$. Define

$$
A=\sum_{x\in X\cap B_R}|x|^2/R^2-n/2,\qquad
a_n=\mathbb E_{Q_{n,R}} A,\qquad \Delta=n-m .
$$

This notation $A$ is local to the entropy comparison. The two bounds we need are

$$
\|A\|_{L^2(P)}\le C\sqrt R,\qquad
|a_n|\le C\sqrt{n\log(2+n)} .\tag{14}
$$

For the first, write $A=n/2-\int_0^R(2r/R^2)X(B_r)\,dr$, subtract the canceling means and use (12) with the local count bound below radius one.

For the second, use undilated coordinates in the neutral disk of radius $s=\sqrt{n/\pi}$ for $s\ge2$. Denote the neutral energy there by $F$. Its Gibbs expectation is at most its independent uniform expectation by nonnegativity of relative entropy and Jensen's inequality for the normalizer. The independent expectation is $-(n/2)$ times the average of $-\log|x-y|$ for two uniform locations, hence $O(n\log(2+n))$ in absolute value by rescaling. Replace each particle by uniform measure on its unit circle, leaving the background fixed, and denote the resulting signed neutral charge by $\nu$. Its energy including the smeared self-terms satisfies

$$
0\le \tfrac12\iint -\log|x-y|\,d\nu(x)d\nu(y)\le F+Cn .
$$

Indeed the self-terms vanish, two successive circular means only decrease the point pair interaction by superharmonicity, and the background cost per particle is bounded by $\int_{B_1}-\log|x|\,dx$ by the circle potential formula. For $H_\nu=(-\log|\cdot|)*\nu$ the middle energy equals $\|\nabla H_\nu\|_2^2/(4\pi)$ by integration by parts using $-\Delta H_\nu=2\pi\nu$. The circular potentials are $-\log\max(1,|\cdot-x_j|)$, so the gradients are locally bounded, and neutrality gives $O(|x|^{-2})$ gradient decay at infinity. Test against a smooth compact cutoff times $|x|^2/s^2$ equal to that polynomial on $B_{s+1}$ and vanishing outside $B_{2s}$, with gradient $L^2$ norm bounded independently of $s$. Its integral against $\nu$ equals the statistic $A$ in undilated units plus $n/s^2$. Cauchy–Schwarz on the gradient pairing and the energy estimate prove (14), enlarging the constant for bounded $n$.

By canonical DLR the interior law conditional on exterior and $n$ is the tilt of $Q_{n,R}$ by $\exp(\beta\Delta A/2-\beta Y)$. The sign follows by subtracting the reference background coefficient $n/2$ from the actual $m/2$ in the scaled quadratic energy. The mean of $Y$ under the reference at fixed exterior vanishes by rotation symmetry and harmonicity. Jensen on the normalizer and convexity of entropy after averaging exteriors give, with $p_n=P(X(B_R)=n)$,

$$
\sum_n p_n\,\operatorname{Ent}\big(P_{B_R}(\cdot\mid n)\mid Q_{n,R}\big)
\le -\beta\mathbb E_P Y+\tfrac\beta2\mathbb E_P[\Delta(A-a_n)]
=o(R^2). \tag{15}
$$

Indeed (12)–(14) give an absolute bound $O_\beta(R^{3/2}\sqrt{\log(2+R)})$ for fixed $P$, using $\mathbb E n\log(2+n)=O(R^2\log(2+R))$ by $\log(2+n)\le\log(2+m)+n/(2+m)$.

### 7.3. Removing the averaging

By (12) the count lies in $|n-m|\le R$ with probability tending to one. On this event dilate the restricted configuration by $\lambda=\sqrt{n/m}$ to the disk of area $n$. The tagged LDP upper bound for that neutral hard gas and uniqueness in Section 6 imply that its spatial average of $e^{-X(f)}$ differs from $p_f(P_\beta)$ by at least any fixed $\eta>0$ with probability at most $e^{-c_\eta n}$ for all large $n$. Indeed the test of the tagged field is bounded continuous, the rate is good, and every zero-rate family has the same minimizing fiber almost everywhere. Here the spatial average uses the entire disk and only the particles in it.

Use the same statistic after rescaling the conditional sample from $P$. For an event of reference probability $q$, its probability $p$ satisfies $p\log(1/q)\le\operatorname{Ent}+\log 2$ by the binary entropy bound. Dilation preserves relative entropy. Sum this inequality on the count window with weights $p_n$ and apply (15), using $n\ge m-R$. The rescaled averages therefore converge in probability to $p_f(P_\beta)$.

After changing variables in the center integral, the rescaled test at $x$ uses $f(\lambda(\cdot-x))$. Returning to $f(\cdot-x)$ changes the average by at most $C_f|\lambda-1|\, n/m$, by the Lipschitz bound on the exponential for nonnegative arguments and bounded area of contributing centers per point. This vanishes uniformly on the count window. Restoring all exterior points for the unscaled test costs at most the relative area of a fixed-width boundary strip, $O_f(1/R)$. The resulting average $m^{-1}\int_{B_R}e^{-(\tau_x X)(f)}\,dx$ is bounded by one and has expectation exactly $p_f(P)$ by stationarity. No ergodicity assumption on $P$ is used. Taking expectations proves $p_f(P)=p_f(P_\beta)$ for every such $f$.

Thus every subsequential limit equals $P_\beta$. Tightness implies convergence of the full sequence. Nothing in the argument fixes the direction, magnitude or escape rate of $x_N$ beyond the stated bulk condition.
