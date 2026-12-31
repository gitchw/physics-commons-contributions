# Finite-domain covariance and a one-variance criterion for weakly nonplanar dimers

## 1. Scope and statements

Fix the model of Giuliani, Renzi and Toninelli [GRT, §§2.1–2.2]. Use an even cell side $m\ge4$, positive periodic nearest-neighbour weights satisfying their Assumption 1 (two distinct simple zeros), and any of their finite patterns of extra opposite-colour edges internal to each cell. Give the latter weights $\lambda\widetilde t_e$ with $\widetilde t_e>0$ and fixed sufficiently small $\lambda>0$. We also allow $\lambda=0$. Use their translation-invariant plane limit $P$ in cell coordinates. The continuum limits keep the coupling fixed. Section 10 uses a separate small-coupling argument to prove positivity of local moves.

Write $\eta_k$ for the corridor face at cell corner $k\in\mathbb Z^2$. Use the problem's signed increments, occupation minus $1/4$, positive with white on the right. A circuit in the corridor network encloses whole cells. Internal long dimers have zero net contribution to the colour balance in each enclosed cell. The perfect matching and the planar reference flow therefore have the same net flux through the circuit. This gives path independence. Adjacent cell corners have height differences bounded by $m$.

Use the real matrix $T$ of the map $x\mapsto\beta_+ x_1-\alpha_+ x_2\in\mathbb C$ in [GRT, (2.3)] and their $\nu>0$. Set

$$
 c=\frac{\nu}{2\pi^2},\qquad
 A=\frac{\pi}{\nu}|\det T|\,T^{-1}T^{-{\mathsf T}},
 \qquad L=-\nabla\cdot A\nabla .
 \tag{1}
$$

The nonreal ratio hypothesis makes $T$ invertible. The fundamental solution is $K(x)=-c\log|Tx|$ up to an additive constant. Indeed, in $y=Tx$ the operator becomes $-(\pi/\nu)|\det T|\Delta_y$, and the point source transforms with factor $|\det T|$. In particular $\sqrt{\det A}=\pi/\nu$. This fixes both the sign and the normalization. For $T$ a similarity the matrix reduces to $(\pi/\nu)I$.

**Finite volumes.** Let $D$ be a bounded convex open planar domain with nonempty interior. The cell mesh is $\epsilon=ma$, where $a$ is the microscopic spacing. Use a finite union of closed mesh cells forming a polygonal disk $D_\epsilon$, with grid corners $\epsilon k$ and boundary within Hausdorff distance $C_D\epsilon$ of $\partial D$. Require the symmetric difference to lie in the $C_D\epsilon$ boundary strip, up to null sets. Rectangles rounded to the grid are examples. Lattice sites belong to their own $m$ by $m$ blocks, with cell sides in the corridors.

Let $b$ specify the occupations of **all** bonds from these blocks to the complement. Give $b$ the marginal law $\pi_\epsilon$ induced by $P$. At fixed admissible $b$ use ordinary product-weight perfect matchings inside after deleting the endpoints already matched outwards. Denote their law by $P_b$. Anchor at a boundary corner. Along every boundary side the crossed bonds are specified by $b$, so every boundary height is fixed. The same centered field results from any anchor of fixed height relative to this boundary. Pinning a fluctuating interior height could change tests of nonzero integral and is outside these statements.

For $x\in D$, choose a grid corner $p_\epsilon(x)$ in $D_\epsilon$ within $C\epsilon$ of $x$ using the lower left corner of its cell when available. One may choose a nearby boundary corner in the missing strip. Write $h(p)$ for the height at the corresponding $\eta_k$. For real bounded measurable $f$ put

$$
 X_\epsilon(f)=\int_D f(x)\,[h(p_\epsilon(x))-E_b h(p_\epsilon(x))]\,dx,
 \qquad C_\epsilon^b(f,g)=E_b[X_\epsilon(f)X_\epsilon(g)] .
$$

Thus a full pixel has area weight $\epsilon^2$ for a constant source. Write $\overline C_\epsilon=E_{\pi_\epsilon} C_\epsilon^b$, $u_f=L_D^{-1} f$ with zero Dirichlet data, and $Q_D(f,g)=\int_D f u_g$. We abbreviate quadratic forms by one argument.

**Theorem 1 (unconditional bounds).** Uniformly in $f$,

$$
 0\le\overline C_\epsilon(f)\le Q_D(f)+C\sqrt\epsilon\,\|f\|_\infty^2 .
 \tag{2}
$$

The constant can depend on the fixed model, $D$ and the mesh approximation constants. In fact there is a boundary-measurable error $d_\epsilon(f)$, linear in $f$, such that

$$
 \overline C_\epsilon(f,g)+E_{\pi_\epsilon}[d_\epsilon(f)d_\epsilon(g)]
 = Q_D(f,g)+O(\sqrt\epsilon\,\|f\|_\infty\|g\|_\infty).
 \tag{3}
$$

For any grid corner $z$ of the domain (including interior grid points), with $\delta=\operatorname{dist}(z,\partial D_\epsilon)$,

$$
 E_{\pi_\epsilon}\operatorname{Var}_b h(z)
 \le c\log(1+\delta/\epsilon)+C .
 \tag{4}
$$

At the boundary the left side is zero. These are bounds on the average of **fixed-boundary** variances. The field centered separately under each $P_b$, then mixed over $b$, is tight in every negative Sobolev space specified in §5. For any prescribed finite list $f_i$ and weights $w_i\ge0$ there are deterministic boundary sequences selecting the affine profile below with

$$
 \limsup_{\epsilon\downarrow0}\sum_i w_i C_\epsilon^{b_\epsilon}(f_i)
 \le \sum_i w_i Q_D(f_i).
 \tag{5}
$$

Separately, there exist deterministic sequences selecting this profile with tight centered fields. With any fixed positive slack added to the right of (5) the two choices can be made together. There is no uniform bound asserted for every admissible boundary.

**Theorem 2 (one scalar criterion).** Take $S=(0,1)^2$ tiled exactly with $\epsilon=1/N$, and use the lower left corner rule. The following are equivalent for this fixed model.

1. The single averaged variance satisfies
   $$
   \liminf_{N\to\infty}\overline C_{1/N,S}(1)\ \ge\ \int_S u_1 ,
   \qquad Lu_1=1\ \text{in }S,\quad u_1|_{\partial S}=0 .
   \tag{6}
   $$
   By (2) this means convergence to the displayed constant.
2. In every domain and mesh family above, for every finite list of bounded tests, the joint law under $P_b$ of the $X_\epsilon(f_i)$ converges weakly **in probability over $b$** to the centered Gaussian vector of covariance $Q_D(f_i,f_j)$.
3. In every such domain, the centered field under $P_b$ converges in law in probability over $b$ to the zero-Dirichlet GFF for $L$, in each of the negative Sobolev spaces in §5. The conditional covariances for bounded tests converge in $L^1(\pi_\epsilon)$ to $Q_D$.

In particular (6) suffices to select deterministic sequences giving the field limit. The criterion is for plane-sampled boundary data. Convergence along a specially selected deterministic sequence need not imply (6). We do **not** establish (6) for positive $\lambda$.

**Slope and the question about surface tension.** With
$s_i=m^{-1}E_P[h(\eta_{e_i})-h(\eta_0)]$ for unit cell steps $e_i$, the macroscopic height in the normalization $a h$ is $H(x)=s\cdot(x-x_*)$ for anchors converging to $x_*$. This is a constant-slope result. The paths in the hypotheses of the weakly nonplanar extension of [G, §5.2, Open Problem 6] are provided by the cell corridors. Use slopes in the smooth strictly convex liquid region when comparing with PC-12298. No identification of that region from a planar spectral condition is assumed. In the normalization of microscopic area and slope above, if $B=D^2\sigma(s)$ is positive definite, the predicted limit with matrix $B$ for typical boundaries requires $B\succeq A$. If also $\det B=\det A$, it requires $B=A$. Section 7 gives the argument. We do not identify the thermodynamic Hessian from [GRT].

## 2. Finite conditioning and a quantitative plane estimate

Let $\mathcal F_{\rm out}(D_\epsilon)$ be the sigma field generated by all edge occupations except those with both endpoints inside the selected blocks. Conditional on this sigma field, the law of the remaining matching is $P_b$. Indeed this identity, tested against any cylinder function of the exterior, follows by factoring the weights on a sufficiently large torus. For a cut pattern with no completion define the kernel arbitrarily. The kernel depends on finitely many crossing bonds. Passing the cylinder identity to the plane limit and then using a monotone class proves the assertion. We will use the **full** exterior sigma field in subboxes.

In the plane, for any compactly supported mass-zero measure on the grid, use the notation $Z_\epsilon(\mu)$ for its pairing with $h-E_P h$. Pairings are independent of the choice of additive height constant. For signed measures on a bounded set write

$$
 \mathcal K(\mu,\gamma)=\iint K(x-y)\,d\mu(x)\,d\gamma(y).
$$

We need the following extension of the plane input. Suppose $\mu,\gamma$ have total mass zero, bounded total variations and common bounded support, and for $0<r\le1$,

$$
 |\mu|(B(x,r))+|\gamma|(B(x,r))\le C r .
 \tag{7}
$$

Move the measures to grid points at distance at most $C\epsilon$, obtaining $\mu_\epsilon,\gamma_\epsilon$. The transport can split each mass by a probability kernel and can use separate rules on separately specified components satisfying (7). Then

$$
 E_P[Z_\epsilon(\mu_\epsilon)Z_\epsilon(\gamma_\epsilon)]
 =\mathcal K(\mu,\gamma)+O(\sqrt\epsilon).
 \tag{8}
$$

The error is uniform under the stated bounds. For fixed measures, the pairings converge jointly to centered Gaussian variables with these limiting covariances.

**Proof of (8).** Write each measure as a sum of paired differences by coupling its positive and negative parts, for instance by their product divided by the common positive mass. For the following four-point estimate it is convenient to keep **all four draws independent with bounded marginal concentrations**. To avoid division by a small mass, first add the same bounded probability density of mass one on a fixed disk to both parts, with the same rounding rule for that added measure. For separate components use the positive and negative lists before cancellations. We now integrate two height differences on independent pairs $(x_1,x_2),(x_3,x_4)$ and multiply by the two bounded masses.

For four distinct rounded points $p_i$ the leading term in [GRT, Theorem 2, (2.5)] is

$$
 K(p_1-p_3)-K(p_1-p_4)-K(p_2-p_3)+K(p_2-p_4).
 \tag{9}
$$

Indeed the numerator of the log cross ratio uses the pairs $14,23$. Mesh factors cancel. Denote by $r$ the smallest unrounded pair distance. By (7), $\Pr(r<t)\le C't$ for small $t$. On $r>C_0\epsilon$, with $C_0$ large enough, the remainder in (2.5) is bounded by $C(\epsilon/r)^{1/2}$ and replacing rounded by unrounded arguments in (9) costs $O(\epsilon/r)$. The integral of $r^{-1/2}$ is bounded uniformly. On $r\le C_0\epsilon$, Cauchy–Schwarz and [GRT, (2.6)] bound the absolute discrete covariance by $O(1+|\log\epsilon|)$ even with coincidences. The unrounded expression is bounded in absolute value by $C(1+|\log r|)$ there. The integrated cost is $O(\epsilon(1+|\log\epsilon|))$. This proves (8), including for varying measures. Bilinearity gives the product of the two normalizing factors when the input measures are rescaled.

**Gaussian assertion.** For smooth compactly supported zero-mass densities we use the vanishing higher cumulants in [GRT, §6, second limit of (6.1)] and (8) for the second cumulant. This specifies the sign independently of the plus sign before the log in the variance display following (2.8) in the arXiv v2 text. A positive log kernel on zero-mass tests would have the wrong sign, as is also seen by integrating the fundamental solution against $L\varphi$ twice. The sampling in [GRT, (2.7)] and exact pixel integration with a fixed corner rule differ in total absolute weights by $O(\epsilon)$ for a smooth density. Anchor at the origin for this comparison. By (2.6) the $L^2$ error is $O(\epsilon\sqrt{1+|\log\epsilon|})$. Thus their plane Gaussian convergence applies with (9).

For general fixed measures mollify at scale $t$. The resulting measures obey (7) uniformly by averaging translations. The mixed energies converge as $t\downarrow0$ by weak convergence away from the diagonal and the uniform bound $O(r(1+|\log r|))$ on the part with separation below $r$. By (8) the limsup of the squared $L^2$ distance to the smoothed variable tends to zero. The same argument permits different rounding rules. Approximation of characteristic functions and linear combinations proves joint convergence. It also proves the assertion for families converging weakly with uniform support, variation and (7), by comparison with their limits.

## 3. Removing the boundary contribution

We give details for convex domains so that corners, including those of the test square, require no smoothness assertion about harmonic measure. Extend $u_f\in H_0^1(D)$ by zero. There is a signed measure $\rho_f$ on $\partial D$ with

$$
 L u_f=f\,1_D\,dx-\rho_f=:\mu_f,\qquad
 \rho_f(\partial D)=\int_D f,\qquad
 |\rho_f|(B(z,r))\le C_D\|f\|_\infty r\quad (0<r\le1).
 \tag{10}
$$

Here $L$ acts on the extension on the whole plane. To see this first take $0\le f\le1$. The weak solution exists uniquely by coercivity and Poincaré's inequality. For a nonnegative smooth test $\psi$, let $v-\psi\in H_0^1(D)$ with $Lv=0$ in $D$. Then $v\ge0$ by testing with its negative part. Orthogonality against $u_f$ gives

$$
 \int_D f\psi-\int_D \nabla u_f\cdot A\nabla\psi=\int_D fv\ge0 .
$$

The positive distribution on the left is a measure supported on the boundary. Testing with a cutoff equal to one around $\bar D$ gives its mass. At any $z\in\partial D$ use a supporting line and its inward unit normal $n$. In the strip $0\le t=(x-z)\cdot n\le M$, $M>\operatorname{diam}D$, the function $t(M-t)/(2n\cdot An)$ is nonnegative and has $L$ equal to one. Weak comparison gives $0\le u_f(x)\le C|x-z|$ in $D$. For a nonnegative cutoff equal to one in $B(z,r)$ and supported in $B(z,2r)$, with second derivatives $O(r^{-2})$, use $\langle Lu_f,\psi\rangle=\int u_f L\psi$. The boundary mass is bounded by $C(r^2+r)$. Balls centered elsewhere that meet the boundary can be enlarged about a boundary point. Splitting general $f$ into its positive and negative parts proves (10). The construction is linear by uniqueness.

Since $u_f$ is compactly supported, convolution of $Lu_f$ with the fundamental solution gives $K*\mu_f=u_f$ as distributions (move $L$ to $K$). Condition (7) makes the potential continuous by the same small-ball bound as above. It therefore vanishes on the boundary and off the domain. In particular

$$
 \mathcal K(\mu_f,\mu_g)=\int_D u_f g=Q_D(f,g).
 \tag{11}
$$

Push the volume part of (10) to $p_\epsilon(x)$ and the boundary part to a nearest grid corner on $\partial D_\epsilon$. Denote the resulting plane pairing by $R_{D,\epsilon}(f)$. These choices are fixed independently of $f$. It is the volume pairing with the plane mean subtracted, corrected by a linear average of the actual centered boundary heights. Use the boundary anchor for both terms. The resulting field converges under $P$ to the Dirichlet GFF on finite lists by (8) and (11), with covariance error as in (3). **This correction is not assumed to be the conditional mean.**

All boundary heights are known given $b$. Thus, exactly,

$$
 d_\epsilon(f)=E_P[R_{D,\epsilon}(f)\mid\mathcal F_{\rm out}(D_\epsilon)]
             =E_P[R_{D,\epsilon}(f)\mid b],
 \qquad X_\epsilon(f)=R_{D,\epsilon}(f)-d_\epsilon(f).
 \tag{12}
$$

Orthogonality proves (3), then (2). In particular, vanishing of the mean-square prediction error $E d_\epsilon(f)^2$ is equivalent to equality in the limit of (2) for that test. This is the discrepancy between the optimal exterior prediction and the specified linear boundary correction.

## 4. Pointwise boundary estimate and profile

Use lattice units temporarily, and put $r=\delta/\epsilon$. For $r\le 10$ a nearby boundary corner and a plane increment give (4) with a constant by (2.6) and conditional variance contraction. For $r>10$ let $q$ be a boundary corner within $r+1$ of $z$. The boundary is connected and reaches distance at least $r$ from $q$ (the disk about $z$ of radius $r$ is inside the polygon). Along the boundary from $q$ pick corners $q_j$ at the first distance at least $2j$ from $q$, $1\le j\le n=\lfloor r/4\rfloor$. Their distances from $q$ are at most $2j+1$, so

$$
 |q_i-q_j|\ge |i-j|,\qquad |z-q_j|\le 2r+2 .
$$

Subtract $n^{-1}\sum_j h(q_j)$, known under the conditioning. For $V(v,w)=\operatorname{Var}_P(h(v)-h(w))$, expansion of the square gives

$$
 \overline{\operatorname{Var}_b h(z)}
 \le \frac1n\sum_j V(z,q_j)
 -\frac{1}{2n^2}\sum_{i,j} V(q_i,q_j).
 \tag{13}
$$

Here the overline averages over $b$. By [GRT, (2.6)], $V(v,w)=2c\log(1+|v-w|)+O(1)$ uniformly. The average of $\log(1+|i-j|)$ is at least $\log n-O(1)$, since for each $i$ the deficit is at most $2n^{-1}\sum_{k=1}^n\log(n/k)\le 2$ by integration. This proves (4) with coefficient $2c-c=c$. A single boundary reference would only have given $2c$.

The plane mean of a corner increment is an additive function of its lattice displacement by translation invariance. It is exactly the increment of $s\cdot x/a$ in physical coordinates. For convergence of the profile, take a fixed box containing the domains. At each of a fixed finite net of lattice-rounded locations the centered height times $a$ goes to zero in probability by (2.6), even with a moving boundary anchor. Between net points the rescaled plane height has a uniform lattice Lipschitz bound by the corner increment bound. Taking arbitrarily fine fixed nets proves uniform convergence in probability in that box to the stated affine function for converging anchors. The same holds on the other corridor faces since the nearest corner is at bounded lattice distance. Restriction to the domain and conditioning now show the following. There are sets of boundary data of probability tending to one on which the macroscopic boundary is uniformly affine up to $o(1)$ and the conditional probability of a uniform profile deviation larger than some $\eta_\epsilon\downarrow0$ is $o(1)$ uniformly. Indeed choose the deviation threshold tending to zero slowly and apply Markov's inequality to that conditional probability. The rescaled fields are bounded in the box by the same lattice estimate, so conditional mean profiles converge there on the domain as well.

On these good sets choose a boundary minimizing the nonnegative weighted sum in (5). Its value is at most the unconditional average divided by the good-set probability. Apply (2) to obtain (5). For the variational comparison, at a differentiable slope of a convex surface tension the supporting plane inequality integrates to minimality of the affine profile with its own trace. The linear variation integrates to zero. Strict convexity in a neighborhood of the slope makes equality possible only at the same gradient, by considering the first part of the segment to any other contact point. This argument does not supply differentiability.

## 5. Tightness and changes of sampling

Extend the pixel field by zero to the interior of a fixed larger square, with opposite sides identified. Write $H^{-t}$, $t>0$, for the periodic Sobolev space on that square with squared Fourier weights $(1+|k|^2)^{-t}$, $k\in\mathbb Z^2$. This fixes a topology without any regularity convention at polygonal corners. For a normalized Fourier mode $e_k$ restricted to $D$,

$$
 E_P|\widehat X_\epsilon(k)|^2
 \le C\big((1+|k|^2)^{-1}+\sqrt\epsilon\big).
 \tag{14}
$$

Apply (2) to real and imaginary parts. For the continuum bound, pair the mode with a function in $H_0^1(D)$, extend the latter by zero and integrate by parts once in the direction of $k$. The resulting bound is $C|k|^{-1}$ times the Dirichlet norm for $k\ne0$. Use Poincaré for $k=0$ and square the dual norm. On the other hand Parseval and (4) give

$$
 \sum_k E_P|\widehat X_\epsilon(k)|^2\le C(1+|\log\epsilon|).
$$

Sum (14) with weights up to $|k|\le\epsilon^{-1/4}$. The weighted first term is summable for every $t>0$ and the unweighted error costs at most a constant. The rest costs at most $C\epsilon^{t/2}(1+|\log\epsilon|)$. Thus $E_P\|X_\epsilon\|_{H^{-t}}^2\le C_t$. Using $t/2$ and the compact embedding into $H^{-t}$ proves tightness. The limiting GFF has the corresponding moment bounds by the first term alone.

To make one deterministic selection for all $t>0$, form the nonnegative cost
$\sum_{j\ge1}2^{-j}\|X_\epsilon\|_{H^{-1/j}}^2/(1+C_{1/j})$.
Its mean is at most one. A fixed bound on its conditional mean gives tightness in all these spaces. Discarding the boundaries where this mean exceeds $M$ loses probability at most $1/M$. Minimize the sum in (5) on the remaining good set. For any fixed positive slack choose $M$ large enough that division by $1-1/M$ fits the slack. This proves the stated simultaneous selection.

For smooth compactly supported tests, replacing pixel integrals by values at the grid corners times $\epsilon^2$ costs $O(\epsilon\sqrt{1+|\log\epsilon|})$ in plane $L^2$ by (4). One may also average over the other corridor faces within each period with any fixed nonnegative area fractions summing to one. To see this, each displacement from the assigned corner is a fixed finite signed sum of occupation increments. Under $P$ its centered translates have covariances tending to zero by [GRT, Theorem 1, (2.2)], since $\nu>0$. A weighted sum of these translates with individual weights $O(\epsilon^2)$ on $O(\epsilon^{-2})$ cells has variance $o(1)$ by separating pairs at any fixed lattice distance and then sending that distance to infinity. Subtracting the conditional mean contracts the $L^2$ norm. Moving a smooth test over these bounded lattice displacements costs the preceding pixel error. This proves the same limiting test statements for this convention. The explicit rate (2) is stated for the corner pixel convention.

## 6. Why one averaged variance suffices

This section proves Theorem 2. In general, an unconditioned Gaussian limit and even an asymptotically correct conditional mean for a single large box do not give conditional Gaussianity. For instance revealing the absolute value of a normal variable preserves its mean. Here the information used is that (6) applies at **every smaller translated square**, with the entire exterior of that square allowed in the conditioning.

### 6.1. The local identity

Assume (6). For an axis-parallel square $U$ with $\bar U\subset D$ take exact mesh squares $U_\epsilon$ with lower left corners and side lengths rounded to the mesh, converging to $U$. Define $R_{U_\epsilon,\epsilon}(1)$ as in §3 using the continuum square $U_\epsilon$ itself and its exact tiling. By translation invariance, scaling from $S$ and (3), (6),

$$
 \left\|E_P[R_{U_\epsilon,\epsilon}(1)\mid\mathcal F_{\rm out}(U_\epsilon)]\right\|_2
 \longrightarrow 0 .
 \tag{15}
$$

Indeed for side $\ell_\epsilon=N_\epsilon\epsilon$ this norm is $\ell_\epsilon^2$ times the corresponding unit-square norm at mesh $1/N_\epsilon$. The source and its boundary measure scale as area under the square map (the solution scales as length squared), and one can use the transported unit-square tie rule for boundary rounding. The grid law in cell units is unchanged. Changes of ties have vanishing $L^2$ cost by (8).

Let $\mathcal H=H_0^1(D)$ with inner product $(v,w)_A=\int_D\nabla v\cdot A\nabla w$. Write $W(v)$ for a Gaussian family with covariance $(v,w)_A$, linear in $v$ in $L^2$. Put $v_U=L_U^{-1}1$ extended by zero to $D$. Together with the variables $R_{D,\epsilon}(g)$ the local residuals have joint plane limits

$$
 W(u_g),\qquad W(v_U).
 \tag{16}
$$

This follows from (8)–(11), since the scaled measures converge with uniform (7). For cross terms the potential of a square measure is its zero-extended solution, so the energy against $\mu_g$ is $\int_D v_U g=(v_U,u_g)_A$. For two squares the same energy identity follows by smoothing the potential in $H^1$ and uniformly, then using (10) in distributions. All these variables have convergent second moments.

Take **any** sequence of real $\mathcal F_{\rm out}(D_\epsilon)$-measurable $Y_\epsilon$ with $|Y_\epsilon|\le1$. Along any subsequence take a further joint weak limit $Y,W$ with (16), using countably many tests and squares. Concretely, take rational squares compactly contained in $D$, smooth countable $L^2$-dense families on rational open rectangles compactly contained in $D$ and their finite rational linear combinations, and the finite list to be tested. This gives a Gaussian family dense in $\mathcal H$ since a vector orthogonal to every $u_g$ pairs to zero with every such $g$. Countable joint tightness follows by choosing compact intervals with summable tail probabilities. Extend $W$ by isometry.

If $g$ is supported away from $\bar U$, the corresponding global $R_{D,\epsilon}(g)$ is measurable outside $U_\epsilon$ for small mesh. Its volume and boundary heights use paths from the anchor avoiding the interior of that square, possibly in the plane outside $D_\epsilon$. These paths use only exterior or cut edges. Consequently (15), first with bounded continuous functions of these variables, gives

$$
 E\!\left[Y W(v_U)\,F(W(u_{g_2}),\ldots,W(u_{g_n}))\right]=0
 \tag{17}
$$

for smooth $g_j$ supported away from $\bar U$. Passage to the limit uses uniform integrability of the single residual by its second-moment bound. The case $n=1$ uses $F=1$. Density on rectangles away from the square and continuity under translation and dilation of the extended square potential in $\mathcal H$ extend (17) to arbitrary such tests and squares with positive separation. We can now truncate and pass to polynomial $F$ **in the limit**, since $Y$ is bounded and the marginal is Gaussian. No uniform higher-moment estimate on a finite domain is needed.

### 6.2. No hidden higher-order dependence

We show $E[Y\mid W]=EY$. For $n\ge1$ use the Gaussian Wick product, equivalently the coefficient of $\prod_j t_j$ in

$$
 \exp\!\left(W\Big(\sum_j t_j w_j\Big)-\tfrac12
 \Big\|\sum_j t_jw_j\Big\|_A^2\right).
$$

The functional $E[Y\,{:}\prod_{j=1}^n W(w_j){:}]$ is represented by a tensor $T_n\in\mathcal H^{\otimes n}$ against $w_1\otimes\cdots\otimes w_n$. Indeed multiplying two such exponentials and taking the Gaussian expectation gives the exponential of the cross inner product. Comparing coefficients yields the Wick isometry with squared norm $n!$ times the squared norm of the symmetrized tensor. Cauchy–Schwarz and Hilbert space duality give the representation.

Since $(v_U,u_{g_j})_A=\int v_U g_j=0$ for the separated tests, the first Gaussian factor comes out of the Wick product. By (17),

$$
 (T_n,v_U\otimes u_{g_2}\otimes\cdots\otimes u_{g_n})_{\mathcal H^{\otimes n}}=0 .
 \tag{18}
$$

Replace $v_U$ by any $\phi\in C_c^\infty(D)$ with support separated from the other sources. Indeed the translates of the centered square solution of side $r$, divided by its integral, are an approximate identity. The solution is nonnegative with positive integral by the weak maximum principle and the nonzero source. Convolving it after normalization with $\phi$ is a Hilbert space integral of these translates weighted by $\phi$. For small $r$ all the required squares are allowed. The convolutions converge to $\phi$ in $\mathcal H$ by continuity of translations of $\phi$ and its derivatives. This proves the replacement.

View $T_n$ as a function on $D^n$. The inclusion $\mathcal H^{\otimes n}\to H_0^1(D^n)$ is continuous and injective. For each partial gradient take the tensor product of the bounded gradient map in that coordinate and bounded $L^2$ inclusions in the others. Compactly supported smooth product approximations give zero trace. Injectivity follows by pairing with products of $L^2$ tests, whose adjoint images $u_g$ span a dense subspace. Thus the replacement in (18) reads

$$
 \int_{D^n} \nabla_1 T_n\cdot A\nabla\phi(x_1)
                \prod_{j=2}^n g_j(x_j)\,d\mathbf x=0 .
 \tag{19}
$$

This identity follows first for elementary tensors using $(w,u_g)_A=\int w g$, then by continuity. The use of **sources** $g_j$ here is essential. Equation (19) says $L_1 T_n=0$ away from the partial diagonals $x_1=x_j$. On each product box avoiding the diagonals, after shrinking it so that the first coordinate set is separated from the others, products of smooth tests suffice. For example, extend a compactly supported test by zero to a larger box, use its smooth Fourier series and multiply by separate cutoffs. A partition of unity gives the assertion off all the diagonals.

These diagonals are removable for this weak equation. For each $j\ge2$ cut off at distance $s=|x_1-x_j|$ by a factor equal to zero for $s\le r^2$, one for $s\ge r$, and $\log(s/r^2)/|\log r|$ between. The squared gradient integral over the bounded product domain is $O(1/|\log r|)$ by planar polar integration in the difference. Multiplying a fixed smooth compactly supported test by the product of finitely many factors gives convergence in $H^1$ to that test. The cut-off tests are themselves approximable in $H^1$ away from the diagonals. Since $\nabla_1 T_n\in L^2$, (19) now holds in the weak sense across them. For $n=1$ there are no cutoffs to make. Testing with $T_n$ by density yields $\nabla_1 T_n=0$, hence $T_n=0$ by Poincaré in the first variable.

All nonconstant Wick coefficients have thus vanished. Polynomials of finite Gaussian vectors are dense in their $L^2$ spaces (orthogonality to every polynomial implies a zero Gaussian-weighted Fourier transform by exponential integrability). Conditional expectations on increasing finite coordinate sets then give $E[Y\mid W]=EY$, as claimed.

### 6.3. Returning to conditional laws

For any bounded continuous real $F$ of a fixed vector of global residuals, choose $Y_\epsilon$ to be the sign of the difference between the exterior conditional expectation of $F$ and its Gaussian expectation. Taking joint limits as above forces the $L^1$ norm of that difference to vanish. Indeed that norm equals the expectation of the difference times the sign, with the conditional expectation replaced by $F$ inside the product. Every subsequential limit of this last expression is zero by §6.2.

This gives weak convergence of the conditional laws in probability, for instance by a countable convergence-determining family of bounded Lipschitz functions. The squares of each residual are uniformly integrable along a mesh sequence, by (16) and convergence of the second moments. Truncation and conditional Jensen therefore give $d_\epsilon(f)\to0$ in $L^2$ (truncate the variable, then use boundedness to upgrade $L^1$ for the truncated prediction). The conditional second moments converge in $L^1$ by the same truncation with square tails. Equation (12) and polarization prove the conclusions for $X_\epsilon$ and its covariances.

For the field statement, first take a fixed Fourier projection. Conditional convergence holds by the finite-list result. In bounded Lipschitz distance the expected cost of removing this projection is bounded by the expected norm of the tail for the field and the GFF. Both vanish uniformly as the projection grows, by §5 applied at exponent $t/2$. This proves statement 3. For deterministic selection along any prescribed vanishing mesh sequence, use the good profile sets of §4 and the convergence in probability at $t=1/j$ for every positive integer $j$. A diagonal choice imposes the first $k$ conditions to tolerance $1/k$ for a slowly increasing $k$. The same argument permits any prescribed countable list of covariance tests.

Conversely, either statement 2 or the covariance part of statement 3 implies (6). In the former case apply convergence to $\min(x^2,M)$, average over $b$, then let $M$ increase. This completes the equivalence.

## 7. Comparison with the proposed Hessian

Suppose for the plane-sampled boundaries at this same slope the centered law on smooth interior tests converges in probability to that for a constant positive definite symmetric matrix $B$. Truncating second moments gives

$$
 \langle f,(-\nabla\cdot B\nabla)_D^{-1}f\rangle
 \le \liminf_{\epsilon\to0}\overline C_\epsilon(f)\le Q_D(f)
$$

by (2). The same conclusion holds if the averaged conditional covariance itself has this limit. By continuity the inequality extends to $L^2(D)$. For $\phi\in C_c^\infty(D)$ the supremum of $2\int f\phi-Q_D(f)$ over $f\in L^2$ equals $\int\nabla\phi\cdot A\nabla\phi$, by completing the square with optimizer $L\phi$. Doing the same with $B$ gives $\int\nabla\phi\cdot (B-A)\nabla\phi\ge0$. Taking $\phi=\chi(x)\cos(k\xi\cdot x)$ and also the sine version and adding, then dividing by $k^2$ and letting $k\to\infty$, proves $B\succeq A$. Equality of determinants forces both eigenvalues of $A^{-1/2}BA^{-1/2}$ to equal one. In particular, if the thermodynamic prediction has $\det D^2\sigma(s)=(\pi/\nu)^2$, its validity for typical boundaries in all the domains here requires both matrix equality and (6), and these together suffice. For necessity from smooth interior tests alone when $B=A$, approximate $1$ on $S$ by fixed smooth interior cutoffs $f_j$ in $L^2$. The upper bound (2) applied to $1-f_j$ and the triangle inequality for $\overline C_\epsilon^{1/2}$ bound the limiting discrepancy of standard deviations by $Q_S(1-f_j)^{1/2}$, which goes to zero. Thus the lower bound obtained by truncation also yields (6). The determinant hypothesis is **not** a consequence claimed here. Nor does the order comparison follow for a single atypical fixed boundary.

## 8. An unconditional effect of a single microscopic side

**Theorem 3.** Suppose in addition the periodic weights and graph are invariant under reflection $\theta$ across a vertical corridor line between columns of cells. Take a grid rectangle on its right with a side on this line (round the other three sides as needed), approximating a fixed rectangle $D$ with that left side on the line. Let $\mathcal L$ be generated by all occupations on the left, including the bonds crossing the line. Write $b_L$ for the part of $b$ crossing that side. Then

$$
 E\left|E[d_\epsilon(f)\mid\mathcal L]\right|^2
 \le C\sqrt\epsilon\|f\|_\infty^2,\qquad
 E_{\pi_\epsilon}\left|E_{\pi_\epsilon}[d_\epsilon(f)\mid b_L]\right|^2
 \le C\sqrt\epsilon\|f\|_\infty^2 .
 \tag{20}
$$

More generally the conditional law of $R_{D,\epsilon}$ on finite lists given $\mathcal L$ converges in probability to the same Dirichlet Gaussian law as its unconditional limit. One can also retain finitely many macroscopic boundary observations. For fixed signed mass-zero measures on $\partial D$ satisfying (7), let $J_\epsilon$ be their vector of centered height pairings rounded to boundary corners. For bounded continuous real functions $F,G$ of the residual vector and of $J_\epsilon$, respectively, write $m_F$ for the expectation of $F$ under the limiting Dirichlet vector. Then

$$
 E\left|E[(F(R_{D,\epsilon})-m_F)G(J_\epsilon)\mid\mathcal L]\right|^2
 \longrightarrow 0.
 \tag{21}
$$

The same holds with $\mathcal L$ replaced by the single finite side $b_L$. This tests arbitrary mesh-dependent bounded information on that side, even multiplied by continuous functions of the indicated coarse observations. It does not allow arbitrary functions of all four microscopic sides together. The field in (21) retains the specified linear correction. Equation (20) is the conclusion about the discrepancy for the **actual fixed-boundary conditional mean**.

**Proof.** For a real local observable $V$ in the closed right half, including crossing occupations, one has

$$
 E|E[V\mid\mathcal L]|^2\le E[V\,\theta V].
 \tag{22}
$$

Here $\theta V$ evaluates the same observable on the reflected matching. To prove this, first take a large periodic torus with an even number of cell columns and the opposite parallel cut. Condition on the crossing occupations at the two cuts. The remaining two halves are independent and exchanged by reflection with the cuts fixed bond by bond. The right side on the torus is exactly the squared norm of the conditional expectation on the cuts. For any local left observable $Z$, Cauchy–Schwarz then gives $|E[VZ]|^2\le E[V\theta V] E[Z^2]$. Pass to the plane limit for each fixed pair of observables, then use density of left cylinder functions. This proves (22) without assuming independence of infinite half-planes conditional on a seam. The torus limit is always taken at fixed mesh in this argument.

Our reflection reverses orientation and exchanges colours, so the white-on-right sign is preserved. The reflected residual uses the reflected measure and rounding. All heights for $V$ in (20)–(21) can be expressed using paths in the closed right half. The potential of $\mu_f$ is zero on the left and on the line. Thus its mixed energy with the reflected measure is zero, even at the touching boundaries. By (8), $E[R_{D,\epsilon}(f)\,\theta R_{D,\epsilon}(f)]=O(\sqrt\epsilon\|f\|_\infty^2)$. Since $\mathcal L\subset\mathcal F_{\rm out}(D_\epsilon)$, the tower property in (12) proves (20) using (22). For (21) use $V=(F(R_{D,\epsilon})-m_F)G(J_\epsilon)$. In the joint limit from (8) the original residual is independent of its mirror and both boundary vectors. Indeed all its cross energies vanish since its potential vanishes on their supports. The expectation of $V\,\theta V$ thus tends to zero by bounded continuous convergence. Taking $G=1$ yields the conditional law assertion, and conditioning down to $b_L$ is a contraction.

**A family with genuine crossings.** On the microscopic square grid take east and west weights from black sites $e^\tau,e^{-\tau}$ and both vertical weights one. Use

$$
 \sinh \tau=\sin\big(\pi/(2m)\big).
$$

Reflect across the line between columns $-1$ and $0$, with the cell columns starting at multiples of $m$. The swap of colours preserves east and west types separately and interchanges vertical types. Within the first three columns and first two rows of each cell add all missing black-to-white bonds to complete a $K_{3,3}$ on those six vertices. Include their cell mirror images, counting the union once, with equal positive small weights. All extra edges can be drawn in the cell and the resulting graph is nonplanar already there.

We verify the planar reference assumption, since for even periods a highly symmetric zero-tilt choice could fold the two zeros together. Use horizontal Kasteleyn phases one and vertical phases $i$ from black to white. This has alternating product $-1$ around every unit face. Relative to the signing in [GRT, §3.2] the quotient therefore has alternating product one on faces. On the plane it factors as row and column gauges by path propagation around elementary faces. Under either period the row gauge changes by a constant and the column gauge by its inverse, by connectedness and periodicity. The constants have modulus one, so in the Bloch determinant this only shifts the quasi-momentum by a fixed vector and multiplies by a nonzero gauge factor. Neither affects the number or simplicity of zeros.

For physical wavevector $(p,q)$ the multiplier on white plane waves is

$$
 e^{\tau+ip}+e^{-\tau-ip}+2i\cos q
 =2\cosh\tau\cos p+2i(\sinh\tau\sin p+\cos q).
$$

For a fixed cell character take all solutions of $(mp,mq)$ equal to that character modulo $2\pi$, identifying pairs differing by $(\pi,\pi)$. They give orthogonal bases on each colour class, since the sum of a character on either parity sublattice vanishes unless its frequency is $0$ or $(\pi,\pi)$ modulo $2\pi$. Thus the determinant is, locally up to a smooth nonvanishing factor, the product of these multipliers, one per pair. A zero has $p=\pi/2$ modulo this identification and $q=\pm(\pi/2+\pi/(2m))$ modulo $2\pi$. Both are simple since $\sin p$ and $\sin q$ are nonzero. Their second cell phases differ by $m\pi+\pi$, nonzero modulo $2\pi$ for even $m$. This verifies Assumption 1. The example works for every even $m\ge4$ with sufficiently small fixed $\lambda>0$ and avoids an appeal to any exact planar representation of the perturbed model.

## 9. Exact asymptotic error of the best linear predictor

Here is a stronger conclusion about the possible loss in (3). It uses only plane second-order information and local moves. We may have to decrease the allowed positive upper bound on $\lambda$, depending on the fixed weights.

Let $H_\epsilon(f)$ be the same integrated height as in §1, with the boundary anchor and with its **plane** mean subtracted. Let $\Pi_\epsilon$ be orthogonal projection in plane $L^2$ onto the real linear span of the centered occupations of **every** crossing bond in $b$. Coefficients may depend arbitrarily on the mesh. Put $U_\epsilon(f)=(I-\Pi_\epsilon)H_\epsilon(f)$.

**Theorem 4.** For every $D$ and bounded $f$ as in §1,

$$
 \lim_{\epsilon\to0} E_P U_\epsilon(f)^2=Q_D(f),\qquad
 \|U_\epsilon(f)-R_{D,\epsilon}(f)\|_2\longrightarrow0 .
 \tag{23}
$$

In particular, the linearly corrected variables using the *optimal* regression converge jointly under $P$ to the Dirichlet Gaussian vector. The exact fixed-boundary variance decomposition is

$$
 \overline C_\epsilon(f)
 = E_P U_\epsilon(f)^2
 -\|E_P[H_\epsilon(f)\mid b]-\Pi_\epsilon H_\epsilon(f)\|_2^2 .
 \tag{24}
$$

Thus any persistent variance deficit is entirely beyond linear regression, even using the microscopic boundary detail. Criterion (6) is equivalently the vanishing of this nonlinear improvement for just the unit-square average. This is distinct from assuming the conditional mean is linear.

### 9.1. Local variance bound

For sufficiently small $\lambda$, each type of elementary square of the underlying grid has positive probability of being flippable under $P$. A flippable square has its four vertices matched around its perimeter by a pair of opposite edges. We prove this fact in §10. For a finite mass-zero combination of centered corridor heights with coefficients $a_z$ on distinct microscopic faces, it implies

$$
 \operatorname{Var}_P\Big(\sum_z a_z h(z)\Big)\ \ge\ c_0\sum_z |a_z|^2,\qquad c_0>0.
 \tag{25}
$$

Partition the faces into four parity classes by their microscopic coordinates. Within one class the squares have disjoint vertices. Condition on all edges except the perimeter edges of the selected squares in that class. This factors the remaining law over the squares by the same finite resampling argument as in §2. On each flippable square the two probabilities are proportional to the two products of edge weights and bounded away from zero uniformly over the finitely many types. A flip changes the planar flow by a unit circulation on that square, hence changes only its own height by one up to an additive constant, also when restricted to corridor paths. The constant cancels. Taking expectations of conditional variances and choosing the class with largest sum of squares proves (25). Dependence between the events of being flippable does not matter.

There is also a lower bound for the original finite-domain covariance,
$\liminf_{\epsilon\downarrow0}\epsilon^{-2}\overline C_\epsilon(f)\ge c_0\int_D f^2$.
Use just the corner squares at distance at least $3\epsilon$ from the boundary of the polygon. They are disjoint, and conditioning on everything except their perimeters includes the cut information. Hence their expected conditional variance contribution lower bounds $\overline C_\epsilon(f)$ by $c_0$ times the sum of squared pixel weights there. After division by $\epsilon^2$ that sum converges to $\int_D f^2$, since pixel averages converge in $L^2$ by continuous approximation and the discarded strip has vanishing area. This lower bound is microscopic and does not prove (6).

### 9.2. The low-frequency statement used in the lower bound

Write $D_j(n)$ for the centered corner increment $h(\eta_{n+e_j})-h(\eta_n)$ in cell units. Include in the stationary vector also the finitely many centered differences $E_l(n)$ from a corner to an intermediate corridor face on one of its two positive sides. These are all finite linear combinations of centered edge occupations. Use Fourier convention $\widehat a(k)=\sum_n a_n e^{-ik\cdot n}$ and normalized torus integration $dk/(2\pi)^2$. Near zero the spectral matrix has a bounded density. If $M(k)$ is its two-by-two corner-gradient block and $d_j(k)=e^{ik_j}-1$, then for $0<|k|<\kappa$,

$$
 S(k)=\frac{\operatorname{tr} M(k)}{\sum_j |d_j(k)|^2},
 \qquad S(k)=\frac{1+o(1)}{k^{\mathsf T} A k}
 \quad(k\to0),
 \tag{26}
$$

with uniform angular error. The spectral variance on this ball of a finite mass-zero corner combination $a$ is the integral of $|\widehat a|^2 S$. Indeed the curl-free relation forces the gradient vector in each spectral fiber off zero to be a common scalar times the difference multipliers (or their conjugates with the opposite phase convention). Their squared lengths sum to the denominator, and telescoping along paths gives the assertion. Equivalently, use stationary translates of the variables in their closed linear span in $L^2$, with translation acting as multiplication by $e^{-ik\cdot n}$, in which case the multipliers are $\overline d_j$. We use only positivity and restriction to a frequency ball of this spectral representation. These also follow by testing the matrix of Fourier transforms of covariances on trigonometric polynomials, where positivity is variance positivity. Positive scalar distributions on the torus are measures, and polarization gives the matrix measure.

We justify the uniform assertion, since weak convergence of rescaled fields by itself would not give (26). From [GRT, (2.2)], every covariance sequence here is a sum, modulo an absolutely summable remainder, of smooth angular functions homogeneous of degree $-2$ with zero angular mean, and oscillatory terms with nonzero frequencies modulo $2\pi$ and smooth amplitudes homogeneous of degree $-2\nu$. All representations concern nonzero displacement. Finite shifts change the phases by constants and the amplitudes by summable errors, as $2\nu>1$ and the error exponent in (2.2) is greater than two for small coupling. The zero mean follows from the form $1/(\beta x_1-\alpha x_2)^2$. Its integral on the unit circle is twice $\int_{\mathbb R}(\beta-\alpha t)^{-2}\,dt=0$ by $t=\tan\theta$ and the nonreal ratio. The frequencies $2p_\omega$ stay away from zero modulo periods by distinct opposite simple zeros and continuity.

Here are details of the Fourier limit for those tails. Take a smooth radial partition into dyadic annuli of radii $R=2^j\ge1$, allowing a finitely supported adjustment. The Fourier sum for one shell of degree $-p$ at frequency $k$ obeys

$$
 C_N R^{2-p}(1+R\,\operatorname{dist}(k,2\pi\mathbb Z^2))^{-N}
$$

as an upper bound in absolute value, by summing finite differences $N$ times in a largest reduced coordinate (each difference costs $O(R^{-1})$ relative to amplitude). This gives uniform convergence near zero for the shifted frequencies. For the nonoscillating degree $-2$ sum, each shell at zero is $O(R^{-1})$ by comparison with its zero integral, using the first derivative bound on unit squares. At $k=t\omega$, $|\omega|=1$, shells $R\le\delta/t$ differ in total from their values at zero by $O(\delta)$ by the phase difference. Shells $R\ge M/t$ contribute $O(M^{-1})$. The intervening shells can be replaced by their integrals with total error tending to zero for fixed $\delta,M$, since each quadrature error is $O(R^{-1}+t)$ there. The continuous sum after rescaling $x\mapsto tx$ tends, as $\delta\downarrow0$, $M\uparrow\infty$, to the homogeneous Fourier integral at $\omega$ with radial cutoffs. The small and large omitted integrals are uniformly $O(\delta)$ and $O(M^{-1})$ by the same cancellation and integration by parts. Thus the angular limit is continuous and uniform, with the summable zero-frequency shell values contributing a constant. The partial sums are uniformly bounded near zero by these estimates (split at $R=1/t$), so the distributional transform has no additional singular part there.

To identify the limit let $\psi$ be real smooth and compactly supported in the plane. Sum the variances of $\epsilon\sum_n\psi(\epsilon n)D_j(n)$ over $j=1,2$. By summation by parts these are mass-zero corner combinations with coefficients
$\epsilon[\psi(\epsilon(n-e_j))-\psi(\epsilon n)]$.
Replacing them by pixel weights of $-\partial_j\psi$ costs $O(\epsilon)$ in total variation, hence $o(1)$ in plane $L^2$ by (2.6) of [GRT]. Formula (8) and Fourier transformation of the fundamental solution give limiting sum

$$
 \int_{\mathbb R^2}|\widehat\psi(\xi)|^2
 \frac{|\xi|^2}{\xi^{\mathsf T}A\xi}\,\frac{d\xi}{(2\pi)^2}.
$$

Here the continuum transform uses the same negative exponential. More explicitly the kernel for the summed derivative pairings is $-\Delta K$. Its transform is the displayed multiplier away from zero by $LK=\delta_0$. The distribution $-\Delta K$ is homogeneous of degree $-2$ since scaling $K$ adds only a constant. Its transform therefore has degree zero, which rules out an extra point-supported term (derivatives of the delta have degrees at most $-2$). The same sum computed spectrally gives this integral with the fraction replaced by the angular limit of $\operatorname{tr}M$ in direction $\xi$. Indeed $\epsilon^2\sum_n\psi(\epsilon n)e^{-ik\cdot n}$ at $k=\epsilon\xi$ tends to $\widehat\psi(\xi)$ and is bounded in the fundamental zone by $C_N(1+|k|/\epsilon)^{-N}$ by finite differences. Outside a fixed ball the finite spectral mass thus contributes $o(1)$ even with the prefactor $\epsilon^{-2}$. Both angular functions are continuous and even. Testing with a fixed real nonzero bump times $\cos(R\omega\cdot x)$ and letting $R$ tend to infinity identifies them direction by direction, since the two translated Fourier packets separate. This proves (26).

### 9.3. Variational lower bound

The boundary correction in §3 belongs to the regression space because every boundary height relative to the anchor is a linear combination of crossing occupations plus a constant. Hence $E U_\epsilon^2\le E R_{D,\epsilon}^2=Q_D(f)+o(1)$. Conversely each centered crossing occupation is a signed difference of two consecutive centered boundary heights. Thus $U_\epsilon$ itself is a mass-zero combination of centered microscopic heights, with the original pixel coefficients in the bulk and arbitrary corrections only on the boundary. Its coefficient vector has bounded $\ell^2$ norm by (25).

Replace each intermediate boundary height by its adjacent cell corner plus the corresponding difference $E_l$. This writes $U_\epsilon$ as a corner combination $a$ of total mass zero plus an intermediate-difference combination $b'$ (here $b'$ denotes coefficients). Both $\ell^2$ norms remain bounded by finite local multiplicity. Moreover $b'$ has $O(\epsilon^{-1})$ entries, since all boundary sites lie in an $O(\epsilon)$ strip of a bounded convex domain. In particular $|\widehat b'|\le C\epsilon^{-1/2}$.

For $\phi\in C_c^\infty(D)$ use $\phi_\epsilon(n)=\phi(\epsilon n)$. All the boundary coefficients drop out, so

$$
 \sum_n a_n\phi_\epsilon(n)\ \longrightarrow\ \int_D f\phi .
$$

In the Fourier inner product restrict first to $|k|\le\epsilon^{3/4}$. The contribution from outside this ball tends to zero, since $\|\widehat a\|_2$ is bounded and the Fourier tail norm of $\phi_\epsilon$ there is $o(1)$ by the rapid decay estimate above with the prefactor $\epsilon^{-2}$. Inside the ball the spectral norm of the $b'$ combination is $O(\epsilon^{1/4})$ by the bounded matrix density and the estimate on $\widehat b'$. Thus by the triangle inequality the spectral norm of the corner combination there is at most $\|U_\epsilon\|_2+o(1)$. Cauchy–Schwarz with weights $S$ and $S^{-1}$ gives

$$
 \left|\int_D f\phi\right|
 \le \liminf_{\epsilon\to0}\|U_\epsilon\|_2
 \left(\int_D \nabla\phi\cdot A\nabla\phi\right)^{1/2}.
$$

Indeed the integral of $|\widehat{\phi_\epsilon}|^2/S$ over this ball tends to the displayed Dirichlet energy by (26), rescaling $k=\epsilon\xi$, rapid decay and Parseval. Take the supremum over tests of unit Dirichlet norm, using density, to obtain the lower bound $\sqrt{Q_D(f)}$. Orthogonality gives $\|R_{D,\epsilon}-U_\epsilon\|_2^2=E R_{D,\epsilon}^2-E U_\epsilon^2$ and proves (23). Nested orthogonal projections onto the linear space and onto all functions of the cut give (24).

## 10. Positivity of the local moves used in §9

We give the details to avoid assuming analyticity of arbitrary local probabilities through the interacting limit. All entropies and log weights below are per cell unless a block size is indicated.

### 10.1. A planar pressure gap

Let $p_0$ be the limiting planar log partition function per cell of the tori, the torus mean of $\log|\det M|$ by [GRT, (3.7)–(3.9)]. In this subsection $M$ denotes their planar Bloch matrix. For each pair of perpendicular cardinal directions $d,e$ let $w_{de}$ be the maximum log weight of a matching of the one-cell torus using only directions $d,e$ from black. We claim

$$
 p_0>\max_{d,e} w_{de}.
 \tag{27}
$$

Relabel axes to take the chosen directions east and north. Use phase variables $z,w$ for cell translations, inverting the phase convention if needed. Each term of the determinant is a signed weighted matching monomial whose exponents are the total microscopic displacements from black to white divided by $m$. Indeed the sums of the representative black and white coordinates in the cell are equal. Substitute $z=st,w=t$, preserving normalized angular measure. The largest power of $t$ is $m/2$ and consists exactly of east/north matchings. On the one-cell torus the union of east and north edges splits into $m/2$ alternating cycles, each with $m$ black sites (the black step is $(1,-1)$). A matching in this subgraph chooses one of the two directions on each cycle. Its determinant sign and edge phases factor over the disjoint cycle switches relative to the all-north matching. Thus the leading coefficient $a(s)$ is a constant phase times a product of binomials $D_i+C_i s$ whose coefficient moduli are the two products of weights on cycle $i$. The circle mean of $\log|a|$ is $\sum_i\log\max(|C_i|,|D_i|)=w_{de}$ by the elementary circle mean of $\log|s-z_0|$.

For almost every $s$ on the circle the mean in $t$ of the log modulus of the Laurent polynomial is $\log|a(s)|$ plus the sum of $\log^+|t_j(s)|$ over its roots after clearing negative powers. This follows from the same circle mean. There is a strictly positive contribution on an arc. At a simple torus zero in the sense of [GRT, Assumption 1 and (3.11)–(3.15)], the two angular derivatives are real-linearly independent. The derivative in $t$ is nonzero, so a local root continues as the angle of $s$ varies. If its velocity were tangent to the unit circle the two angular derivatives would be dependent. The root therefore goes outside the circle on one side. Zeros of the leading coefficient exclude only finitely many angles. This proves (27) for each choice, with no estimate uniform in the weights required.

### 10.2. Small-weight limits have some interior slopes

Suppose a sequence of positive parameters tends to zero and pass to a subsequence along which the plane laws converge on cylinder events to $P_*$. Encode the matching by the finite vector of choices at black sites of each cell. The number of options per cell is bounded by a fixed constant. The torus Gibbs entropy identity gives

$$
 \frac{\log Z_{L,\lambda}}{L^2}
 =\frac{\operatorname{Ent}(P_{L,\lambda})}{L^2}
  + E_{L,\lambda} W +(\log\lambda) E_{L,\lambda} N ,
$$

where $W$ counts the sum of log base weights at black sites in one cell (including $\log\widetilde t_e$ on extra bonds) and $N$ counts its extra dimers. The left side dominates the planar pressure at the same size. The first two terms on the right are bounded above uniformly, so $E_P N=O(1/|\log\lambda|)$ after the torus limit. Thus $P_*$ is planar. For any fixed integer $j$ take torus sides divisible by $j$, bound the entropy by the sum of its $j$-by-$j$ cell block entropies and drop the nonpositive last term. Passing first to the plane, then to $P_*$, gives

$$
 p_0\le j^{-2}\operatorname{Ent}_{P_*}(\text{one }j\text{-by-}j\text{ block})+E_{P_*}W .
 \tag{28}
$$

The planar law $P_*$ has the planar finite resampling property. For a fixed vertex set and cut, whenever a planar completion exists the finite conditional weights converge to the planar ones. The other cut patterns without planar completion have probability zero in the planar limiting matching. Pass the resampling identity on cylinder events as in §2.

Here are details of the slope argument for this possibly nonergodic law. Decompose by translations through whole cells. In an ergodic component let $p_E,p_W,p_N,p_S$ denote the mean fractions of black sites matched in each direction, averaged within a cell. The microscopic height slope is

$$
 s=\tfrac12(p_S-p_N,\,p_E-p_W).
$$

For the first coordinate sum signed increments along a horizontal period and average over the possible row offsets. The expected period increments agree by path independence and periodicity, the reference quarters cancel, and white on the southern end contributes positively. The second coordinate follows by the same argument with white on the eastern end. In particular $\|s\|_1\le1/2$, with equality only for choices limited to a perpendicular pair, allowing one direction to be absent.

If almost every component has equality, almost surely one of the four pairs suffices throughout the plane, by nonnegativity of the disallowed counts. For a fixed pair, each bi-infinite alternating line makes one binary choice along its whole length. Only $O(mj)$ lines meet a block, so the entropy term in (28) tends to zero after division by $j^2$, also for a mixture over four pairs. The expected log weight per cell on a given pair is at most $w_{de}$. Indeed the choices have equal marginal probability along each alternating line, and parallel lines related by a period translation have the same marginals in the component. Summing in the cell gives a convex combination of the two log products separately on each torus cycle. This contradicts (27)–(28). Consequently a positive fraction of the ergodic decomposition satisfies $\|s\|_1<1/2$.

### 10.3. Patching a flippable face

For clarity we verify the local implication of the last strict inequality. In a planar ergodic component the anchored microscopic height satisfies

$$
 h(x)-h(0)=s\cdot x+o(\|x\|_\infty)
$$

almost surely as the face displacement tends to infinity. To see this, use the one-dimensional ergodic theorem for repeated increments along each nonzero period vector. The limiting slope along that vector is invariant under all period translations, since changing the origin changes the total increment by a bounded amount. Ergodicity of the full period group thus makes each limit the mean. A finite net of rational directions and the bounded increments give the uniform assertion, first in large annuli and then for all displacements. The plane heights here are defined on all faces.

For a directed nearest dual step $x\to y$ write $c(x,y)$ for the largest allowed height increment, $3/4$ or $1/4$ according to sign. Heights with the prescribed residues modulo one are exactly the functions satisfying all inequalities $h(y)\le h(x)+c(x,y)$. Indeed the reverse bound leaves just the two legal increments, and telescoping about a primal vertex forces exactly one occupied incident bond. The residues are fixed by the signs and one anchor. Write $d(x,y)$ for shortest directed path cost with these positive edge costs. It obeys

$$
 d(x,y)\ge \tfrac12\|x-y\|_\infty-C ,
$$

since each of the four constant-direction matchings has an affine height with slope one of the four extreme vectors plus a bounded periodic offset, and each such height difference is bounded above by $d$. For any prescribed subset with pairwise compatible values $h_0(y)-h_0(x)\le d(x,y)$ and correct residues, the extension
$\inf_x[h_0(x)+d(x,y)]$ over prescribed points agrees there and satisfies the step inequalities by the triangle inequality. It is finite by comparison to any fixed prescribed point using the pairwise bounds, and has the correct residue because every path cost has the same residue for given endpoints.

Take a fixed target face. Prescribe values on it and its four neighbors from a planar matching flippable there (for instance align a horizontal pairing on both rows). Shift all those values by one common constant to match the original residue at the target, taking the target value equal to the original one. Keep the original values outside a sufficiently large box. In a component with $\|s\|_1<1/2$, the strict slope gap, uniform height estimate and lower bound for $d$ give compatibility in both directions between the fixed patch and every exterior site for all sufficiently large boxes. Hence a finite modification producing the flip exists. Some fixed finite box works with positive $P_*$ probability by a countable union. For a slightly larger vertex box the modification keeps the crossing bonds unchanged. By the planar resampling property and strictly positive planar weights, flippability at the target has positive $P_*$ probability. This argument uses resampling for $P_*$ itself, without needing it separately for its components.

Every possible subsequential limit has this positivity. Since flippability is a cylinder event and there are finitely many face types modulo cell translations, it holds for all types for all sufficiently small positive $\lambda$. At $\lambda=0$ the same proof starts from (28) for the planar torus limit. This proves the local input to (25).

## 11. Context and checks

- [PC] [Physics Commons, PC-12298](https://openrsi.foundation/openrsi-physics/commons/p/PC-012298/) asks about finite regions and the thermodynamic covariance. The boundary marginal here is a restriction on the result. The centered field inside each summand of $\overline C_\epsilon$ uses the finite matching law with that cut held fixed.
- [G] A. Giuliani, [Scaling limits and universality of Ising and dimer models](https://arxiv.org/pdf/2110.09372v2), (3.5)–(3.8) and §5.2, Open Problems 4 and 6. The finite-domain proposal allows a choice of approximations. The profile result here covers affine slopes realized by the plane laws, under the liquid-slope qualification in §1.
- [GRT] A. Giuliani, B. Renzi and F. L. Toninelli, [Weakly non-planar dimers](https://arxiv.org/pdf/2207.10428v2). The plane law, edge asymptotic, corner increment asymptotic and higher-cumulant input are theirs. The boundary correction, finite-volume estimates, regression limit and criterion here take that plane input as given.
- [AHHLM] E. Averous, H. Duminil-Copin, T. He, P. Lammers and I. Manolescu, [Conformal invariance of the six-vertex model's height function](https://arxiv.org/pdf/2610.07454v1), Theorem 1.4 and §§2.1–2.3. They prove a finite-domain result for six-vertex weights and specified boundary arcs. Their one-sided reflection argument motivates §8. We use the exact two-cut product structure for dimers, with an averaged prediction bound. No six-vertex mixing or percolation estimate is transferred to the present graph.
- [KOS] R. Kenyon, A. Okounkov and S. Sheffield, [Dimers and Amoebae](https://arxiv.org/pdf/math-ph/0311005), §§3–4, for planar pressure and slope background. Section 10 proves the particular pressure gap used here directly from the planar torus formula. The perturbed model is outside the planar spectral argument.

The proof uses no numerical estimates of critical exponents or of a surface tension. For an independent finite algebra check see [check.py](check.py) and the reproduction notes in [README.md](README.md). In particular, equality of linear and unrestricted predictions is unsafe as a finite-size shortcut.
