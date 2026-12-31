# A two-candidate bound near balls for one plane wave

## 1. Results

We use [PC-91502](https://openrsi.foundation/openrsi-physics/commons/p/PC-091502/) in both dimensions $d=2,3$. Each comparison uses one plane wave, one $k>0$, one incident unit vector $e$, and the same positive $q,\lambda$ with $(q,\lambda)\ne(1,1)$. The data are the **complex** far field in all observation directions, common and not identically zero. The domains are bounded, strictly convex and real analytic. We impose neither nesting nor axial symmetry.

Use units of $(k\sqrt q)^{-1}$. The exterior wave number is $\epsilon=q^{-1/2}$, the interior wave number is $1$, and the incident field is $\exp(i\epsilon e\cdot x)$. Use the same outward normal in

$$
 u=v,\qquad \partial_\nu u=\lambda\partial_\nu v .
$$

A common translation and rotation preserve equality and nonvanishing of the patterns (translation multiplies all three by the same phase function). The scale change multiplies all by the same nonzero far-field factor. We can therefore fix the axis even for sequences of experiments.

Write $p=d-2$, $m=d-1$, $\eta=\lambda-1$, and

$$
 b_n=J_n\ (d=2),\quad b_n=j_n\ (d=3),\qquad
 d_n(s)=s b_n'(s)/b_n(s),\quad \mu_n(s)=n+p+\lambda d_n(s).
$$

Call $s>0$ regular if $b_n(s)\ne0$ and $\mu_n(s)\ne0$ for every $n\ge0$, as in [Wu and Yang II, v2](https://arxiv.org/html/2612.38270v2) (WY), (2.6). For regular radii define

$$
 F_s=1/\mu_0(s),\quad X_s=ds/\mu_1(s),\qquad
 A(s)=\begin{cases}\log s-F_s&d=2,\\ s(F_s-1)&d=3,\end{cases}
 \quad C(s)=s^{d-1}(X_s-s).
$$

Here $F_s$ denotes a static trace, distinct from the physical far field. For $\lambda\ne1$ call a regular radius **admissible for the local test** if there is no integer $n\ge0$ satisfying **both**

$$
 \eta d_0(s)d_n(s)=s^2,\qquad
 \eta d_1(s)d_{n+1}(s)=s^2-\frac{\eta}{\lambda}(n+m). \tag{1}
$$

For $\lambda=1$ every regular radius passes. This is a sufficient condition. The first equality alone has only finitely many candidate orders at a fixed regular radius since $d_0\ne0$ and $d_n=n+O_s(1/n)$.

**Theorem 1 (positive-frequency exclusion).** Fix $\lambda>0$. Consider sequences of equal-data pairs or triples with $q\to\infty$. Unless stated otherwise, convergence to a ball means Hausdorff convergence of the scaled closures for $\lambda=1$. For $\lambda\ne1$ use convergence of radial graphs in $C^{1,\alpha}$ for any fixed $0<\alpha<1$.

1. Two distinct equal-data bodies cannot both converge to the same regular ball passing the local test.
2. Suppose two bodies tend to balls of **different** regular radii $r,R$ passing that test. Assume $\lambda\ge1$ or $C(r)\le0$. A third distinct body cannot tend to **any** ball of finite positive radius, even with center unspecified. Its limiting radius need not be regular. For a limiting ball different from both given balls, Hausdorff convergence alone suffices for all $\lambda$.
3. Consequently for $\lambda=1$ and any compact set of regular radii in $(0,\infty)$ there are $\delta>0$ and $Q$ such that for $q>Q$ at most two candidates for any one pattern lie within Hausdorff distance $\delta$ of balls with radii in the set. Centers are unrestricted. For $\lambda\ne1$ the same holds with radial $C^{1,\alpha}$ distance if all radii pass the test and either $\lambda>1$ or all have $C\le0$.

**Theorem 2 (the reference pairs of WY).** For each fixed $\lambda>0$, both radii of the regular matched pairs in the sufficiently large arrays of WY §5.1 pass the local test. More precisely, fix such a pair $r,R$ and a compact interval $J\subset(0,\infty)$. There exist $\delta>0$ and $Q$ with the following property. For $q>Q$, if two realizations lie within $\delta$ of the two reference balls, no third distinct realization can lie within $\delta$ of any ball of radius in $J$. Use the same distances as in Theorem 1. This includes the local branch of WY Theorem 4.6 near $(\tau,\epsilon)=(0,0)$. Their construction, taken as stated, attains two. The uniformity here is for a fixed pair, with no assertion of a uniform neighborhood as the array size tends to infinity.

These results leave the unrestricted existence problem open. [Two additional finite-frequency bounds](bounds.md) apply without convergence to balls.

## 2. Exterior equality and the two limiting fields

Here and below $U$ denotes the glued total field. Pressure continuity places it locally in $H^1$. In scaled variables its weak equation is

$$
 \nabla\cdot(a_D\nabla U)+b_D U=0,\qquad
 (a_D,b_D)=
 \begin{cases}(\lambda,\lambda)&x\in D,\\ (1,\epsilon^2)&x\notin\overline D.\end{cases} \tag{2}
$$

This follows by adding the two Green identities with opposite **integration** normals. In particular the coefficient of the interior mass is $\lambda$.

By Rellich uniqueness and continuation, equal patterns give identical exterior total fields off the union of each pair of closed bodies. That open complement is connected. At any point off both convex sets the two strict separating inequalities give a ray to infinity (choose a nonzero direction having nonnegative scalar product with both separating normals). Moreover the two closures must meet. Otherwise the two exterior scattered fields glue to a global outgoing Helmholtz solution, hence zero. This last argument uses the nonzero-data requirement.

We give details of the limiting step since restricting the argument to the symmetries or analytic norms of the constructed branch could miss competitors. Assume one body converges to a regular ball centered at zero. Work inside a large fixed ball $B_T$ containing all the bodies with room to spare. Put $P=e\cdot\omega$, $\omega=x/|x|$, and let $\Pi_0$ be spherical averaging. On the outer sphere let $N$ be the exterior outgoing operator taking traces to $T\partial_r$ traces. Replace its constant eigenvalue $N_0$ by $-p$ to get $\widetilde N$. The static operator $\mathcal N$ has eigenvalues $-(n+p)$.

We use the scalar Hankel estimates of WY (3.6)–(3.7) and the normalization in Lemma 3.7. The compactness argument here allows perturbations with no symmetry. On every harmonic of degree $n$ the multiplier is the same. At $z=\epsilon T$,

$$
 N_0\sim-1/|\log\epsilon|\ (d=2),\qquad N_0=-1+iz\ (d=3),
 \qquad
 \|\widetilde N-\mathcal N\|_{L^2\to L^2}=O(\epsilon^2(1+|\log\epsilon|)).
$$

Indeed the nonconstant errors satisfy $Q_1=-z^2/N_0$ and $Q_{n+1}=z^2/(2n+p-Q_n)$. These bounds therefore apply to the full harmonic basis.

On the reference sequence the problem (2) with boundary operator $T\partial_r-\widetilde N$ has uniformly bounded inverse from variational data in $(H^1(B_T))^*$ to $H^1(B_T)$. To see this, the form is

$$
 \int_{B_T}(a_D\nabla U\cdot\nabla\bar V-b_D U\bar V)
 -T^{-1}\int_{\partial B_T}(\widetilde N U)\bar V .
$$

The static principal boundary term is nonnegative. Adding a fixed large mass gives coercivity for small $\epsilon$ by the trace inequality, hence the original problem is Fredholm of index zero. If uniform invertibility failed, a normalized approximate null sequence would have a weak $H^1$ limit, strong in volume and boundary $L^2$. Indicators converge almost everywhere, so the weak equations pass to the limit by testing first against fixed functions. The limiting homogeneous problem has zero solution by separation on the ball, since matching each decaying exterior mode (constant for the planar mean) to the regular interior mode gives $\mu_n\ne0$. Testing with the sequence itself then forces its gradients to zero, a contradiction. This also proves convergence for converging data, strongly in $H^1$ by inserting the fixed limit in the varying forms and estimating the residual.

For clarity we reproduce the scalar normalization of WY (3.11)–(3.13). Set $f=(T\partial_r-N)\exp(i\epsilon e\cdot x)$ on the sphere and $\Delta_0=N_0+p$. Let $V_0,V_1$ solve the modified problems with right sides $1,(f-\Pi_0 f)/(i\epsilon)$, respectively. These data tend to $1,dTP$ by Taylor expansion, and $\Pi_0 f=-N_0+O(\epsilon^2)$. Then

$$
 U=\gamma V_0+i\epsilon V_1,\qquad
 \gamma=\frac{\Pi_0 f+i\epsilon\Delta_0\Pi_0 V_1}
 {1-\Delta_0\Pi_0 V_0},\qquad \beta=1/\gamma .
$$

Restoring the outer constant mode verifies this formula. In particular $\gamma=\Pi_0(T\partial_r+p)U$ is **common** to all candidates, $\beta\to1$ in space dimension three and $\beta/|\log\epsilon|\to1$ in dimension two. Subtracting the conjugate problem gives $\|\operatorname{Im}V_0\|_{H^1}=O(\epsilon^2(1+|\log\epsilon|))$. In fact $\beta U=V_0+i\epsilon\beta V_1$, $\epsilon|\beta|\to0$ and $\operatorname{Im}\beta/\operatorname{Re}\beta\to0$. Thus

$$
 E_0=\operatorname{Re}(\beta U),\qquad
 E_1=\operatorname{Im}(\beta U)/(\epsilon\operatorname{Re}\beta)
$$

converge to the real static solutions with the two indicated boundary data. Both are drawn from the **same** complex experiment. No second incident wave has been prescribed.

On the reference ball of radius $s$ their limiting exterior parts are

$$
 H_0(r)=
 \begin{cases}\log r-A(s)&d=2,\\ 1+A(s)/r&d=3,\end{cases}
 \qquad H_1(r,\omega)=(r+C(s)/r^{d-1})P . \tag{3}
$$

Their traces are $F_s,X_sP$. Substitution of interior radial factors $b_j(r)/b_j(s)$ in pressure and flux yields exactly these formulas (WY Lemma 2.1). In dimension three $A(s)\ne0$ since $b_1(s)\ne0$.

**Transfer to a possibly resonant competitor.** Suppose another body tends to a ball. Each of its two real normalized fields agrees with the reference on a fixed outer collar. These fields are bounded in $H^1(B_T)$. Otherwise divide a divergent subsequence by its norm. A weak limit solves the static transmission equation and vanishes on the collar, hence in the whole exterior of the limiting ball and then inside by zero Cauchy data. The normalized sequence tends to zero in $L^2$. Testing (2) with the field times a cutoff equal to one away from the collar forces the remaining gradients to zero as well. This contradicts normalization. Consequently each weak limit has exterior given by continuation of (3) and solves the two transmission conditions. This argument requires no spectral assumption on the second ball.

Its center must be zero. If the singularity of $H_0$ is outside the closed ball or on its surface, continuation from the collar contradicts local regularity or finite exterior energy. If it lies inside but off center, expanding $H_0$ about the new center gives nonzero decaying harmonics of arbitrarily high order. This follows from the logarithm series in dimension two and the Legendre generating function in dimension three. For every sufficiently large $n$, $b_n$ is nonzero at the new radius and $d_n=n+O(1/n)$ by the regular Bessel series (WY (2.4)). Such a mode cannot satisfy $-(n+p)=\lambda d_n$. This proves the center assertion.

**Regularity used below.** For $\lambda=1$ convergence of the normalized fields is locally uniform, even in $C^1$, near the limiting interface. Indeed (2) has bounded mass and constant leading coefficient, so local $W^{2,6}$ estimates follow from the $H^1$ bound in $d\le3$. For $\lambda\ne1$ and converging $C^{1,\alpha}$ graphs, values and first derivatives converge uniformly up to the interface on each respective side, in coordinates following the graph, when the limiting ball is regular. Here are details to specify the uniformity. Map the fixed sphere to each graph by adding its radial offset times a fixed smooth radial cutoff in a collar. These maps converge to the identity in $C^{1,\alpha}$. Cut the solution off to zero near $\partial B_T$ in a region with uniform interior smooth estimates. On the fixed partition the pulled-back leading matrices are uniformly elliptic with bounded piecewise $C^{0,\alpha}$ norms, and the right side is bounded in $L^6$ by Sobolev embedding and the cutoff estimates. Write this right side as a divergence using the gradient of its Newton potential after zero extension, uniformly $C^{0,\alpha'}$ for $0<\alpha'<\min(\alpha,1/2)$ by local $W^{2,6}$ estimates. This vector field is continuous across the interface. Apply [Dong, Theorem 1.2](https://arxiv.org/pdf/2004.09365) on the fixed partition with zero flux jump. Compactness and uniqueness of the limit give the asserted one-sided convergence.

## 3. Counting the possible radii

Let $A,C$ come from the reference. For any other limiting concentric ball of radius $s$ put $x=s^d$, $F=H_0(s)$ and $Y=sH_0'(s)=1-pF\ne0$. The nonzero flux of the mean forces $b_1(s)\ne0$ since $b_0'=-b_1$. Thus $C\ne-x$ (the dipole cannot have both zero trace and zero derivative). Even if $b_0(s)=0$, eliminating the interior mean amplitude gives $b_0(s)/b_1(s)=-\lambda sF/Y$. Using $d_1=s b_0/b_1-m$ in the dipole equation gives

$$
 \frac{dx}{x+C}=\mu_1(s)=a-\lambda^2s^2 F/Y,\qquad a=m(1-\lambda).
$$

Equivalently each radius is on one level of

$$
 L(x)=\frac d{x+C}-\frac a{x}+\lambda^2 H(x),\qquad
 H(x)=\begin{cases}\log s&d=2,\\-1/s&d=3.\end{cases} \tag{4}
$$

The level is $\lambda^2 A$ in dimension two and $\lambda^2/A$ in dimension three. Crucially,

$$
 x^2 L'(x)=g(s)=a+\lambda^2s^2/d-d\left(\frac{x}{x+C}\right)^2 . \tag{5}
$$

We show there are at most two **physical** radii for $C\le0$ or $\lambda\ge1$.

* If $C=0$ or $C=-M<0$ and $x>M$, $g$ is strictly increasing on that interval.
* For $C=-M<0$ and $x<M$ the dipole requires $\mu_1<0$, hence $s>d/2$. Indeed $b_1$ and $b_1'$ are positive up to $d/2$ by the first two terms of the alternating series. On $s>d/2$ we have $B=a+\lambda^2 s^2/d>0$ and $da+(d-1)\lambda^2 s^2/d>0$, using $(\lambda-1)/\lambda^2\le1/4$. Thus $s^{2d}/B$ is strictly increasing, by differentiation. So $d s^{2d}/((M-x)^2 B)$ is strictly increasing below the pole and $L'$ changes sign at most once there. A physical left radius also rules out every right radius at that level. Indeed $-a/x+\lambda^2H(x)$ is increasing from the left radius onward, and $d/(x-M)$ is negative on the left and positive on the right.
* Suppose $C>0$, $\lambda\ge1$. Put $t=x/(x+C)$. Differentiation gives $s g'(s)=2\lambda^2s^2/d-2d^2t^2(1-t)$. Hence $g$ is strictly increasing above $s_*=\sqrt{4d^3/27}/\lambda$. At **each physical radius** below or at $s_*$ we have $\mu_1(s)>\lambda s$, so $g(s)=a+(\lambda^2s^2-\mu_1^2)/d<0$. To see this, for $d=3$ we have $s_*\le2$ and $d_1>0$ up to 2. In $d=2$ we have $s_*<11/10$ and $d_1>1/4$ up to $11/10$. For explicit series checks normalize $b_1$ by its linear coefficient. In dimension two the normalized derivative is at least $1-3s^2/8$ and the normalized function is at most $s$. In dimension three the derivative is bounded below by $1-3s^2/10+5s^4/280-7s^6/15120$, decreasing and positive up to 2. These bounds follow from (2.4) of WY, with alternating decreasing tails.

  One more step is needed since negativity at isolated points does not imply monotonicity between them. In dimension three physical points in this lower range have $t=\mu_1/d>2/3$, and in dimension two $t>5/8$. In either case $t>2/3-2/(3d)$. Consequently $t^2(1-t)/s^2$ is strictly decreasing from the **first** such point onward, since its logarithmic derivative in $\log s$ is $2d-2-3dt$. Thus $g'$ can only change from negative to positive after that point. Starting with $g<0$, there can be at most one subsequent zero of $g$. If all radii are above $s_*$, use strict increase there. Applying this argument to the smallest of any proposed three proves the claim.

Rolle's theorem now excludes three different radii. No truncation to two modes at positive frequency has been made. We still must exclude two distinct shapes approaching a single radius.

## 4. Coalescence at equal density

Suppose two different bodies tend to the same regular ball $B_s$, and $\lambda=1$. Denote their radial functions by $\rho_1,\rho_2$. They converge uniformly to $s$ with Lipschitz seminorms tending to zero. Indeed at any boundary point of a convex body between balls of radii $s\pm a$ the outward normal has scalar product at least $(s-a)/(s+a)$ with the radial unit vector. Use the radial graph normal formula. Write

$$
 \delta=\rho_1-\rho_2,\quad L=\|\delta\|_\infty,\quad
 b=\max(\rho_1,\rho_2),\quad \Omega=D_1\cup D_2 .
$$

Let $W$ be the difference of the normalized real monopole fields. It vanishes outside $\overline\Omega$. By (2),

$$
 (\Delta+1)W=-(1-\epsilon^2)\operatorname{sgn}(\delta)\, f
 \quad\text{on the open caps }D_1\triangle D_2,
 \tag{6}
$$

with zero right side elsewhere. Here $f$ is the corresponding normalized exterior total field of the body absent from that cap. It tends uniformly to $F_s\ne0$ there. The equation is distributional with no surface mass. Thus the source is orthogonal to every $H^1(\Omega)$ solution of $(\Delta+1)h=0$. Extend the test to a compactly supported $H^1$ function, use $W\in H^1_0(\Omega)$ and subtract the two weak identities.

Take the real Dirichlet solution $h$ with boundary values $\delta/\max(|\delta|,L^{d+1})$ at $b(\omega)\omega$. For small $L>0$ this has uniformly bounded absolute value throughout $\Omega$. Here and below the Dirichlet gap at 1 is uniform by inclusion between balls and min–max, since $b_n(s)\ne0$ for all $n$. To see the bound, first take the harmonic extension of the data, bounded by one. The zero-boundary correction has bounded $L^2$ norm by this gap and solves a Poisson equation with bounded $L^2$ right side. Its supremum is bounded by the Newton potential of the absolute right side (use a positive logarithmic kernel on a fixed surrounding ball in the plane), by comparison and local square integrability of the kernel.

We detail the boundary localization to handle differences of arbitrarily high angular order. On a ray with $|\delta(\omega)|\ge2L^{d+1}$, set $y=b(\omega)\omega$, $\sigma=\operatorname{sgn}\delta(\omega)$. For every fixed $M>2$ the boundary data equal $\sigma$ throughout $B_\ell(y)\cap\partial\Omega$, $\ell=M|\delta(\omega)|$, for all sufficiently advanced pairs. This follows from $\operatorname{Lip}\delta=o(1)$ and $b\ge s/2$. In this ball use coordinates $\xi=(x-y)/\ell$, $z=-\xi\cdot\omega$. In $\Omega$ we have $z\ge-o(1)$ uniformly, by the small slope of $b$ (the inward radial projection only helps). The harmonic polynomial

$$
 P_*(\xi)=d z+|\xi|^2-d z^2
$$

is nonnegative for $0\le z\le1$ and at least 1 there on $|\xi|=1$. Adding a uniform $o(1)$ constant gives the same lower bounds in the patch. Compare both signs of $h-\sigma$ with a fixed large multiple of this corrected polynomial plus $\|h\|_\infty\ell^2(1-|\xi|^2)/(2d)$, using $\Delta h=-h$. The comparison holds on both boundary pieces. The functions are continuous up to the boundary by the exterior cone condition and the Poisson representation as a continuous potential plus a harmonic function with continuous data. Along the cap segment $|\xi|\le1/M$, giving

$$
 |h-\sigma|\le O(1/M)+o(1).
$$

The constants in $O(1/M)$ are independent of $M$. On the remaining rays $|\delta|<2L^{d+1}$, the lost volume is $O(L^{d+1})$. We have $\int|\delta|\,d\omega\gtrsim L^d$ by the bounded Lipschitz constant on the $(d-1)$-sphere and the maximum $L$. The lost volume is negligible. With $M$ fixed sufficiently large, $\int_{D_1\triangle D_2}\operatorname{sgn}(\delta) f h$ has the strict sign of $F_s$, contradicting (6).

### Local consequence at fixed frequency

The same argument gives a **fixed-frequency local result** at $\lambda=1$. In the scaled variables, take any one smooth strictly convex reference body with $1$ off its interior Dirichlet spectrum and nowhere-zero boundary total pressure. For a fixed experiment the map is injective in a Hausdorff neighborhood within the convex class. Here are the changes. A common interior point supplies radial graphs converging in $C^1$ by convexity (every limiting support normal is the unique one at the limiting point, and radial transversality is uniform). The Dirichlet gap follows by sandwiching between dilates. For field convergence use the volume representation in [bounds.md](bounds.md) on a fixed enclosing ball. The volume operators on continuous functions converge in operator norm as the symmetric differences shrink, by uniform absolute continuity of the translated locally integrable kernel. They are compact by translation continuity in $L^1$. The reference homogeneous equation has only the zero solution by outgoing uniqueness (the boundary flux identity, Rellich and zero Cauchy continuation), hence Fredholm inversion gives uniform field convergence. Use the complex field in (6) and multiply the sign datum by the conjugate unit phase of the limiting pressure on each ray. The boundary variation of that phase in the patch is $o(1)$. Apply the polynomial comparison to real and imaginary parts with the normal of the limiting surface in place of $\omega$. Local $C^1$ convergence of the two graphs gives $z\ge-o(1)$ in these coordinates. Taking the real part now gives a strictly positive integral. This argument does not assume comparability by inclusion.

## 5. Coalescence with a flux jump

Assume $\eta\ne0$ and convergence to a single regular ball in the indicated radial norm. We will show that coalescence implies (1). Merely differentiating a family of shapes would not cover unrelated pairs or directions of variation moving to high angular orders.

### A trace estimate on the intersection

Let $I=D_1\cap D_2$, whose radial function $a_*=\min(\rho_1,\rho_2)$ tends to $s$ in $W^{1,\infty}$. Choose a real $c$ so that $\partial_\nu+c$ is nonresonant for $\Delta+1$ on $B_s$ (avoid the countable list $-d_n(s)/s$). For a real Helmholtz solution $w$ in $I$ with continuous first derivatives up to its boundary,

$$
 \|w\|_{L^2(\partial I)}
 \le K \|(\partial_\nu+c)w\|_{H^{-1}(\partial I)} . \tag{7}
$$

The negative norm is dual to the full boundary $H^1$ norm, and $K$ is uniform.

Here is a proof. First take a smooth radial domain sufficiently close in $W^{1,\infty}$. The solution $V$ with Robin data $g$ has $\|V\|_{H^1(I)}\le K\|g\|_{L^2(\partial I)}$: radial pullback of the variational Robin form is a small bounded perturbation on $H^1$ of the invertible ball form (compact volume and trace embeddings give Fredholmness). In particular $\partial_\nu V$ is bounded in $L^2$ by the same right side. For smooth $g$ integrate the divergence of

$$
 x(|\nabla V|^2-V^2)-2(x\cdot\nabla V)\nabla V.
$$

It equals $(d-2)|\nabla V|^2-dV^2$. The boundary integrand is $(x\cdot\nu)(|\nabla_\tau V|^2-|\partial_\nu V|^2-V^2)-2(x_\tau\cdot\nabla_\tau V)\partial_\nu V$. Since $x\cdot\nu$ is uniformly positive, absorption gives $\|V\|_{H^1(\partial I)}\le K\|g\|_2$. Green's identity $\int w g=\int V(\partial_\nu+c)w$ and duality prove (7). For the actual intersection approximate $a_*$ from below by smooth radial functions, uniformly close, with slopes uniformly small and converging almost everywhere (smooth, then subtract a vanishing uniform error plus a positive margin). Apply the smooth estimate to $w$ on these inner domains. In angular coordinates the trace norms are uniformly equivalent, with surface Jacobian included in the dual pairing. The pulled-back traces and flux densities converge in $L^2$ by dominated convergence. This proves (7) without a smoothness assumption at crossings.

### Weak shell identities

Use $\delta=\rho_1-\rho_2$, $l=\|\delta\|_{L^2(S^{d-1})}>0$. Pass to a subsequence with $\delta/l\rightharpoonup h$ in $L^2$. For either common normalization of §2 write $w=v_1-v_2$ in $I$, where $v_i$ are the corresponding interior fields. Let $E$ denote the limiting trace and $D$ the limiting **interior** normal derivative on the ball. With angular pullback we have

$$
 w|_{\partial I}=\eta D\,\delta+o(l)\quad\text{in }L^2. \tag{8}
$$

Indeed on a ray with $\delta>0$, integrate $v_1-u_2$ backwards from zero at the outer endpoint, where exterior equality and pressure continuity apply. Its radial derivative tends to $D-\lambda D$. Reverse the roles on the other rays. Uniform one-sided convergence in §2 bounds the pointwise error by $o(1)|\delta|$.

For a trace $\psi$ identified with a function on $\partial B_s$,

$$
 \int_{\partial I}\partial_\nu w\,\psi
 =\int_{\partial B_s}\delta\left(E\psi-
 \frac{\eta}{\lambda}\nabla_\tau E\cdot\nabla_\tau\psi\right)
 +o(l)\|\psi\|_{H^1(\partial B_s)} . \tag{9}
$$

To check the signs, take a test function constant along rays throughout a fixed interface collar and cut it off away from the collar. Subtract the two equations (2). In $I$ the integral equals $\lambda\int_{\partial I}\partial_\nu w\,\psi$. In the cap $\delta>0$ the integrand is

$$
 (\lambda\nabla v_1-\nabla u_2)\cdot\nabla\psi
 -(\lambda v_1-\epsilon^2 u_2)\psi.
$$

It tends in its coefficients to $\eta\nabla_\tau E\cdot\nabla_\tau\psi-\lambda E\psi$ since the normal fluxes cancel. The sign reverses on the other cap. Radial integration and Cauchy–Schwarz give (9), including the surface factor $s^{d-1}$ on the right. Density extends the identity to $H^1$ test traces. The two sides use the same angular test, with their own surface measures. No bound on the number of connected caps is used.

**The limit $h$ is nonzero.** Otherwise apply (8)–(9) to the monopole. The trace of $w/l$ has norm bounded away from zero since $\eta D=\eta d_0 F_s/s\ne0$. But in angular coordinates its Robin density tends strongly to zero in $H^{-1}$: the tangential term vanishes for constant $E$, the Jacobians converge uniformly, and weak $L^2$ convergence implies strong $H^{-1}$ convergence by compactness. This contradicts (7).

### Angular obstruction

For every regular entire test $Z=b_n(|x|)Y_n(\omega)$, Green's identity in $I$ gives $\int_{\partial I}\partial_\nu w\, Z=\int_{\partial I}w\,\partial_\nu Z$. The pulled-back test traces converge in $H^1$ and their normal derivatives in the essential supremum norm. Divide by $l$ and use (8)–(9) to obtain

$$
 \int_{\partial B_s} h\left(E Z-\frac{\eta}{\lambda}
 \nabla_\tau E\cdot\nabla_\tau Z-\eta D\,\partial_\nu Z\right)=0. \tag{10}
$$

For $E=F_s$, $D=d_0 F_s/s$, each nonzero harmonic degree $n$ of $h$ satisfies the first equality in (1). This agrees with the vanishing of WY's monopole multiplier in (4.2). Thus there is a largest such degree $n$. For $E=X_sP$, $D=d_1 X_sP/s$ test at degree $n+1$. Only $h_n$ contributes, since multiplication by $P$ couples adjacent degrees. The same holds for the gradient product by the Laplacian product rule, which gives

$$
 \int h_n\nabla_\tau P\cdot\nabla_\tau Y_{n+1}
 =\frac{n+m}{s^2}\int h_n P Y_{n+1}
$$

on $\partial B_s$, using eigenvalues $j(j+p)/s^2$. The top projection of $P h_n$ is nonzero. Otherwise the product of the corresponding linear and harmonic homogeneous polynomials is divisible by $|x|^2$ by harmonic decomposition. The real polynomial $|x|^2$ is irreducible for $d\ge2$ and cannot divide a nonzero harmonic homogeneous polynomial, again by that decomposition. Choose a test with nonzero pairing. Equation (10) now gives the second equality in (1). This includes all non-axial harmonics.

This proves parts 1 and 2 of Theorem 1 together with §§2–4. For part 3, failure would give triples with $q\to\infty$ and distances to the ball class tending to zero. Translate a first center to zero. The other centers remain bounded by pairwise intersection of closures. Extract limiting centers and radii, apply §2 to identify the centers, and apply parts 1 and 2. The same compactness argument proves the neighborhood formulation in Theorem 2 once its radius test is verified.

## 6. Applying the test to the known pairs

Fix $\lambda\ne1$. Write $u_*=-d_1(s)$, $D_*=(u_*-m)/\eta$, and $B=n-D_*$. By the recurrence $d_1=-s^2/d_0-m$, the first equality in (1) requires $d_n=D_*$. Also $B=s b_{n+1}/b_n\ne0$ and $d_{n+1}=s^2/B-(n+m)$. Substituting in the second equality gives

$$
 s^2(B+\eta u_*)=\eta(n+m)(u_*+1/\lambda) B . \tag{11}
$$

We only need two limits of the arrays in WY Lemma 5.2 and (5.1)–(5.2). Both radii tend to infinity, $r/R\to0$, $C=-M<-R^d$, and

$$
 u_*(r)\to m/\lambda,\qquad u_*(R)/R^2\to+\infty .
$$

Indeed $-\mu_1(r)=d r^d/(M-r^d)\to0$ and $d_0(R)\to0^+$ by (5.1). We show no sequence of increasing array sizes can admit a simultaneous solution of (1).

* **Inner radius.** We would have $d_n=D_*\to-m/\lambda<0$, so $n<s$ for all large $s$. For $n\ge s$ the regular solution and its derivative are positive up to $s$ by $(x^{d-1}b_n')'=x^{d-3}(n(n+p)-x^2)b_n$ and the sign near zero. Now $B=n+m/\lambda+o(1)$ and $B+\eta u_*=n+m+o(1)$. Dividing (11) gives $s^2=O(n+1)$, impossible.
* **Outer radius.** Put $b=u_*>0$. Here $b/s^2\to\infty$ and $D_*\sim b/\eta$. If $n/b\to0$ along a subsequence then $|B|\asymp b$, $|B+\eta b|=O(b)$. The right side of (11) has magnitude at least a constant times $b^2$, whereas the left side is $o(b^2)$. In the remaining case $n\gtrsim b$, so $s^2/n\to0$. The regular series (WY (2.4)) gives

$$
 B=\frac{s^2}{2n+d}(1+o(1)).
$$

Indeed after removing the leading power and coefficient, the absolute tail at either order is bounded by $\exp(s^2/(4n))-1$. Divide (11) by $s^2\eta b$. The left side tends to 1, the right side to $1/2$, impossible.

For $\lambda=1$ the test is automatic. This proves Theorem 2. In applying it to WY we use their existence theorem as a comparison. Their Theorem 4.6 supplies radial $C^2$ convergence at the base point, which implies the needed $C^{1,\alpha}$ convergence, and its nonvanishing conclusion applies on the indicated branch. Our exclusion applies to any pairs with the stated limits, independently of how they were produced.

## 7. Scope and priority

The scaling, normalization, static coefficients, reference pairs and axial linearized multipliers are from [Wu and Yang II, v2](https://arxiv.org/html/2612.38270v2). Their Corollary 1.3 separates the patterns along a parameterized curve of pairs. It does not control arbitrary additional candidates. The advances claimed here are the radius count including possible resonant competitors, the nonlinear coalescence obstructions for unrestricted angular perturbations, and their combination at positive frequency. The existence of the pair is not claimed here.

We have not ruled out triples far from balls, all resonant limits, unbounded or degenerating scaled radii, or cases outside the stated parameter and convergence hypotheses. The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14679) requires exact nonzero data for one experiment. Neither an obstacle construction nor a variable material is used.
