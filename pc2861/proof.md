# Interior accumulation near parabolic and other neutral cycles

## 1. Results and topology

Fix $d\ge 3$. Write $P^n$ for the $n$th iterate, $K(P)$ for the filled Julia set and $C_d$ for the connectedness locus with **all** $d-1$ finite critical points marked with multiplicity, modulo complex affine conjugacy. Put $I_d=\operatorname{Int} C_d$. We count only cycles in the finite plane.

Call a cycle of exact period $p$ **simple parabolic** here if at a point $x$ on it

$$
 P^p(x+z)=x+z+A z^2+O(z^3),\qquad A\ne 0 .
$$

In particular the multiplier of the first return is $1$. A critical point that lands exactly on this cycle is included when we say that its orbit converges to the cycle.

**Theorem A.** Suppose $P\in C_d$ has at least one simple parabolic cycle. Suppose that, with at most one exception among the $d-1$ marks, each critical orbit converges to a finite attracting cycle or a simple parabolic cycle. Then $P\in\overline{I_d}$. The exceptional orbit only has to be bounded.

In particular **every connected cubic with a simple parabolic cycle of any period** satisfies the conclusion. The immediate parabolic basin contains a critical point by Fatou's theorem [F]. Section 5 gives an angular estimate and shows that, in the cubic case, every complex projective coefficient direction occurs as a limit of interior directions.

**Theorem B.** Suppose $P\in C_d$ has $m\ge1$ distinct neutral cycles, each of multiplier different from $1$ or simple parabolic as defined above. Let $\ell$ count the critical marks already attracted to finite attracting cycles. Suppose $\ell+m\ge d-2$. If $P\notin\overline{I_d}$, both conclusions below hold.

1. There is a nonconstant holomorphic disk through $P$ in the monic centered connectedness locus on which the selected neutral multipliers are constant.
2. There are a finite critical value $v$ and numbers $\theta_0,\eta>0$ such that **every** weak limit $\mu$ of the empirical probabilities
   $n^{-1}\sum_{j=0}^{n-1}\delta_{P^j(v)}$
   dominates $\theta_0\nu$ for an invariant probability $\nu$ (possibly depending on $\mu$) satisfying

$$
 \int\log |P'|\,d\nu\ \ge\ \log d+\eta .
$$

Here domination means that $\mu-\theta_0\nu$ is a positive measure. Thus $P\in\overline{I_d}$ if each finite critical value has even one ergodic empirical limit with integral at most $\log d$. Indeed an ergodic probability is extreme among invariant probabilities, so its only normalized invariant submeasure is itself. The orbit subsequences may differ. This criterion includes the equality threshold. Theorem A requires no empirical condition.

**Working space.** We take a monic centered representative and use its $d-1$ lower coefficients. Ordered critical roots with sum zero and the constant term parameterize the marked cover by integrating $d\prod_j(z-c_j)$. Forgetting the order is the quotient by permutations, including at collisions. The map is proper by boundedness of roots on compact coefficient sets, and the induced continuous bijection from the quotient to the coefficient space is a homeomorphism. The residual affine conjugacies between monic centered polynomials are scalings by $(d-1)$st roots of unity. Both quotient maps are open, since the saturation of an open set is a union of open sets. For a continuous open surjection, preimage commutes with interior and closure. Boundedness of all critical orbits is saturated for both actions. It therefore suffices to work in coefficients. All interior conclusions lift to every marking and descend to the stipulated quotient. Directions always refer to the stated coefficient chart before the finite quotients.

## 2. Having only one orbit left

A mark is protected at a nearby parameter in this proof when it is in a finite attracting basin there. Attraction persists on a neighborhood by trapping disks and finite entry. For a multiple critical point in such a basin, the whole cluster remains in the basin, by continuity of roots as a multiset.

**Lemma 1.** A parameter in $C_d$ with at least $d-2$ protected marks is in $\overline{I_d}$.

If every mark is protected this is openness of attraction. Otherwise the one remaining point $c$ is simple and moves holomorphically. If its orbit stays bounded for every parameter in a neighborhood, that neighborhood works. Otherwise there are arbitrarily close escaping parameters. The holomorphic functions $Q\mapsto Q^n(c(Q))$ cannot form a normal family on any small connected ball about the given parameter. A converging subsequence with $n\to\infty$ would have spherical limit infinity on a nonempty open escape set and hence everywhere, contradicting boundedness at the center.

There must be parameters arbitrarily close at which $c$ is periodic. Otherwise shrink the ball so that none occur. At the center choose three distinct preimages of $c$ under a common iterate, each unramified for that iterate. Indeed $c$ is nonperiodic and no other critical point can map to it, since it is outside the protected basins. Its $d$ first preimages suffice. They continue as distinct holomorphic targets. All the functions above would omit all three, contradicting Montel's theorem after the moving Möbius normalization. Periodicity of $c$ gives a superattracting cycle and hence a full open neighborhood with all finite orbits of critical points bounded. This proves the lemma.

For use below, the immediate basin of any attracting cycle contains a critical point [F]. Thus $d-2$ distinct finite attracting cycles also suffice in the lemma. We use neither density of hyperbolicity nor an implication from relative stability to ambient stability.

## 3. Simultaneous perturbation coordinates

Here is a direct transversality argument, included to cover coincident critical points. Choose one point $x_j$ on each of the selected neutral cycles of period $p_j$. Parameter directions $H$ are polynomials of degree at most $d-2$. For a simple parabolic take the linear form

$$
 B_j(H)=\left.\frac{d}{ds}(P+sH)^{p_j}(x_j)\right|_{s=0}.
$$

For multiplier $\lambda_j\ne1$ use its logarithmic differential on the continued cycle. These $m$ forms are linearly independent.

To see this, for a putative dependence form a rational quadratic differential $q=R(z)\,dz^2$ by summing the principal parts

$$
 \frac{a}{(z-x)^2}+\frac{b_x}{z-x}
$$

over cycle points $x$. The number $a$ is constant along a cycle. Set it equal to the coefficient in the dependence for a logarithmic multiplier differential. Put $a=0$ on a simple parabolic cycle. Require

$$
 b_{P(x)}=\frac{b_x}{P'(x)}-\frac{aP''(x)}{P'(x)^2}.
$$

This has a unique cyclic solution for multiplier different from $1$. On a simple parabolic set $b_{x_j}$ equal to the coefficient of $B_j$ and use the recurrence. All cycle derivatives are nonzero. The recurrence exactly transports the displayed principal parts under the inverse branch in the pushforward $P_*q$.

The sum of residues at the cycle points of $RH/P'$ is the proposed linear combination. On a simple parabolic cycle this follows by the chain rule and multiplier one. On another cycle the summands are $aH'(x)/P'(x)+b_{P(x)}H(x)$. Substitute $H(x)=V_{P(x)}-P'(x)V_x$, with $V_x$ denoting the velocity of the point $x$, and sum cyclically to get $a$ times the logarithmic differential.

The residue at infinity vanishes since $RH/P'=O(z^{-2})$. Hence the sum of the critical residues is zero for every $H$. At critical points of multiplicities $k_i$, all jets of $H$ of lengths $k_i$ can be prescribed independently by polynomial interpolation modulo $P'$. Consequently $R/P'$ has no poles there. In particular $R$ vanishes to order at least $k_i$ at each critical point. This precludes any critical-value pole in $P_*q$. In fact the sum of the terms $R(z)/P'(z)^2$ over the local inverse branches is single valued and grows at most like $|w-P(c_i)|^{-k_i/(k_i+1)}$. The difference $P_*q-q$ therefore has entire coefficient tending to zero at infinity, so $P_*q=q$.

This last invariance is impossible for nonzero $q$ here. Initially $R=O(1/z)$, so the pushforward is $O(|z|^{-2+1/d})$ at infinity, and rationality improves this to $O(z^{-2})$. In a Böttcher coordinate a double-pole coefficient at infinity is divided by $d$ under pushforward by the power map. Thus it vanishes and $|q|=|R|\,d\mathrm{area}$ is integrable near infinity.

For clarity about the possible finite double poles, remove radius-$\epsilon$ disks about all selected cycle points, writing $D_\epsilon$ for the remaining plane. The nonnegative defect $P_*|q|-|P_*q|$ integrates over $D_\epsilon$ to

$$
 \int_{P^{-1}D_\epsilon}|q|-\int_{D_\epsilon}|q| .
$$

At a cycle point the removed inverse disk has radius $\epsilon/|P'(x)|$ up to relative error $O(\epsilon)$ by local inversion. For a double pole the difference tends to $2\pi |a|\log |P'(x)|$. The lower-order terms and all other removed preimages contribute $o(1)$. The sum vanishes by neutrality on each cycle. By monotone convergence the defect is zero almost everywhere. But for a sufficiently large exterior region $E=\{|z|>L\}$, $P^{-1}E$ contains $E$ and an extra open annulus. Equality $\int_E|q|=\int_{P^{-1}E}|q|$ is then impossible for nonzero $q$. This proves independence.

In particular one can prescribe the $B_j(H)$ arbitrarily for the simple parabolics. We will also use the following coordinates. Mark the selected periodic points locally, and use their multipliers together with $d-1-m$ complementary linear coefficient coordinates $b$ centered at $P$. These are holomorphic coordinates on the local incidence space. Indeed, impose the return and multiplier equations with the cycle points as additional unknowns. For $\lambda_j\ne1$ first eliminate the periodic point. At a simple parabolic the return equation has coefficient differential $B_j$ and zero point differential, and the multiplier equation has nonzero point derivative $2A_j$. Independence just proved gives the assertion by the implicit function theorem. No unbranched projection to coefficients at a parabolic is assumed.

## 4. Simultaneous capture on a sector

In Theorem A select all the simple parabolic cycles. For a direction $H$ write $D_j(H)=-A_j B_j(H)$. Take

$$
 P_s=P+sH,\qquad s=r e^{i\phi},\quad 0<r<r_0,\quad \phi\in J,
$$

where $J$ is an open angular interval of length less than $2\pi$. Suppose for every $j$ that $e^{i\phi}D_j(H)$ avoids $(-\infty,0]$ on the **closed** interval. We show that all the marks specified to converge to simple parabolics become attracted to finite sinks for all sufficiently small $r$, uniformly over the sector.

In the fixed local coordinate $y=A_j(z-x_j)$ the return is

$$
 F_s(y)=y+y^2-D_j(H)s+O(y^3)+O(sy)+O(s^2).
$$

Write $u=\sqrt{D_j(H)s}$ with positive real part. Then $\Re u\ge c|u|$ for some $c>0$. There are fixed points $\alpha=-u+O(u^2)$ and $\beta=u+O(u^2)$ by scaling $y=uY$ and applying the implicit function theorem at $Y=\pm1$. The first is attracting. On a fixed small disk,

$$
 F_s(y)-y=(y-\alpha)(y-\beta)h_s(y),\qquad h_s(y)=1+O(|y|+|u|).
$$

The analytic factor follows by division in $(y,u)$ after removing the two roots. For $R_s(y)=(y-\alpha)/(y-\beta)$ we have

$$
 R_s(F_s(y))=R_s(y)
 \frac{1+(y-\beta)h_s(y)}{1+(y-\alpha)h_s(y)} .
$$

The last factor is $1-2u+O(|u||y|+|u|^2)$. On a sufficiently small fixed disk $|y|<\rho$ its distance from $1$ is at most $C|u|$ and its modulus is at most $1-c_1|u|$, with $c_1>0$. It is essential to keep the entire forward orbit in this disk.

* For an orbit converging without landing, the unperturbed return iterates satisfy $y_n\sim-1/n$ since $-1/F_0(y)=-1/y+1+O(y)$. Choose a late fixed entry $y_*$ near the negative real direction and then take $s$ small. The perturbed entries $y$ tend to $y_*$, even for a split critical cluster. From $R_s(y)=1+(2u+O(u^2))/(y-u+O(u^2))$ one gets $|R_s(y)|\le1-c_2|u|/|y_*|$, where $c_2>0$ can be fixed for sufficiently late entries. While the orbit stays in the disk the same bound persists. Since
  $|y-\beta|=|\beta-\alpha|/|1-R_s(y)|$,
  it keeps every next iterate within $|\beta|+3|y_*|/c_2<\rho$ by our choice of entry. The ratio tends to zero.
* For an orbit landing exactly on the parabolic, the perturbed entry after the same positive number of steps is $O(|s|)$. Indeed a multiplicity-$k$ critical point splits within $O(|s|^{1/k})$, by factoring $P'$ near the root. The corresponding critical **values** move by $O(|s|)$ since $P(z)-P(c)=O(|z-c|^{k+1})$. Finitely many further steps preserve that bound. Thus $R_s(y)=-1+O(|u|)$. For the first $\lfloor \delta/|u|\rfloor$ returns the product of the factors differs from $1$ by at most $e^{C\delta}-1$. Choose a fixed small $\delta>0$ so this is below $1/4$. The ratios stay away from $1$, hence the iterates stay $O(|u|)$ by induction. At the end their ratio modulus is at most $(1+O(|u|))\exp(-c_1\delta/2)$, bounded away from $1$ for small $u$. The same induction now keeps them in the disk forever and gives ratio tending to zero.

In both cases the return iterates tend to $\alpha$. Entry at the chosen point of the cycle can be arranged by a finite shift. The estimates apply to all finitely many required entries. Critical marks already in attracting basins remain there in the sense of continuation. This proves the asserted simultaneous capture.

## 5. The angular bound and proof of Theorem A

For a connected $P$ define

$$
 M_N=\max_{z\in K(P)} |(P^N)'(z)|,\qquad
 L_\infty=\inf_{N\ge1} M_N^{1/N}.
$$

Since $K(P)$ contains a parabolic petal, it is not a segment. Buff's Theorem 3 [Bu] and compactness give $L_\infty\le M_1<d^2$. This derivative estimate is an input. The quantitative conclusion here is that **any** sector as in Section 4 with opening $\omega=|J|$ satisfying

$$
 \omega > \pi\,\frac{\log\max(1,L_\infty)}{\log d}
 \tag{1}
$$

contains $s$ arbitrarily close to zero with $P_s\in C_d$. Moreover there are full interior parameters $Q_n$ with $s_n$ in that sector, $s_n\to0$ and

$$
 Q_n=P+s_nH+o(|s_n|).
 \tag{2}
$$

If there is no exceptional mark, Section 4 gives actual hyperbolic parameters throughout the truncated sector. Otherwise the exceptional critical point $c$ is simple. Write $c_s$ for its continuation and $G_Q$ for the dynamical Green function defined by $\lim_n d^{-n}\log^+|Q^n(z)|$. The function $g(s)=G_{P_s}(c_s)$ is nonnegative and harmonic where positive. On an escaping neighborhood this follows by locally uniform convergence of the normalized logarithms after uniform entry into the exterior of an escape disk. Continuity and the functional equation follow from the locally uniform telescoping bound for $\log^+|Q(z)|-d\log^+|z|$ [DP].

Choose $L>\max(1,L_\infty)$ with $\gamma=\log d/\log L>\pi/\omega$ and fix $N$ with $M_N<L^N$. Then

$$
 g(s)\le C |s|^\gamma.
 \tag{3}
$$

Indeed, on a small fixed neighborhood of $K(P)$ the derivative of $P^N$ is bounded by $L^N$ and the perturbation of the block map is $O(|s|)$. Compare the two orbits at block times, starting with error $O(|s|)$. While the error stays smaller than the neighborhood radius, the connecting segment lies there and the next error is at most $L^N$ times the preceding one plus $C_0|s|$. The bound $C_1|s| L^{Nk}$ therefore holds up to the last $k$ for which it is below a small fixed radius. At that time the varying Green function is bounded uniformly. Multiplication by $d^{-Nk}$ proves (3) since $L^{Nk}$ is comparable to $1/|s|$.

If a truncated sector had $g>0$ everywhere, rotate and raise to the power $\pi/\omega$ to map it to a right half-disk. A positive harmonic function on that half-disk is bounded below along its positive radius near zero by a positive constant times the radius. Apply Harnack on a disk with real center $a>0$ and radius $a$ inside the half-disk to get the factor $x/(2a-x)$ at $0<x<a$. Thus $g$ on the bisector is at least a positive constant times $r^{\pi/\omega}$, contradicting (3). This proves the existence of zeros arbitrarily close to the vertex.

At each such zero all the other marks are protected, so Lemma 1 allows ambient interior approximations with errors smaller than $|s|^2$. This proves (2). There is also an exact alternative on the line. Either some truncated sector is contained in $C_d$, or every small truncation contains both an escaping and a bounded parameter for the free mark. In the latter case there is a relative boundary point in each such connected truncation, and the Montel argument of Lemma 1 restricted to the line gives parameters there with the free mark periodic and all others attracted. In the former case we only infer (2) from the ambient argument.

By Section 3 choose $H$ with every $D_j(H)=1$. Since $L_\infty<d^2$, an opening sufficiently close to $2\pi$ about the positive axis satisfies (1). This proves Theorem A. For one simple parabolic cycle any direction $H$ with $D_1(H)\ne0$ works after rotating the sector. These directions are dense, and the set of limiting projective directions of $Q-P$ with $Q\in I_d$ is closed by a diagonal selection. This proves the projective assertion, including tangent directions by limits. The conclusion specifies complex lines. It leaves the argument along each line unrestricted.

## 6. A necessary condition for failure at other neutral cycles

We prove Theorem B. Suppose a whole coefficient neighborhood $U$ of $P$ misses $I_d$. Use the coordinates from Section 3. Write $Q(t,b)$ for the polynomial where the selected multipliers are $\lambda_j(1-t)$ and the remaining coordinates are $b$ in a small polydisk about zero. Thus $Q(0,0)=P$. Take $t$ in the disk $D=\{|t-T|<T\}$ with $0<T<1$ small. All these polynomials lie in $U$, and the selected cycles become distinct sinks. The previously protected $\ell$ marks stay attracted to the original continued sinks, disjoint from these new cycles. Each new sink needs at least one further mark [F]. This gives at least $d-2$ protected marks.

None of these maps can be in $C_d$ by Lemma 1, after shrinking into the open complement of $\overline{I_d}$. Consequently exactly one mark escapes. It is simple, depends locally holomorphically, and is specified uniquely by escape. Hence

$$
 h(t,b)=\max_{Q(t,b)'(c)=0} G_{Q(t,b)}(c)
$$

is positive pluriharmonic on this product. Indeed locally it is the Green function of that single marked orbit. If the count forces more than $d-2$ protected marks, we already have a contradiction.

### 6.1. A strict Harnack estimate

Fix a real $x\in(0,T)$ and start at $Q(x,0)$. Branner–Hubbard wringing as in [DP, §5.1, (5.1)] gives a holomorphic disk of monic centered polynomials $W_x(z)$ based there, $|z|<1$, with maximum height

$$
 (1+\Re z)h(x,0).
$$

Take the upper half-plane parameter $i(1+z)$. This deformation conjugates the dynamics by a quasiconformal map whose Beltrami differential vanishes on the filled set. It is conformal on the finite attracting basins and therefore preserves the selected attracting multipliers.

There is a single $0<r<1/2$, independent of small $x$, for which

$$
 W_x(rz)=Q(x,b_x(z)),\qquad b_x(0)=0,\quad |z|<1,
 \tag{4}
$$

with $b_x$ holomorphic into our polydisk. Here are the uniformity details. On $|z|\le 1/2$ the heights are bounded, hence so are the coefficients by properness [DP, §2.2]. Cauchy's estimates give $W_x(rz)-Q(x,0)=O(r)$ uniformly. Choose small fixed disjoint disks around the selected base cycle points with no other roots of the corresponding return equations in their closures. For sufficiently close coefficients the boundaries contain no return roots, and the disks fit in the incidence chart. The continued attracting points cannot leave those disks along the deformation by continuity, since they start inside and never cross the boundaries. Their multipliers stay fixed. Thus the local uniqueness in Section 3 applies and the complementary coordinates, which are linear in coefficients, stay in their polydisk for small fixed $r$. This argument needs no continuity of wringing across the connectedness boundary.

For the disk $D$ let $\psi_x$ be a biholomorphism from the unit disk onto $D$ with $\psi_x(0)=x$ and positive derivative

$$
 \psi_x'(0)=2x-x^2/T.
$$

The positive function $h(\psi_x(\zeta),b_x(z))$ is pluriharmonic on the bidisk. For a positive harmonic function on the unit disk every directional derivative of its logarithm at zero has modulus at most $2$, by Harnack. At $\zeta=0$ the logarithmic derivative along the real $z$ axis is $r$ by (4). Restrict to the diagonal disk $(\zeta,z)=(\pm w,w)$, choosing the sign to add the absolute value of the real $\zeta$ derivative. This gives

$$
 (2x-x^2/T)\left|\frac{d}{dx}\log h(x,0)\right|+r\le2 .
$$

Integrating from $x$ to a fixed interior radius yields

$$
 h(x,0)\ge C x^\sigma,\qquad \sigma=1-r/2<1 .
 \tag{5}
$$

Indeed $(2-r)/(2x-x^2/T)=\sigma(1/x+1/(2T-x))$. The second disk variable is what makes the exponent strictly smaller than one.

It also yields the first conclusion of Theorem B. On the fixed $b$ polydisk, Harnack along complex lines gives a uniform bound on the differential of $\log h(x,b)$ at $b=0$. Equation (4) thus bounds $\|b_x'(0)\|$ below by a positive constant. The complementary coordinates are linear in the coefficients, so the same holds up to a fixed factor for the derivatives at zero of $W_x(r\,\cdot)$. A locally uniformly convergent subsequence as $x\downarrow0$ gives a nonconstant disk through $P$. Its height is identically zero by continuity, and the selected multipliers persist by (4) and the local chart (or by taking a simultaneous subsequence of the bounded $b_x$).

### 6.2. Expansion on long subintervals

On the real radius, the unique escaping critical point tends to a critical point $c$ of $P$ as $x\downarrow0$. Indeed its continuous branch must stay in just one of any sufficiently small disjoint root neighborhoods. Put $v=P(c)$ and write $v_x$ for the corresponding critical value of $Q(x,0)$. As in Section 4, $v_x-v=O(x)$ even at a collision, since $Q(x,0)-P=O(x)$. Set $z_j=P^j(v)$.

Choose a constant $\kappa$ strictly between $\log d$ and $(\log d)/\sigma$ and put $x_n=e^{-\kappa n}$. By (5) the height of $Q(x_n,0)^n(v_{x_n})$ is at least $C d^{n+1}e^{-\kappa\sigma n}$, which tends to infinity. The perturbed orbit must leave any sufficiently small fixed tube about the reference orbit by time $n$.

Fix $0<\epsilon<1$. Choose a small tube radius $\delta>0$ so that within distance $\delta$ of any $z_j$ the derivative of $P$ is bounded by $|P'(z_j)|+\epsilon$. Until and including the step of first exit, the errors satisfy

$$
 e_{j+1}\le (|P'(z_j)|+\epsilon)e_j+C_1 x_n,\qquad e_0\le C_1 x_n .
$$

Expanding this recursion and using $e_k\ge\delta$ at the exit yields

$$
 \max_{0\le i\le k\le n}\ \sum_{j=i}^{k-1}\log(|P'(z_j)|+\epsilon)
 \ \ge\ \kappa n-\log(C_1(n+1)/\delta)
 \tag{6}
$$

for all sufficiently large $n$ (the empty sum is zero). Importantly, this holds for every large $n$ at fixed $\epsilon$.

Let $\mu$ be any empirical limit and pick $\kappa'$ with $\log d<\kappa'<\kappa$. Along a subsequence giving $\mu$, let $\epsilon$ tend to zero slowly enough that the right side of (6) stays above $\kappa'n$. The selected intervals have length at least $\theta_0 n$, where one can take

$$
 \theta_0=\frac{\kappa'}{1+\kappa'+\log(1+M_1)} .
$$

This follows from the uniform upper bound $\log(1+M_1)$ on each summand. Pass to a further subsequence on which the probabilities normalized on these intervals tend weakly to $\nu$. They are supported in the compact $K(P)$. Moving the endpoints by one changes a bounded test average by a quantity tending to zero, so $\nu$ is invariant. The full empirical measures dominate $\theta_0$ times the interval probabilities, hence $\mu\ge\theta_0\nu$. For fixed $a>0$ the continuous function $\log(|P'|+a)$ has integral at least $\kappa'$ against $\nu$ by (6), since the interval length is at most $n$. Decrease $a$ to zero by monotone convergence after subtraction from a common upper bound. This yields the assertion with $\eta=\kappa'-\log d$. The proof does not take logarithms of unregularized orbit derivatives at critical returns.

## 7. Scope and an exact illustration

For a real example in a convenient affine normalization let

$$
 f(z)=z+a z^2-z^3,\qquad a=(3v^2-1)/(2v).
$$

Choose a real root of $f^2(v)+1=0$ between $3/2$ and $8/5$. The endpoint signs in [the arithmetic check](check_output.txt) give existence. The critical points are $v$ and $-1/(3v)$. The former maps after two steps to $-1$, then to $a$, a fixed point of multiplier $1-a^2<-1$. For the latter, $-1/(3v)\le z<0$ implies $z<f(z)<0$ since $a/(3v)+1/(9v^2)<1$. It tends to the simple parabolic point $0$. Theorem A controls perturbations in projective directions even though one orbit does not converge to a sink or to the parabolic cycle. The example illustrates the theorem and is not the source of the general claim.

The conclusions apply to the full marked problem within their hypotheses. The opening bound does not use a hypothesis on the support of any bifurcation current. It supplements the support criterion described after Proposition 3.9 in [D] and the discussion following Theorem 2.2 of [I]. There is no assertion that the starting parameter is interior, that all nearby connected parameters are hyperbolic, or that every marked critical point can be made periodic simultaneously. Even two active marks in a cubic need not allow such an argument [D, Example 3.3], [IM]. When several critical orbits are unprotected the maximum height can switch between escaping marks and need not be harmonic. This is one reason the general problem remains open here.

## References

- [D] R. Dujardin, [Bifurcation currents and equidistribution in parameter space](https://perso.lpsm.paris/~rdujardin/latex/bifurcation.pdf), §§3.1–3.2.
- [I] R. Dujardin, [Geometric methods in holomorphic dynamics](https://arxiv.org/pdf/2109.04185), §2.1.
- [IM] H. Inou and S. Mukherjee, [On the support of the bifurcation measure of cubic polynomials](https://arxiv.org/pdf/1806.04852), Theorem 1.
- [Bu] X. Buff, [On the Bieberbach conjecture and holomorphic dynamics](https://www.math.univ-toulouse.fr/~buff/Preprints/Bieberbach/Bieberbach.pdf), Theorem 3.
- [DP] L. DeMarco and K. Pilgrim, [Critical heights on the moduli space of polynomials](https://people.math.harvard.edu/~demarco/criticalheights.pdf), §§2.1–2.2 and 5.1.
- [F] Fatou's critical point theorem for immediate basins. See [Douady and Hubbard, Orsay notes in English](https://pi.math.cornell.edu/~hubbard/OrsayEnglish.pdf), chapter 3, for attracting cycles, and [Lyubich's notes](https://www.math.stonybrook.edu/~mlyubich/book.pdf), Theorem 21.25, for parabolic cycles. The usual covering proof for a connected polynomial uses that each bounded Fatou component is simply connected. Without a critical point in the component cycle the first return would be a disk automorphism. This is impossible at an attracting fixed point. In a simple attracting petal the orbit has step $O(1/n^2)$ and distance at least a constant times $1/n$ from the boundary of the component, by the sector inside the petal. Its hyperbolic step thus tends to zero, also impossible for a nonstationary orbit of an automorphism.
