# Uniform shape estimates for the scalar comparison

## 1. Statement and physical inputs

Use the local observable algebras and the order of limits of [PC-91614](https://openrsi.foundation/openrsi-physics/commons/p/PC-091614/). In each theory $U$, including the single real conformal scalar $s$, write

$$
J_\epsilon(A)=\tfrac12 I_U(A_-,\mathbb R^2\setminus\overline{A_+}),
\qquad
F_U(A)=\lim_{\epsilon\downarrow0}
\left(b_U|\partial A|/\epsilon-J_\epsilon(A)\right).
$$

The common UV regulator has already been removed in $I_U$. The two offsets have equal magnitude $\epsilon/2$. Set

$$
R_U=F_U/F_U(D),\qquad c_U=C_T(U)/F_U(D),
\qquad G=R_s-R_T .
$$

Here $C_T(U)$ is the stress tensor two-point coefficient in the convention of [Bueno et al., (15)–(16)](https://arxiv.org/pdf/2307.05164). Thus PC asks whether $G\ge0$. All our comparisons use identical domains in the two theories. We give a **conditional partial result**.

Take a smooth Jordan boundary $X$ oriented counterclockwise, scaled to length $2\pi$ and parametrized by arclength $x$. Use the outward normal $n=-iX'$ in complex plane coordinates. Denote by $A_u$ the bounded side of $X+un$ for a real smooth function $u$ with small $C^1$ norm, and by $A=A_0$ the base domain. For the circle take $X(x)=e^{ix}$ and write $D_u$. Define

$$
Q(u)=\int_0^{2\pi}uPu\,dx,\qquad P e^{imx}=(|m|^3-|m|)e^{imx},
\qquad H(u)^2=2\pi\sum_{m\in\mathbb Z}(1+|m|^3)|\widehat u_m|^2,
$$

where $\widehat u_m=(2\pi)^{-1}\int u(x)e^{-imx}\,dx$. Write $a_U=\pi^3 c_U/24$.

### Hypotheses on the actual finite parts

Use the following properties for each functional $R=R_U$ in the result.

1. **M**. Invariance under orientation-preserving plane Möbius maps with pole outside the closed domain.
2. **S**. Strong superadditivity $R(B)+R(C)\le R(B\cap C)+R(B\cup C)$ for the smooth Jordan surgeries below. Only changes supported in separated patches are used. The intersection and union are again smooth Jordan domains.
3. **H**. For every compact set of real profiles $f$ in $C^\infty(S^1)$,

$$
R(D_{tf})=1+a_U t^2 Q(f)+o(t^2)
$$

uniformly on that set as $t\downarrow0$. It suffices to have a twice continuously differentiable smooth-shape functional at the disk with the indicated Hessian (for example in some fixed sufficiently high $C^m$ norm). Taylor's integral remainder then gives H. H has no uniformity requirement on sets with unbounded higher derivatives. It implies continuity at the disk in the smooth topology. Indeed if $h_j\to0$ smoothly, choose $t_j\downarrow0$ sufficiently slowly that $h_j/t_j\to0$ smoothly too (diagonalize over the derivative orders), and apply H to this compact sequence with its limit.

**Scope of these inputs.** Conformal invariance and the entropy sign in S are the properties used in [Bueno et al., (1.1), (5.1)–(5.2)](https://arxiv.org/pdf/2107.12394). The disk Hessian comes from [Faulkner, Leigh and Parrikar, (122)](https://arxiv.org/pdf/1511.05179) and the three-dimensional normalization from [Bueno et al., (2.1)–(2.2)](https://arxiv.org/pdf/2107.12394). A single cosine of positive frequency and amplitude $h$ has $Q=\pi(m^3-m)h^2$ for $m\ge1$. We explicitly assume the compact-family remainder. The fixed-direction formula alone does not provide it.

For the MI prescription, see [Casini et al., (4.7), (4.15)–(4.18)](https://arxiv.org/pdf/1506.06195) and [Bueno et al., (2.1)–(2.4), §3.1](https://arxiv.org/pdf/2604.01436). A conformal map changes the local width. In the entropy derivation of S the perimeter cancels, but the MI combination can also contain a difference of thin-strip entropies. Framing independence and strip locality are physical inputs in that argument. In particular, pointwise existence of the expansion in PC has not here been shown to imply M, S or H. We never impose SSA directly on $J_\epsilon$ at a finite separation. No split into charged field algebras, choice of edge entropy or identification of the disk value with a partition function is required.

### Theorem

Under M, S and H the following estimates hold as $\|u\|_{C^1}\to0$, uniformly over smooth graphs with no curvature or frequency bound.

* On the circle,

$$
R_U(D_u)-1=a_U Q(u)+o(H(u)^2). \tag{1}
$$

* At **every fixed smooth Jordan domain**, including a nonconvex one,

$$
R_U(A_u)-R_U(A)=a_U Q(u)+o(1+Q(u)). \tag{2}
$$

The second statement is an absolute $o(1)$ error at bounded energy. It makes no assertion about the first variation at a general shape. Neither estimate assumes that $Q(u)$ is small.

Consequently, if $c_s>c_T$, there is a full $C^1$ neighborhood of the disk on which PC holds strictly off disks. For any fixed $A$ we have

$$
G(A_u)=G(A)+(a_s-a_T)Q(u)+o(1+Q(u)). \tag{3}
$$

These estimates have three consequences.

* Each strict positive gap persists in a $C^1$ neighborhood. For arbitrary $A$, even without the sign of $G(A)$, all sufficiently $C^1$-small graphs of sufficiently high energy have positive gap.
* At **every** $A$ the set of finite limits of $G(A_u)$ along smooth nonconvex graphs tending to $A$ in $C^{1,1/2}$ is exactly $[G(A),\infty)$. Divergence to $+\infty$ is also possible. For $\alpha>1/2$ the gap is continuous under $C^{1,\alpha}$ convergence.
* Under just M, S and smooth-profile continuity at the disk, with no ordering of $c_s,c_T$ needed, **one** violation anywhere would force $G$ to be unbounded below on smooth inward modifications confined to an arbitrarily short arc of the disk, even with perimeter tending to $2\pi$. Thus a finite lower bound there, of any size, would suffice for the full comparison for that pair of theories.

Sections 2–5 prove the uniform estimates. Sections 6–7 prove their consequences and the last assertion. The last assertion concerns a weaker topology than (1).

## 2. Two elementary observations

If $B\subset C$ and they coincide around a patch, the cost in $R$ of a common outward change on that patch is larger on $C$ (weakly). Apply S to the enlarged $B$ and the old $C$. Their intersection is the old $B$ and their union is the enlarged $C$. An inward change reverses the order of costs by undoing it. We will estimate costs on two bounding regions. This avoids any differentiability assumption at the region being modified.

The form $Q$ is invariant under transport of a normal displacement by a disk automorphism. More precisely let

$$
M_r(z)=\frac{z-p}{1-pz},\qquad p=\frac{1-r}{1+r},\qquad
M_r(e^{ix})=e^{i\phi(x)},\qquad
\lambda(x)=\phi'(x)=\frac{r}{r^2\cos^2(x/2)+\sin^2(x/2)}.
$$

Write $(L_r h)(\phi(x))=\lambda(x)h(x)$. Then

$$
Q(L_r h)=Q(h). \tag{4}
$$

Indeed $\tan(\phi/2)=r^{-1}\tan(x/2)$. In the parameter $-\log r$ the angular flow has velocity $\sin x$, and the transported function has generator $Bh=\cos(x)h-\sin(x)h'$. Its action on mode $m$ has coefficients $(1-m)/2,(1+m)/2$ at $m+1,m-1$. Writing $d_m=|m|^3-|m|$, the identity $(1-m)d_{m+1}+(m+2)d_m=0$ shows skew symmetry for the form. Differentiate along the smooth flow to obtain (4). Constants and first harmonics drop out of $Q$ and its polarization.

## 3. A finite decomposition with square-summable costs

We work along an arbitrary sequence of nonzero smooth $u$ with $\delta=\|u\|_{C^1}\to0$. Every little-oh below is uniform among the steps for the current $u$. The aim is to pass from $0$ to $u$ by a finite succession of changes $v\mapsto v+w$, each of one sign in a small interval. Below $r_0$ is the largest scale, fixed for (1) and comparable to $\sqrt{\delta}$ for (2). We use $r$ for the interval scale and $b>0$ for a local dimensionless bound unrelated to $b_U$.

Here are the estimates we need. Move the center of each cell to $x=0$ and write $d=|x|\le\pi$.

* The support of $w$ is in $d\le r$, $r\le1/16$. Throughout, $\|v\|_{C^1}+\|w\|_{C^1}\le C\delta/r_0$ and $\max b\to0$.
* For $q(x)=v(0)\cos x+v'(0)\sin x$,

$$
|v(0)|+|v'(0)|\le C b/r,\qquad
|v(x)-q(x)|\le C(b/r)d^2 . \tag{5}
$$

* On $|x|\le Lr$ for each fixed $L$, in the scaled variable $y=x/r$, all fixed-order derivatives (including order zero) of $w$ and $v-q$ are $O_L(br)$. Bounds can depend on the derivative order.
* For (1) we have $\sum b^2\le C H(u)^2$. For (2) we have $\sum b^2\le C H(u)^2+o(1)$ and $\max r/b\to0$.

### Construction

Use a smooth real even Fourier cutoff $P_k$ with symbol $\chi(2^{-k}m)$, equal to one on $[-1,1]$ and zero outside $[-2,2]$ in the scaled argument. Start at $r_0=2^{-k_0}=1/16$ for (1), and $r_0\asymp\sqrt{\delta}$ for (2). At scale $r=2^{-k}$ take $V=P_{k-1}u$, $W=P_k u-P_{k-1}u$, except that the first scale has $V=0$, $W=P_{k_0}u$.

At a sufficiently fine last scale $K>k_0$ include the residual $u-P_Ku$ in $W$ so the sum terminates exactly. At sequence index $j\ge 1$ take $K$ so large that the residual has $C^{j+4}$ norm at most $\min(\delta,H(u))\,2^{-2K}$. Smoothness gives this by rapid Fourier decay. Thus no continuity of $R$ is used to pass to an infinite sum.

Partition the parameter circle by equally spaced centers at distances comparable to $r$ (between $r/3$ and $r/2$). Use a smooth partition of unity $\psi_i$ supported within $r$ of each center, with derivatives of order $m$ bounded by $C_m r^{-m}$. Translated rescaled nonnegative bumps positive on the middle half, divided by their sum, suffice. For $l_i=\sup_{\operatorname{supp}\psi_i}|W|$, implement the block by the two steps per center

$$
\psi_i(W+l_i),\qquad -l_i\psi_i .
$$

These have the required signs. A partially completed level is $V$ plus a bounded-overlap sum of such pieces. The smooth cutoffs are uniformly bounded on $C^1$. At all but the first scale $\|W\|_\infty\le C r\delta$ by the zero integral of the band kernel and its $O(r)$ first absolute moment. At the first scale the estimate is $\|W\|_\infty\le C\delta$. This gives the first bullet's $C^1$ estimate by the product rule.

### Local bounds and summation

At each level put

$$
g=|V|+|V'|+|V''|+r^{-2}|W|,
\qquad
b_i=r\inf_{z\in I_i}{\cal M}g(z)+e_r ,
$$

where $I_i$ is the Voronoi cell of the center, $\mathcal M$ is the uncentered interval maximal average on the parameter circle, and $e_r=0$ for (1), $e_r=r^{3/4}$ for (2). Use this $b_i$ for both steps and omit zero steps. Nonzero steps have $b_i>0$.

Here are details of the estimates to make the scale uniformity precise. Any trigonometric polynomial $h$ of bandwidth at most $2/r$ satisfies

$$
r^m|h^{(m)}(x)|\le C_m (K_r*|h|)(x),
\qquad K_r(x)=r^{-1}(1+d/r)^{-4}.
$$

Insert a smooth multiplier equal to one on the bandwidth, supported within $4/r$. Its scaled derivative kernel is bounded by $C_m/r$ by summation, and by $C_m r^3/d^4$ by taking four finite differences of the coefficients and dividing by $(1-e^{ix})^4$. This also gives the cutoff and moment bounds used above. In the last block isolate the residual before applying the kernel estimate. At that level add the constant $\min(\delta,H(u))$ to $g$ and use the enlarged $g$ in $b_i$. This covers both subtraction of the residual and all its scaled derivatives up to order $j+4$. Every fixed derivative order is covered eventually.

The kernel bound applies to $V,V',V''$ and $r^{-2}W$ with the stated residual convention. Bounded overlap, the product rule and comparability of $K_r$ at shifts of at most $2r$ therefore give

$$
|v|+|v'|+|v''|\le C K_r*g,\qquad
r^m |w^{(m)}|\le C_m r^2 K_r*g,\qquad
r^m |v^{(m+2)}|\le C_m K_r*g .
$$

On $d\le Lr$ the convolution is bounded by $C_L b_i/r$. Also its integral on any interval from $0$ to $x$ is at most $C d b_i/r$. For the first claim sum the decay of $K_r$ over successive doubled intervals centered on the cell. For the second claim this suffices if $d\le r$. Otherwise integrate first over the target interval. Sources within $3d$ contribute at most a constant times the mass of $g$ there, and sources at distance $\asymp 2^h d$ beyond that contribute at most $C d r^3(2^h d)^{-4}$ times the mass in the corresponding annulus. All mass bounds follow by enlarging intervals to include $I_i$. Taylor integration gives (5) and the scaled derivative estimates, using the matching first jet of $q$. The kernel estimates on $u'$ also give $r\|V''\|_\infty\le C\delta$. Thus $\max b_i\le C\delta/r_0+\max e_r\to0$.

The $L^2$ maximal bound gives, counting both steps,

$$
\sum_i b_i^2\le C r\|g\|_2^2+C e_r^2/r.
$$

For completeness, select disjoint intervals with average above a threshold from any finite cover of a compact subset of the superlevel set, longest first. Their triples cover that subset. This gives the weak $L^1$ bound with an absolute constant. Apply it at threshold $t/2$ to $g\,{\bf1}_{g>t/2}$, then integrate the distribution bound against $2t\,dt$ to obtain $\|\mathcal M g\|_2^2\le C\|g\|_2^2$.

Parseval and geometric sums give

$$
\sum_k r\|V\|_{H^2}^2\le C H(u)^2,\qquad
\sum_{k>k_0} r^{-3}\|W\|_2^2\le C H(u)^2 .
$$

Indeed each nonzero frequency $m$ in $V$ sees a sum of $r$ at most $C/|m|$. Before the last block the difference blocks have bounded frequency overlap with $|m|\asymp 1/r$. In the final block all frequencies have $|m|\gtrsim 1/r$. The extra constant in $g$ at that level costs at most $C H(u)^2$.

The first block costs at most $C H(u)^2$ in (1) and $C\delta^2/r_0^3=o(1)$ in (2). The floors in (2) cost $O(\sqrt{r_0})$ in total and imply $r/b_i\le r_0^{1/4}$. This proves the decomposition.

## 4. Zooming one step to a nearly round test

Write $Z_v=X+vn$ and choose a rigid motion

$$
Y(x)=1+\omega(Z_v(x)-Z_v(0)),\qquad \omega Z'_v(0)=i|Z'_v(0)|,\quad |\omega|=1.
$$

Use **the same** motion on the new curve, giving $Y_+=Y+\omega w n$. In the circle case take $X=e^{ix}$ after recentering by a rotation. Follow the motion by $M_r$ from (4). Denote the image domains by $B,B_+$.

We claim the following facts uniform over steps.

1. Both domains are bounded and contain zero. Their boundaries lie in $1-Cb\le |z|\le1+Cb$.
2. Outside any fixed angular neighborhood of $-1$, their boundaries are single radial graphs for sufficiently small $\delta$. Their radial displacements from the unit circle, in angle $\phi$, are

$$
h=L_r(v-q)+o(b),\qquad h_+=L_r(v+w-q)+o(b) \tag{6}
$$

in every fixed $C^m$ norm there. The changes are confined to $|\phi|\le 2$ (angles in radians). The displayed linear terms are $O(b)$ globally in sup norm and $O(b)$ in every such local $C^m$ norm.

### Global geometry

In (2) the fixed embedded curve has a positive minimum chord-to-parameter-distance ratio, preserved up to a constant by the $C^1$ perturbation. At small $d$ the tangent coordinate of $Y-1$ has magnitude comparable to $d$, and its real coordinate is $O(d^2)+o(1)d$. Thus

$$
|1-pY|\ge c(r+d).
$$

Indeed for $d$ at least a small constant times $r$ near zero use the imaginary part, and below that use $1-p\asymp r$. Away from zero use the chord bound and $p\to1$. In (1) the same conclusion follows for all $r$ from $Y-e^{ix}=o(1)d$ and $|1-pe^{ix}|\asymp r+d$. The estimates persist for $Y_+$ since the change is $O(br)$. In (2) the points $p$ and $1/p$ are on the inner and outer sides respectively by the local graph at 1, which has no other nearby sheet. In (1) the curve is a small $C^1$ perturbation of the circle through 1 with vertical tangent, so the same holds. Neither point crosses the curve during the step, by the support and size bounds (on the support both points have initial distance at least $c r$). This proves the assertion about zero and the pole.

For (2), Taylor integration of $|Y|^2-1$, whose value and first derivative vanish at zero, gives a bound $C(1+b/r)d^2$ by Section 3. The term 1 is absorbed by $b/r$. For (1), subtract the identically vanishing $|e^{ix}|^2-1$ before estimating the second derivative. The motion differs from the identity in coefficients by $O(|v(0)|+|v'(0)|)$. The difference of the second derivatives is bounded by
$C(|v(0)|+|v'(0)|+|v|+|v'|+|v''|)$, whose integral from zero to $x$ in absolute value is at most $Cdb/r$. Thus in either case

$$
\big||Y|^2-1\big|\le C(b/r)d^2 .
$$

For $Y_+$ add $Cbr$ on the support of $w$. The identity

$$
|M_r(Y)|^2-1=(1-p^2)(|Y|^2-1)/|1-pY|^2
$$

proves the collar bound. Also $|1+M_r(Y)|\le C r/(r+d)$ by the formula for $M_r$, with the same estimate after the step. Thus for image angles away from $-1$ only $d\le Lr$ matters, with $L$ depending on the angular exclusion and the base. This estimate allows overhangs in the excluded sector.

### Local expansion

Work on $d\le Lr$ in $y=x/r$, with fixed $L$. In the following local estimates, errors hold after every fixed number of $y$ derivatives. We have

$$
Y=e^{ix}+o(r),\qquad |Y|^2-1=2(v-q)+o(br). \tag{7}
$$

To see the first relation, use the matching position, the tangent speed $1+o(1)$ and the higher derivative bounds of Section 3. In (2) the fixed base contributes $O_L(r^2)$ beyond the tangent, and in (1) it already coincides with the reference circle.

For the second relation the residual $E=|Y|^2-1-2(v-q)$ has zero first jet at 0. In (1) the first-order expansion of the motion gives
$\omega=1+i v'(0)+O((|v(0)|+|v'(0)|)^2)$.
The radial part of its displacement of the perturbed circle to first order is exactly $v-v(0)\cos x-v'(0)\sin x$. More explicitly, expand

$$
|Y|^2=|1+\omega((1+v)e^{ix}-1-v(0))|^2.
$$

In $\partial_x^2 E$, terms without $v''$ are at least quadratic in $v(0),v'(0),v,v'$, and the coefficient of $v''$ vanishes at the zero profile. On this patch these four quantities are $o(1)$ and $O_L(b/r)$, with their positive-order scaled derivatives $O_L(b)$ for $v,v'$ by Section 3. Since $v''=O_L(b/r)$ also in scaled norms, $\partial_x^2 E=o(b/r)$ in those norms.

In (2), the coefficient of $v''$ in $\partial_x^2 E$ is $2(\operatorname{Re}(\overline Y\omega n)-1)=o(1)$ locally, also with scaled derivatives, by tangent alignment and $r\to0$. All other terms are $O_L(1)$ in scaled norms because $X,n$ are fixed smooth functions and $v,v'$ are bounded with scaled derivatives. Here $1=o(b/r)$ by the floor in Section 3. Integrating the zero jet proves (7) in both cases. For $Y_+$ add $2w$ to the second relation, with the same order of error, since $\operatorname{Re}(\overline Y\omega n)=1+o(1)$ (in (1) use $n=e^{ix}$).

Now $(1-pY)/r$ differs from $(1-pe^{ix})/r$ by $o(1)$ and stays bounded away from zero locally. The angular map of the image curve therefore differs from $\phi(x)$ by $o(1)$ in scaled norms. The reference derivative $r\lambda(x)$ is bounded above and bounded away from zero there. Consequently the angular map has a smooth inverse on each fixed sector away from $-1$ with the same $o(1)$ comparison in scaled coordinates. To see coverage, use a slightly larger sector for the local comparison and the global exclusion estimate above. If $Lr\ge\pi$, one can use the full periodic parameter. On $d\le r$ the reference angles satisfy $|\phi|\le 2\arctan(\tan(r/2)/r)< 2$ with a fixed margin. Applying the collar identity to (7) and expressing the answer in image angle now gives (6). The global sup bound on the linear terms follows from (5) and $\lambda\le Cr/(r^2+d^2)$.

## 5. Squeezing the cost and summing

Fix $0<\sigma<1/4$. Take a smooth angular cutoff $\eta$ which vanishes within distance $\sigma$ of the antipode $-1$ and equals 1 beyond $2\sigma$, with values in $[0,1]$. For a constant $K$ larger than the collar constant, two radial test profiles before the change are

$$
f^\pm=\eta h\ \pm(1-\eta)Kb .
$$

After the change replace $h$ by $h_+$. The local graphs need only be used on the support of $\eta$. These are inner and outer bounds on the image domains, respectively for the minus and plus choices. In the excluded sector this follows from the collar and containment of zero. Elsewhere it follows by radial ordering. Both pairs agree with the actual pair around the entire changed patch and are unchanged off it. All unions and intersections needed in Section 2 therefore recover one of the given smooth curves. M and the cost ordering of Section 2 bracket the actual increment $\Delta R$ between the two radial costs, in either order.

For fixed $\sigma$, all four test profiles divided by $b$ are precompact in $C^\infty$ by (6) and diagonal compactness. The initial finitely many members of the sequence contribute finitely many steps. Put

$$
V_*=L_r(v-q),\qquad W_*=L_r w,\qquad
U^\pm=\eta V_* \pm (1-\eta)Kb .
$$

By H and (6), each test cost is
$a_U[Q(U^\pm+W_*)-Q(U^\pm)]+o_\sigma(b^2)$,
since $\eta=1$ on the support of $W_*$. Here $o_\sigma$ means first take the graph limit at fixed cutoff. The quadratic form is continuous on smooth profiles. The difference of the indicated quadratic increment and $Q(V_*+W_*)-Q(V_*)$ is exactly

$$
2\int (U^\pm-V_*) P W_*\,d\phi .
$$

Its absolute value is at most $C\sigma b^2$ **with $C$ independent of $\sigma$**. The first factor is $O(b)$ on a set of length at most $4\sigma$ and zero elsewhere. The second is $O(b)$ globally by the fixed support sector and the $C^5$ bound on $W_*$, using absolute Fourier summation. No derivatives of the cutoff enter this bound.

By (4) and the kernel modes of $Q$, both costs thus give

$$
|\Delta R-a_U[Q(v+w)-Q(v)]|\le (C\sigma+o_\sigma(1))b^2.
$$

First take the limsup over the sequence of the largest normalized error among its finite steps, then let $\sigma$ tend to zero. The result is zero. Summation telescopes exactly. Section 3 gives (1) and (2), since $H(u)^2\le C(Q(u)+\|u\|_2^2)$. No uniformity in the physical MI separation as the shape varies was used.

## 6. Consequences for finite smooth shapes

With $c_s>c_T$, (1) gives $G(D_u)\ge (a_s-a_T)Q(u)/2$ for sufficiently small centered profiles, where centering sets the mean and first harmonics to zero. On that subspace $H^2\le C Q$. Translations and a scaling always give this centering for graphs sufficiently close in $C^1$. Indeed radial projection about a nearby center is a diffeomorphism by transversality. The three moments of the rescaled radius minus one depend continuously differentiably on the center and scale, with invertible derivative at the circle (variations $-\cos x,-\sin x,-1$). This follows directly by implicit differentiation along each ray, uniformly for $C^1$-near graphs. The implicit function theorem gives the desired normalization while keeping the new graph small in $C^1$. M preserves the gap. Only a disk can then have zero gap.

At a general fixed shape, subtract (2) for the two theories. Taking the error in (3) less than $\eta(1+Q)$ with $\eta<(a_s-a_T)/2$ gives the claimed large-energy conclusion. If $G(A)>0$, take also $\eta<G(A)$.

Here is an explicit family for the stronger neighborhood assertion. For integers $N\ge 2$, take

$$
u_N(x)=-N^{-1/4}\sum_{j=1}^N 2^{-3j/2}\cos(2^j x).
$$

These have $C^{1,1/2}$ norm $O(N^{-1/4})$. For the derivative difference at distance $h$, split the sum at $2^j h=1$. The low part is bounded by $C N^{-1/4} h\sum_{2^jh\le1}2^{j/2}$ and the high part by $C N^{-1/4}\sum_{2^jh>1}2^{-j/2}$, both $O(N^{-1/4}\sqrt h)$. Yet

$$
Q(u_N)=\frac{\pi}{\sqrt N}\left(N-\frac{1-4^{-N}}{3}\right).
$$

The domains are nonconvex for all sufficiently large $N$. At zero the displacement has second derivative $N^{-1/4}\sum 2^{j/2}\to+\infty$, while its first derivative vanishes. For a normal graph with zero first derivative at a point the signed curvature numerator is $(1+\kappa u)(\kappa(1+\kappa u)-u'')$ there, with $X''=-\kappa n$. This is negative for $u_N$ at zero. Therefore

$$
\lim_{N\to\infty}\frac{G(A_{u_N})}{\sqrt N}
=\pi(a_s-a_T)>0. \tag{8}
$$

For any prescribed finite gain $g>0$ replace the prefactor $N^{-1/4}$ by $\sqrt{g/(\pi(a_s-a_T)N)}$ with the same minus sign. Then $Q\to g/(a_s-a_T)$ and (3) gives limiting gap $G(A)+g$. For $g=0$ use $1/N$ as the prefactor. Both choices retain the curvature sign eventually and converge in $C^{1,1/2}$. Conversely (3) rules out any lower finite limit, even for $C^1$ convergence alone.

For $1/2<\alpha\le1$, the integral

$$
\int_{-\pi}^{\pi}\int_0^{2\pi}
\frac{|u'(x+h)-u'(x)|^2}{4\sin^2(h/2)}\,dx\,dh
$$

is bounded by $C_\alpha\|u\|_{C^{1,\alpha}}^2$ by direct integration at zero. By Parseval it equals $4\pi^2\sum |m|^3|\widehat u_m|^2$, since the squared modulus of $(e^{imh}-1)/(e^{ih}-1)$ integrates to $2\pi|m|$ by the geometric sum. Thus $Q\to0$ and (2) gives continuity. This proves the stated threshold.

Every member used is a fixed smooth Jordan domain shared by the theories. Its MI limit is taken first. No singular limiting curve is used as an input. In particular this argument does not extrapolate the fixed-mode disk formula to the sequence without controlling its error.

## 7. Amplification of a possible violation

Here M and S plus continuity at the disk for $C^\infty$-convergent radial profiles suffice. No Hessian or coefficient ordering is needed. Suppose $G(A)<0$. Translate and scale $A$ so it lies in $D$ with a point of tangency at 1, using a farthest point from an interior origin. In a neighborhood of 1 the boundary is a radial graph $1-f(x)$ with $f\ge0$, $f(0)=f'(0)=0$. Replace $f$ there by $(1-\chi(x/\rho)) f$, with a smooth cutoff between zero and one, supported in $(-1,1)$ and equal to one near zero. The resulting domain $B_\rho\subset D$ coincides with $D$ near 1.

We give an independent proof that $R(B_\rho)-R(A)\to0$ under the weaker inputs. Place a small closed disk internally tangent to $\partial A$ at 1, with its open interior $D'\subset A$. This is possible by smoothness and the local quadratic bound on $f$, taking the disk small enough to stay in the graph chart. Write its facing arc as $1-f_i$ there, so $f_i\ge f$. Choose a smooth cutoff $0\le\xi(x/\rho)\le1$ equal to one on $|x|\le 2\rho$ and zero on $|x|\ge 3\rho$. Form inner and outer test regions from $D'$ and $D$ by replacing the respective facing arcs with radial graphs of radii

$$
1-\xi f-(1-\xi)f_i,\qquad 1-\xi f .
$$

They bracket $A$ and coincide with it on the patch being enlarged. On both perform the same enlargement to match $B_\rho$ on that patch. Section 2 brackets the cost between these two costs.

All four test regions converge to the disk in smooth radial coordinates **after** $M_\rho$. Indeed $M_\rho(D')$ is a disk tangent at 1 whose other real endpoint is $M_\rho(1-2\,\mathrm{radius}(D'))=-1+O(\rho)$. On $|y|=|x/\rho|\le 3$ each modified arc differs from $e^{i\rho y}$ by $O(\rho^2)$ in every fixed $C^m_y$ norm by the zero first jets of $f$ and $f_i$. In the fractional linear formula the denominator is comparable to $\rho$, and division of numerator and denominator by $\rho$ gives an $O(\rho)$ error after mapping in each such norm. The reference angular derivative in $y$ is bounded below there by Section 2. Outside the patch the arcs belong to the two reference circles. These facts give smooth radial convergence including the gluing points. By M and continuity both bounding costs tend to zero. Consequently $G(B_\rho)\to G(A)$. Fix $B=B_\rho$ with $G(B)<0$.

For $0<t<1$ apply $M_t$ from Section 2. Away from a fixed neighborhood of 1, $M_t$ maps the closed disk within $O_B(t)$ of $-1$, with derivative $O_B(t)$ there. This follows from the formulas for $1+M_t$ and $M_t'$. Thus $M_t(B)$ is the disk with an inward modification in that cap. Its perimeter differs from $2\pi$ by $O_B(t)$ because both the replaced and the replacing arcs have length $O_B(t)$. By M each $R$ retains its value on $B$.

Fix a finite integer $k$ and distinct centers on the desired open arc. Rotate copies of $M_t(B)$ to place their caps there. Let $C_t$ be their intersection. For sufficiently small $t$ the caps are disjoint. The boundary is obtained by replacing disjoint circular subarcs with simple arcs matching the circle near their ends, so it is a single smooth Jordan curve. To see this even if there are other contacts with the circle, cut the boundary of $B$ at two points on the coincident arc on either side of 1. The entire remaining arc avoiding 1 maps into the cap. After enlarging the cap by a constant factor one can cut instead on the unchanged circle just outside it. The resulting curve bounds the intersection, since inside each cap only its own copy can differ from the disk.

For each functional under hypothesis H,

$$
R(C_t)-1=k(R(B)-1)+O_{B,k,\mathrm{centers},R}(t^2). \tag{9}
$$

In fact for two disjoint sets of modifications, denote the remaining domains by $E,H\subset D$. The interaction
$R(E\cap H)-R(E)-R(H)+1$
is nonnegative by S since $E\cup H=D$. It increases weakly if either removal is enlarged while staying in its own support. For example, for $E'\subset E$, apply S to $E'$ and $E\cap H$, whose union is $E$ and intersection is $E'\cap H$.

Enlarge each removal to a radial dent of depth $Kt$ with a fixed smooth angular cutoff equal to one near its center, using disjoint cutoff supports. A fixed $K$ large enough covers each whole cap inside the disk. Adding one removal to the previous ones costs an interaction bounded by that of the two corresponding enlarged groups. H makes the latter $O(t^2)$ for fixed $k$ and centers. Summing gives (9). With disk continuity alone the same bound is $o(1)$ in place of $O(t^2)$, which suffices.

For any $k$ one can now take $t$ sufficiently small that $|G(C_t)-kG(B)|<1/k$, the perimeter error is below $1/k$, and all modifications lie in an arc neighborhood of the prescribed size. One may choose the arc size tending to zero with $k$ before choosing $t$. The domains can be required nonconvex. A fixed point of $D\setminus\overline B$ maps to depth comparable to $t$ inside the disk, whereas the chord between unchanged points just outside its cap cuts off depth only $O(t^2)$. Together with zero in the domain, the chord endpoints would force the missing point into a convex closure (choose the endpoints at angles $\pm C t$ around the cap center with $C$ sufficiently large). This proves the assertion. Conversely PC itself gives the finite lower bound zero.

The reduction is conditional on a violation. No such example is known here. In particular the $C^1$ estimate and the shrinking-cap conclusion are compatible because a compressed boundary can have large slopes.

## 8. Scalar normalization and an observable-algebra check

The strict coefficient hypothesis is independent of the multiscale estimate. In the free-field normalization of [Bueno et al., (A1)–(A3)](https://arxiv.org/pdf/2307.05164), the full real scalar has

$$
C_T(s)=\frac{3}{32\pi^2},\qquad F_s(D)=\frac{2\log 2-3\zeta(3)/\pi^2}{16},
\qquad c_s=\frac{3}{4\pi^2\log 2-6\zeta(3)} .
$$

Here $s$ retains the local scalar field. Taking a shift-invariant derivative subnet or the even scalar subnet would change the comparison. In particular a logarithm in the small-separation expansion would fall outside PC.

As an application of the sign test, consider the parity-even local observable net $O$ of the free Dirac field $\mathcal F$. Take the two separated component algebras additively, without extending their join by charge transporters. The even-net example and relative-entropy bounds in [Casini et al., §2, (3.14) and (3.49)](https://arxiv.org/pdf/1905.10487) give $0\le I_{\mathcal F}-I_O\le\log 2$. For the unbounded component one can exhaust by bounded regions, using the increasing-algebra limit of relative entropy. The bound also follows by parity averaging on one side, since the averaged vacuum state dominates half the original state. With both disk MI expansions this forces equal perimeter coefficients and

$$
0\le F_O(D)-F_{\mathcal F}(D)\le\tfrac12\log2.
$$

The stress tensor is even and keeps its two-point function. With the usual full Dirac disk value in (A2), this yields

$$
c_O\le\frac{3}{4\pi^2\log 2+6\zeta(3)}<c_s.
$$

The field net here is only an auxiliary normalization check. For the comparison with $O$ the shape hypotheses are still required for the observable finite parts. We have not derived those hypotheses for this model. The finite-group suppression in [Bueno et al., (7)–(9)](https://arxiv.org/pdf/2307.05164) is prior work. It does not supply (1), (2) or (9) above for general pairs.
