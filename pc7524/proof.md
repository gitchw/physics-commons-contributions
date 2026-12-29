# Exact packing numbers for symplectic shells with moving planar obstacles

**曹皓玮 · 广州工商学院**

A partial result for [Physics Commons PC-7524](https://openrsi.foundation/openrsi-physics/commons/p/PC-007524/)

## 1. The result

Let $n\ge3$. Write a point of $\mathbb C^n$ as $(z,w)\in\mathbb C^{n-1}\times\mathbb C$, use the standard symplectic form, and set

$$
p_j=\pi |z_j|^2,\qquad s=\sum_{j=1}^{n-1}p_j,\qquad
t=\pi|w|^2,\qquad B(R)=\{s+t<R\}.
$$

Thus $R$ is a capacity and $|B(R)|=R^n/n!$. Write $D(b)$ for the open planar disk of area $b$. Fix $0<a<R$. We study the shell $S=\{a<s+t<R\}$ with a relatively closed subset $E$ of **the open ball** $B(R)$ removed. Require $E\cap\overline B(a)=\varnothing$ and invariance under the separate rotations of the $z_j$. Thus for

$$
P=\{p\in[0,\infty)^{n-1}:s<R\},\qquad A(p)=R-s,
$$

the allowed planar slice $Y_p=\{w:(z,w)\in B(R)\setminus E\}$ depends only on $p$. The set $Y=\{(p,w): p\in P,\ w\in Y_p\}$ is relatively open, as seen by putting $z_j=\sqrt{p_j/\pi}$. There is no regularity assumption on the boundary of $Y$.

**Theorem 1 (relative avoidance).** The following two conditions are equivalent.

1. There is a symplectic embedding $B(R)\to B(R)\setminus E$ preserving each $p_j$ and equal to the identity on a neighborhood of $\overline B(a)$.
2. For **every** $p\in P$, the remaining slice $Y_p\subset D(A(p))$ is connected and has the full area $A(p)$. There is a continuous function $\sigma:P\to\mathbb C$ with $\sigma(p)\in Y_p$ and $\sigma(p)=0$ for $s\le a$.

In the sufficient direction the map is exact and equivariant for the indicated rotations. In particular, a usable special case is that the deleted sets in the disks have area zero, the remaining slices stay connected, and $w=0$ remains allowed. Then the section is $\sigma(p)=0$. They can appear, merge or disappear as $p$ varies. The conclusion gives one embedding on the **whole** open ball, fixing the core.

**Theorem 2 (packing).** Under condition 2, $U=S\setminus E$ is bounded, connected and open. It admits symplectic embeddings in both directions with $S$. For $n\ge3$ and $R/2\le a<R$, a nonempty finite list of positive capacities $c_i$ packs into $U$ if and only if

$$
\sum_i c_i^n<R^n-a^n,\qquad \max_i c_i<R-a. \tag{1}
$$

Here and throughout, each closed ball has an embedding on a neighborhood, with disjoint closed images. The embeddings being tested in (1) are unrestricted. In particular,

$$
\boxed{\displaystyle
p_k(U)=\min\left\{1,\frac{k(R-a)^n}{R^n-a^n}\right\},\qquad
k_{\rm stab}(U)=\left\lceil\frac{R^n-a^n}{(R-a)^n}\right\rceil .} \tag{2}
$$

The second quantity is the first count from which every packing fraction is one. We prove the avoidance theorem below. The numerical law for the clean shell uses the **proofs** of two propositions of the September 2026 ball-packing preprint [1]. The new assertion is preservation under the stated family of deletions, together with the exact criterion for a relative embedding that preserves the actions. Section 5 gives a deleted set of Hausdorff dimension $2n$. It does not claim a separate selection-failure example. The continuous-section condition is a sufficient hypothesis for unrestricted packing, while the equivalence in Theorem 1 is exact for embeddings preserving all first actions.

## 2. Constructing the planar maps

Smooth dependence at $p_j=0$ means smoothness up to the coordinate faces, locally by extension. We use partitions of unity on $P$, obtained by restricting ordinary bump functions and normalizing a locally finite sum. All support conditions below are local in the parameter. For example a family supported locally in compact subsets of an open family $V_p$ has, near each parameter, support in one compact planar set contained in all the nearby $V_p$.

### 2.1. A relative enlargement step

Let $Y$ be any relatively open family of connected planar domains over $P$ of area $A(p)$. Suppose that $0<d(p)<c(p)<A(p)$ are smooth and we have a smooth family of area-preserving embeddings $F_p$ into $Y_p$ on neighborhoods of $\overline D(d(p))$. Here the family is defined on a relatively open neighborhood of the total closed disk family, and is area-preserving and injective on each such fiber neighborhood. We will extend it to neighborhoods of $\overline D(c(p))$, unchanged near the old closed disks.

Choose a smooth $b$ with $d<b<c$ so that $F_p$ is defined on neighborhoods of $\overline D(b)$. Indeed, each parameter has a neighborhood with a positive constant increment to $d$ that works by compactness and openness. Average those increments with a subordinate partition of unity. At each parameter the largest active increment works, hence so does the average. We often suppress $p$.

On the source plane take a nonnegative smooth radial density $\chi_p(t)$, supported strictly in $d<t<b$, with $\int_d^b\chi_p(t)\,dt=1$. Rescale a fixed bump on $(0,1)$. Transport it by $F_p$ and extend by zero to get $\widehat\chi_p$ of integral one. Indeed $dx\wedge dy=dt\wedge d\theta$ for angle $\theta$ of period one. Choose a nonnegative smooth density $\eta_p$ of integral one supported locally in compact subsets of $Y_p\setminus F_p(\overline D(b))$, with

$$
(c-b)\eta_p<1.
$$

To do this at one parameter, the available area is $A-b>c-b$. A smooth compactly supported cutoff between zero and one can have integral greater than $c-b$ by inner regularity. Normalize it to integral one. Its support remains admissible nearby by openness and continuous motion of the compact disk. The bound persists by strictness. A partition of unity in $p$ combines these choices.

Write $\omega=dx\wedge dy$ on the target plane and put

$$
\rho=1+(c-b)(\widehat\chi_p-\eta_p).
$$

This is positive, and $(\rho-1)\omega$ has integral zero and support locally compact in

$$
V_p=Y_p\setminus F_p(\overline D(d)).
$$

The latter is connected. The disk has a larger embedded collar in $Y_p$. A path between exterior points can be rerouted around the disk along a slightly larger concentric image circle, replacing the part between its first and last encounters with that circle. The larger circle can be taken close enough to exclude the endpoints from its enclosed disk.

**Relative primitive.** There are smooth one-forms $\alpha_p$ with support locally compact in $V_p$ and $d_w\alpha_p=(\rho-1)\omega$, where $d_w$ differentiates in the planar variable only. Here are details that also handle changes in the topology of the fibers. Locally in $p$, cover the common compact support by finitely many open rectangles with closures in $V_p$ and connect them by finite chains of overlapping rectangles inside $V_p$. Construct the chains at the central parameter using paths, then shrink the parameter neighborhood so their closures remain admissible. Split the two-form with a fixed partition on the rectangles. On a spanning tree of the rectangle overlap graph, transfer the integral of each leaf to its parent by subtracting that integral times a fixed unit-integral bump two-form in the overlap and adding it to the parent. Continue toward the root. All pieces now have integral zero.

For a resulting piece $f(x,y)\,dx\wedge dy$ on a rectangle, use a smooth unit-integral bump $h$ in its $x$-interval and set

$$
g(y)=\int_{\mathbb R} f(x,y)\,dx,\quad
L(x,y)=\int_{-\infty}^x(f(v,y)-h(v)g(y))\,dv,\quad
M(y)=\int_{-\infty}^y g(v)\,dv .
$$

Then $L\,dy-hM\,dx$ is a compactly supported primitive in that rectangle. The two zero-integral identities give vanishing near the far edges. Every operation depends smoothly on parameters. Sum the primitives and patch the local answers by a partition of unity in $p$. The vertical differential ignores those weights.

Extend by zero and use the planar Moser path

$$
\omega_\tau=((1-\tau)\rho+\tau)\omega,\qquad
\iota_{X_\tau}\omega_\tau=\alpha_p,\qquad 0\le\tau\le1 .
$$

Its vector field has compact support locally uniformly in the parameter, away from the old disk and the complement of $Y_p$. The flow exists throughout, preserves $Y_p$ and is the identity near the old disk. Since $\partial_\tau\omega_\tau+d_w\alpha_p=0$, its time-one map $\mu_p$ satisfies $\mu_p^*\omega=\rho\omega$.

The pullback by $\mu_p\circ F_p$ near $\overline D(b)$ is therefore $(1+(c-b)\chi_p(t))\,dt\wedge d\theta$. Define

$$
H_p(t)=t+(c-b)\int_0^t \chi_p(v)\,dv .
$$

This is strictly increasing, equals $t$ near $[0,d]$, and sends $b$ to $c$. Before applying $\mu_p\circ F_p$, send the new radial area $u$ to $H_p^{-1}(u)$, keeping the angle. This map is the identity at and near the center. The inverse derivative cancels the density, giving an area-preserving embedding through a neighborhood of $\overline D(c)$, unchanged near $\overline D(d)$. The neighborhood exists because the exterior cutoff misses the compact disk of area $b$ with local slack. This proves the step.

### 2.2. Starting and iterating

Assume condition 2. Since $\overline B(a)$ is compact in the allowed open set, a slightly larger closed concentric ball is allowed. We may choose the section smooth and zero for $s\le a+\delta$ for some $\delta>0$. Indeed, the continuous section is uniformly small just beyond the compact set $s\le a$, where the allowed family contains a uniform disk about zero in a thin band around $s=a$. Cut it off to zero in that band, using line segments in this disk. Approximate the modified section by a smooth one inside the open family using local constant values and a partition of unity. Take the approximation error below half the distance from the graph point to the relative complement, locally shrinking patches to achieve this. Keep only zero values on a smaller closed band and the core by choosing patches meeting them inside the region of vanishing.

The translated disks $w\mapsto w+\sigma(p)$ now supply an initial family on closed disks of smooth positive areas $d_0(p)$ with

$$
(a-s)_+<d_0(p)<A(p).
$$

At $s\le a$ use the slack around the core, elsewhere openness at $\sigma(p)$. Valid constant choices of area persist on neighborhoods and their weighted average works, since the admissible values are intervals. The maps are defined past the closed disks.

Apply the enlargement step successively with

$$
d_j=A-2^{-j}(A-d_0),\qquad d=d_j,\quad c=d_{j+1}.
$$

Every point with $t<A(p)$ lies strictly inside some stage, also on a parameter neighborhood. On that neighborhood all later embeddings agree there. Consequently the stabilized values give a smooth family

$$
F_p:D(A(p))\longrightarrow Y_p,\qquad F_p^*\omega=\omega .
$$

Any two points of a given disk occur together in a finite stage, proving injectivity. The family is the identity near $s+t\le a$. No uniform lower bound on a corridor width, no uniform bound on derivatives at the outer boundary, and no identification of different $Y_p$ was needed.

## 3. The symplectic lift and the converse

Use $\lambda=(x\,dy-y\,dx)/2$ on the last plane. The one-form $F_p^*\lambda-\lambda$ on each source disk is closed because $F_p$ preserves area. Its primitive $G(p,w)$ normalized to vanish at $w=0$ is smooth, by integration along the segment from zero to $w$. In the total $(p,w)$ space write

$$
F^*\lambda=\lambda+dG+\sum_j L_j\,dp_j,\qquad
L_j=\lambda_{F_p(w)}(\partial_{p_j}F_p(w))-\partial_{p_j}G .
$$

Use the exact suspension formula, also given with opposite coefficient notation in [2, Lemma 2.3],

$$
\Phi(z,w)=\big((e^{2\pi i L_j(p,w)}z_j)_{j=1}^{n-1},\,F_p(w)\big).
$$

Off the axes the primitive is $\Lambda=\lambda+\sum_j p_j\,d\theta_j$ with angles of period one. Thus

$$
\Phi^*\Lambda-\Lambda
=dG+\sum_j(L_j\,dp_j+p_j\,dL_j)
=d\left(G+\sum_j p_jL_j\right).
$$

The complex formula is smooth on all axes, and the equality extends there using the Cartesian primitive. The term $\partial_{p_j}G$ accounts also for mixed parameter derivatives. The output recovers $p$, then $w$ by fiber injectivity, then all $z_j$ by inverse rotations. This injective local symplectomorphism is an embedding. On the core and a neighborhood, the radial segments used for $G$ are inside the identity region of the initial disks, so all the corrections vanish.

Conversely, suppose an embedding as in condition 1 is given. It intertwines the Hamiltonian vector fields of the $p_j$, since the map is a local symplectomorphism and preserves their Hamiltonians. It thus commutes with their complete rotation flows on the source. At fixed $p$ it sends the last coordinate disk to $Y_p$ by a map independent of the first angles. This map is injective. If two last coordinates gave the same output in the last plane, a rotation of one input would match all output coordinates, contradicting injectivity. On the slice with $z_j=\sqrt{p_j/\pi}$ fixed, all first-coordinate area forms pull back to zero, since each image lies in a circle or a point. This proves preservation of planar area, including when some $p_j=0$. The resulting connected open image has area $A(p)$. No other open component can remain in $Y_p\subset D(A(p))$. Evaluating the last output coordinate at the same real $z_j$ and $w=0$ supplies the required continuous section, zero for $s\le a$. This proves Theorem 1.

## 4. The clean shell input and the exact threshold

First, $U$ is open and bounded. Its projection to $P$ has connected nonempty fibers. For $s\le a$ remove the closed disk of area $a-s$ from $Y_p$, interpreting area zero here as the center point. The exterior is connected by the collar argument in Section 2, also valid for a point. For $s>a$ keep the whole slice. The remaining factors are circles or points. The projection is open in the relative topology, since the coordinate maps $z_j\mapsto\pi |z_j|^2$ are open onto the half-line in its relative topology. A separation would give disjoint open projections covering the connected $P$. Also $|U|=(R^n-a^n)/n!$ by integration of the slice areas, with the coordinate axes of measure zero.

The map $\Phi$ restricts to an embedding $S\to U$ by injectivity and the fixed core. Inclusion gives $U\to S$. Thus these domains have identical symplectic capacities by monotonicity, and identical feasible lists for compact ball packings by composition. These conclusions hold for every $0<a<R$. We claim no surjective symplectomorphism between the two spaces.

Here is the exact external input for $a\ge R/2$ and $n\ge3$. In [1, proof of Proposition 5.3, (5.7) and p. 30] for $n\ge4$, and [1, proof of Proposition 6.7, (6.23) and p. 41] for $n=3$, a capacity $A_0\ge1/2$ is reserved in a unit target. Given smaller capacities $r_i$ with

$$
A_0+r_i<1,\qquad A_0^n+\sum_i r_i^n<1,
$$

the constructions put those smaller closed balls in $\{b<\pi\|x\|^2<1\}$ for a rational $b>A_0$. In dimension six the extra pairwise conditions $r_i+r_j<1$ follow from $r_i<1-A_0\le1/2$. The auxiliary rational choices use strict slack. The location of the reserved standard ball is essential. Merely knowing that a list including one more ball fits would leave the position of that ball uncontrolled.

Apply this with $A_0=a/R$ and $r_i=c_i/R$. Conjugating the embeddings by the matching source and target dilations of factor $\sqrt R$ cancels their symplectic scale factors. This proves sufficiency of (1) in $S$ and hence $U$. Conversely the compact images leave a nonempty open complement, which gives strict volume inequality. Adding the closed standard ball of capacity $a$ in $B(R)$ and using Gromov's two-ball obstruction [3, Theorem 1.1] gives $a+c_i<R$ separately for each image. One can shrink all source neighborhoods around the compact balls before composing or adding the central ball. This proves (1).

The supremal common capacity is $\min\{R-a,((R^n-a^n)/k)^{1/n}\}$. All smaller positive capacities are feasible. Taking the supremum proves (2), including the case in which the ratio inside the ceiling is an integer. No equality packing by closed balls at that limiting capacity is asserted.

## 5. Examples and attempts to falsify the hypotheses

**Full-dimensional obstacles.** Let $\epsilon=(R-a)/6$ and take a compact length-zero set $C\subset[1/4,3/4]$ of Hausdorff dimension one. Delete exactly the points with

$$
a+\epsilon\le s\le a+2\epsilon,\qquad
\epsilon\le t\le 2\epsilon,\qquad
\theta_w-\psi(p)\pmod 1\in C,
$$

where $\psi$ is any continuous real function, for example $p_1/R$. This set is compactly inside the shell. Each affected slice loses area zero. The deleted radial segments lie away from both the center and the outer boundary, so every affected slice remains connected, and the zero section works. Each torus of fixed positive actions in the indicated band meets the deletion. Keeping only complete moment tori would lose positive volume. The slice topology also changes at the ends of the band.

For completeness, start with $[0,1]$ and at step $j\ge1$ keep two end intervals of length $\ell_j=2^{-j}/(j+1)$ in each interval of the previous step, with $\ell_0=1$. The lengths at step $j$ total $1/(j+1)$. Give each level-$j$ interval mass $2^{-j}$ and rescale the limiting set into $[1/4,3/4]$. Before rescaling, an interval of length $\ell_{j+1}<r\le\ell_j$ meets at most two level-$j$ intervals. Its mass is at most $2^{1-j}\le K_\gamma r^\gamma$ for every fixed $0<\gamma<1$, because the exponential decay dominates the polynomial factor. Rescaling changes only the constant. For the smooth choice $\psi=p_1/R$, restrict the remaining $2n-1$ coordinates (the first $n-1$ actions and angles and $t$) to a small closed box inside the bands away from axes and angular seams. The product of normalized Lebesgue measure on that box and the Cantor measure has mass $O(r^{2n-1+\gamma})$ on radius-$r$ balls, also after the smooth change of coordinates with bounded inverse derivative there. Summing over covers shows dimension at least $2n-1+\gamma$ for all such $\gamma$. The deleted set therefore has dimension $2n$, and it lies in $\partial U$ because it is closed with empty interior in the shell.

**Why the section condition is explicit.** Connected fibers and fiberwise area alone are not used as a substitute for a continuous section. The proof only asserts the sufficient condition in Theorem 1. This keeps the local theorem separate from possible selection obstructions for action-preserving maps.

**Volume alone misses the pointwise condition.** Deleting a closed planar disk of positive area away from the core and $w=0$ at one fixed interior action vector, with its first angles unrestricted, costs zero total volume. The slice at that action has too little area for the converse in Section 3. Likewise, deleting a full separating circle in a slice can have zero planar area yet disconnect it.

**Quantifiers.** For $R=1$, $a=1-1/m$ and integers $m\ge2$, the first stable count is exactly $m^n-(m-1)^n$. This is unbounded as the shell varies. Each fixed shell in the theorem has only finitely many deficits. PC-7524 asks for infinitely many deficits for the same bounded connected open target. That existence question remains open here. No estimate for Euclidean arrangements of centers or for span-restricted embeddings enters the proof.

## 6. Scope and sources

The geometric input here is the compatible enlargement in Section 2. It constructs the family required by the suspension even when holes appear in individual fibers. The necessity argument uses only the rotations, planar area and continuity. The packing corollary invokes [1] and [3] as external mathematical results. No formal verification of those results is claimed here.

1. OpenAI, [*Symplectic Ball Packings in Higher Dimensions*](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/Symplectic-Ball-Packings-in-Higher-Dimensions-September-23-2026/paper.pdf), September 23, 2026. See especially the final transfers in the proofs of Propositions 5.3 and 6.7. The compactly supported primitive calculation on a rectangle is also a standard device used in the proof of Lemma 2.4 there.
2. Dave Goel, [*Ellipsoid Filling Breaks the Irrationality Barrier in Symplectic Ball Packing Across All Dimensions*](https://hexagonmath.org/pdf/2612.02285v1), Lemma 2.3. Section 3 verifies the required suspension directly. No global filling claim from that preprint is assumed.
3. Kyler Siegel and Yuan Yao, [*On Symplectic Packing Problems in Higher Dimensions*](https://arxiv.org/pdf/2312.13224v1), Theorem 1.1 for the two-ball obstruction. Their stabilized sources involving a closed surface are different from the round sources here.
4. Huai-Ming Yu, [Physics Commons #14185](https://github.com/OpenRSI-Foundation/physics-commons/issues/14185), [fixed proof](https://github.com/hmyuuu/OP/blob/f3145921b4ff1cea0661f2ed44cc25b0803bbd90/problems/pc-007524-equal-ball-symplectic-packing-stability-above-dim-4/proof.md), Theorems A–C. Yu treats convex and finitely triangulated moment regions and a span restriction on a different target. The clean shell already has convex moment interior. The deletions in Section 5 break the last circle symmetry. Transferring a packing from a full-volume model requires constructing such a model, which is the issue addressed here. No theorem from that submission is assumed.
5. P. Haim-Kislev, R. Hind and Y. Ostrover, [*On the Existence of Symplectic Barriers*](https://arxiv.org/pdf/2301.01822v2), Theorem 1.3 and Proposition 1.6, and [*Quantitative Results on Symplectic Barriers*](https://arxiv.org/pdf/2404.19396v1), Theorem 1.2. Their results on grids and linear subspaces show why a null deletion alone cannot justify preservation of capacities. Here the avoidance map is relative to the core and uses the specific slice conditions.
6. D. Cristofaro-Gardiner and R. Hind, [*Boundaries of open symplectic manifolds and the failure of packing stability*](https://arxiv.org/pdf/2307.01140v2), Theorem 1.1 and Proposition 6.1. O. Edtmair, [*Packing stability and the subleading asymptotics of symplectic Weyl laws*](https://arxiv.org/pdf/2509.15390v1), Theorem A and Section 1.6. D. Cristofaro-Gardiner, [*Symplectic Weyl Laws*](https://doi.org/10.1137/25M1807277), Section 4. These explain the four-dimensional background and the higher-dimensional question. We do not assume a higher-dimensional analogue of the embedded contact homology obstruction or settle the suggested product with a disk.
7. Liang Song, [*Explicit Hamiltonian Ball Packings: General Capacities, Higher Dimensions and the Siegel–Yao Criterion*](https://zenodo.org/records/24209739/files/p2-main.pdf?download=1), version 1.2.0, Paper II, Theorem 3.3. Its explicit inclusion of the distinguished ball in that theorem is stated for $n\ge4$. For the clean shell we use the two geometric transfers in [1], including the one in real dimension six.
