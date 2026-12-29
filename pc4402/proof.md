# Large Dirichlet gaps after removal of a compact set of prescribed logarithmic capacity

## 1. Statements

Let $D$ be any bounded connected open subset of the plane. Write $\lambda_i$ for its Dirichlet eigenvalues in increasing order with multiplicity, starting at $i=1$. For a compact set $K\subset D$ write $\mu_i(K)$ for those of $D\setminus K$, and put $g_i=\lambda_{i+1}-\lambda_i$. We always use the form domain $H^1_0$ of the actual open set. Zero extension to a containing square gives compactness of the form embedding and domain monotonicity gives $\mu_i\ge\lambda_i$. There is no regularity assumption on either boundary.

For a fixed $c>0$ consider the following space with the Hausdorff distance:

$$
\mathcal X_c(D)=\{K\subset D: K\text{ compact},\ \mathrm{cap}_{\log}K=c\}.
$$

Assume the space is nonempty. For example, any closed disk of radius $c$ in $D$ qualifies. A residual assertion here means one valid on a countable intersection of relatively open dense sets **in this space**.

**Theorem 1 (prescribed capacity).** Fix any sequence of indices $n_j\to\infty$ for which $g_{n_j}\to\infty$. For a residual set of $K\in\mathcal X_c(D)$ the following hold together.

1. $\dim_H K=0$, the open set $D\setminus K$ is connected, and $\mu_i(K)>\lambda_i$ at **every** index.
2. Along a subsequence of the specified indices, both endpoints of the gap move by $o(g_{n_j})$. In particular
$$
\frac{\mu_{n_j+1}(K)-\mu_{n_j}(K)}{g_{n_j}}\longrightarrow 1.
$$
The two gaps overlap in an interval of length $(1-o(1))g_{n_j}$.

In fact, for any fixed $N_j\in\mathbb N$ and $b_j\to+\infty$ there are generically infinitely many $j$ with
$$
\max_{1\le i\le N_j}(\mu_i(K)-\lambda_i)<b_j. \tag{1}
$$
The residual set may depend on the sequences. Countably many prescribed tests can be imposed together.

**Corollary.** For each fixed $w_n>0$ tending to infinity, generically
$$
\limsup_n\frac{\mu_{n+1}-\mu_n}{w_n}
\ \ge\ \limsup_n\frac{g_n}{w_n}.
$$
For a positive right side, choose a subsequence on which $g_n/w_n$ approaches its limsup and apply the Baire construction with the endpoint tolerance $b_j=\sqrt{w_{n_j}}$. Since $w_n\to\infty$, the density step is unchanged, and $b_j/w_{n_j}\to0$. The zero case is immediate. In particular this applies to $w_n=\log(n+1)$. Since any fixed nonempty bounded open set contains a square and is contained in a square, comparison with the two square spectra gives eigenvalues comparable to $n$. Thus logarithms of the corresponding eigenvalues give the same limsup comparison.

For rectangles with rational squared aspect ratio, right isosceles triangles, equilateral triangles and their halves cut along an altitude, the right side for this logarithmic weight is positive. The [second part](thin-sets.md) proves the parent bound and a separate deterministic result for every sufficiently high energy interval $[X,2X]$ under a covering hypothesis. That hypothesis is not imposed on the obstacles in Theorem 1.

## 2. Energy and topology

Use natural logarithms. For a nonempty compact $F$ set
$$
I(\nu)=\iint\log\frac{1}{|x-y|}\,d\nu(x)d\nu(y),\qquad
V(F)=\min_{\nu\in\mathcal P(F)}I(\nu),\qquad
\mathrm{cap}_{\log}F=e^{-V(F)},
$$
where $\mathcal P(F)$ denotes Borel probabilities and an infinite minimum gives capacity zero. Finite energy excludes atoms. On a fixed bounded region the kernel is bounded below. Truncating it above gives continuous kernels, hence weak lower semicontinuity of energy and existence of minimizers by compactness. If $F_m\to F$ in Hausdorff distance, weak limits of minimizing probabilities are supported on $F$. Taking a subsequence attaining the lower limit shows $V(F)\le\liminf V(F_m)$. Thus logarithmic capacity is upper semicontinuous.

The nonempty compact subsets of $\overline D$ form a compact metric space in Hausdorff distance. Containment in $D$ is open, and capacity equal to $c$ is a countable intersection of open sets since capacity at least $c$ is closed and capacity less than $c+1/k$ is open. Hence $\mathcal X_c(D)$ is completely metrizable and Baire. We will only use **upper** semicontinuity of each $\mu_i$ on this space. Approximate the first $i$ trial vectors in $H^1_0(D\setminus K)$ by smooth compactly supported functions there, with arbitrarily small error in the largest Rayleigh quotient of their span. Their supports miss all sufficiently close obstacles, which proves the assertion by min-max. This argument also covers disconnected intermediate open sets.

Two elementary facts about logarithmic energy will be useful. Dilation by $s>0$ subtracts $\log s$ from the energy of a probability. Also, if a point $x$ is replaced by normalized arclength on its radius-$r$ circle, the mean kernel against $y$ is
$$
\log\frac1{\max\{r,|x-y|\}}. \tag{2}
$$
Indeed, factor out the larger radius and integrate the real part of the power series for $\log(1-z)$, using integrability of the logarithmic singularity at equality (or the integral of $\log|2\sin(t/2)|$). This gives self-energy $\log(1/r)$ for the uniform circle. Averaging over radii gives the corresponding nonincrease of energy under convolution with a uniform disk, by averaging the two variables in turn. For completeness, the circle minimizes energy on its closed disk. After scaling to the unit disk, contract any finite-energy probability by a factor $s<1$. On that smaller disk $|z-w|\le |1-z\bar w|$, and integrating $-\log|1-z\bar w|$ gives $\sum_{m\ge1}|\int z^m\,d\nu|^2/m\ge0$. Let $s\uparrow1$. This proves the disk example in Section 1.

## 3. A grid approximation with exact capacity

**Lemma.** Fix $K_0\in\mathcal X_c(D)$ and a relative Hausdorff neighborhood $U$ of $K_0$. There are $a>0$ and, for all sufficiently small mesh sizes $h>0$, finite unions $F_h\in U$ of disjoint closed disks with the following properties.

- Their centers belong to a square grid of spacing $h$ in a common compact subset of $D$. Their number is $O(h^{-2})$ and their common radius is at most $r_h=\exp(-a/h^2)$.
- For each **fixed** $N$,
$$
\limsup_{h\downarrow0}\max_{i\le N}\big(\mu_i(F_h)-\lambda_i\big)
\le 2\pi/a. \tag{3}
$$

*Proof of the geometric part.* Choose a sufficiently small $\eta>0$ so the closed $4\eta$-neighborhood of $K_0$ lies inside $D$ and every member of $\mathcal X_c(D)$ at distance less than $4\eta$ from $K_0$ belongs to $U$. Dilate a minimizing probability on $K_0$ by a factor $s>1$ so close to one that all points move less than $\eta/3$. Smooth it by convolution with a uniform disk of radius less than $\eta/3$. The resulting probability $\nu$ has a bounded planar density, say at most $B$, is supported within distance $\eta$ of $K_0$ and satisfies
$$
I(\nu)\le -\log c-\log s.
$$
Choose $a>0$ with $aB<\tfrac12\log s$. This choice is independent of all spectral indices.

Select the grid cells whose closures meet $K_0$ or $\mathrm{supp}\,\nu$. Use half-open cells to assign masses $m_i=\nu(Q_i)\le Bh^2$ to their centers $z_i$. At first put a closed disk of radius $r_h$ at every selected center, including those with zero mass. For small $h$ all these disks are disjoint and their union is within Hausdorff distance $2\eta$ of $K_0$. This remains true under any common radius reduction.

The probability giving mass $m_i$ uniformly to circle $i$ has energy, by (2),
$$
\frac{a}{h^2}\sum_i m_i^2+\sum_{i\ne k} m_i m_k\log\frac1{|z_i-z_k|}.
$$
The first term is at most $aB$. The second tends to $I(\nu)$. In fact, use the kernel of the cell centers for points in different cells and zero for points of the same cell. Off the diagonal it converges pointwise. In different cells $|x-y|\le(1+\sqrt2)|z_i-z_k|$ because center separation is at least $h$. A constant plus $\log^+(1/|x-y|)$ dominates the absolute values, and is integrable. This proves convergence. In particular the union has capacity strictly greater than $c$ for all sufficiently small $h$.

For each such $h$, reduce all radii together to achieve capacity exactly $c$. Here is why intermediate values are attained. At positive radii close to a given one, mapping each disk by homothety about its center changes all nonzero pair distances by factors tending uniformly to one, using the positive separation between disks. Pushing probabilities both ways proves continuity of the minimum energy. As the radius $\rho$ goes to zero, if there are $L$ disks then the same-disk mass of any product probability is at least $1/L$. Its contribution is at least $L^{-1}\log(1/(2\rho))$ for small $\rho$, while the remaining kernel is bounded below. Thus capacity tends to zero. This proves the geometric assertion for the resulting $F_h$.

*Proof of the spectral part.* At each selected center take the radial cutoff equal to zero through distance $2r_h$, one from distance $h^2$ on, and linear in the logarithm of distance in between. Combine them into a single function $\chi_h$ equal to one elsewhere. Their outer disks are disjoint for small $h$. The exceptional area is $O(h^2)$, and direct integration gives energy per annulus
$$
\frac{2\pi}{\log(h^2/(2r_h))}=\big(2\pi/a+o(1)\big)h^2. \tag{4}
$$
The cutoff vanishes on a neighborhood of $F_h$ even after the radius adjustment.

Let $E_i$ be the span of the first $i$ orthonormal eigenfunctions on $D$. On the compact region of the cells the unit sphere of $E_N$ is uniformly bounded and equicontinuous by interior smoothness and finite dimensionality. Uniformly for its unit vectors $u$,
$$
\|\chi_hu\|_2^2=1-o(1),\qquad
\int |u|^2|\nabla\chi_h|^2\le 2\pi/a+o(1).
$$
For the second estimate, multiply (4) by the supremum of $|u|^2$ on each cell. The sum of those suprema times $h^2$ is at most $\int_D |u|^2+o(1)$ by uniform continuity and the total area bound. Outer disks lie inside their cells.

For a unit $u\in E_i$, $i\le N$, the weak equation tested against $\chi_h^2u$ gives
$$
\int|\nabla(\chi_hu)|^2
=\mathrm{Re}\langle-\Delta u,\chi_h^2u\rangle+\int |u|^2|\nabla\chi_h|^2
\le\lambda_i+2\pi/a+o(1),
$$
using $\|-\Delta u\|_2\le\lambda_i$. Multiplication is injective on $E_N$ for small $h$ and maps it into $H^1_0(D\setminus F_h)$ by cutoff and approximation. Min-max on each image $\chi_h E_i$ now proves (3). The term from division by the squared norm tends to zero for fixed $N$. No uniform limit as $N$ grows is required. $\square$

## 4. From finite prefixes to one fixed connected domain

For each $J$ consider
$$
\mathcal U_J=\bigcup_{j\ge J}\ \bigcap_{i\le N_j}
\{K\in\mathcal X_c(D):\ \mu_i(K)<\lambda_i+b_j\}.
$$
These sets are open by Section 2. In any nonempty relative neighborhood apply the lemma, **first** obtaining $a$, **then** choosing $j\ge J$ with $b_j>2\pi/a+1$, **finally** taking the mesh small enough for (3) at $N=N_j$. This proves density. Baire's theorem gives (1) on the intersection. Use $N_j=n_j+1$ and $b_j=\sqrt{g_{n_j}}$ after dropping any initial zero gaps. Both endpoint shifts belong to $[0,b_j)$ infinitely often. The difference of shifts has absolute value at most $b_j$, and the shared interval has length at least $g_{n_j}-b_j$.

For every pair of positive integers $m,k$ the compacta admitting a finite open-disk cover with diameters below $1/k$ and sum of the $1/m$ powers of the diameters below $1/k$ form a relatively open set. The lemma gives density, using $O(h^{-2})$ disks of radius $2e^{-a/h^2}$. Intersecting gives Hausdorff dimension zero, in particular $\mathcal H^1(K)=0$.

For clarity, removing such a compactum leaves $D$ path connected. Within an open ball contained in $D$, join two points outside $K$ to an intermediate point of the ball by line segments. From either endpoint the radial projection of $K$ to the unit circle has length zero, since the endpoint has positive distance to $K$ and that projection is Lipschitz there. The intermediate points in these exceptional directions have area zero by polar coordinates. One can therefore choose both segments to miss $K$. Chain finitely many overlapping balls along a path in $D$, choosing points outside $K$ in the open overlaps. This proves connectedness.

## 5. Why every ordered eigenvalue can move strictly

We give the details to distinguish a spectral change caused by the obstacle from the removal of a polar set.

**Testing with a measure.** Every probability $\sigma$ of finite logarithmic energy supported on $K\subset D$ defines a continuous functional on $H^1_0(D)$. Indeed for a smooth compactly supported test function $v$, integrate the radial derivative from $x$ along rays to infinity and average in angle to get
$$
|v(x)|\le (2\pi)^{-1}\int_D\frac{|\nabla v(y)|}{|x-y|}\,dy.
$$
The potential $\int |x-y|^{-1}\,d\sigma(x)$ belongs to $L^2(D)$. To see this, for $x\ne z$ the integral over $D$ of $1/(|x-y||z-y|)$ is at most $C_D(1+\log^+(1/|x-z|))$. On balls of radius $|x-z|/2$ at the two singularities, bound the other inverse distance by $2/|x-z|$ and integrate. On the rest use half the sum of the two squared inverse distances. Integration against $\sigma\otimes\sigma$ proves the claim, as the diagonal has zero mass. Cauchy–Schwarz now proves continuity. This functional annihilates the zero extensions from $H^1_0(D\setminus K)$. On a parent eigenfunction smooth near $K$ it gives the ordinary integral, by inserting a smooth cutoff equal to one near $K$ and approximating the remaining part away from $K$.

**An open dense condition.** Fix a parent eigenspace $E$ at eigenvalue $\lambda$, using real functions. Call an obstacle bad for $E$ if some unit $u\in E$ and some minimizing probability $\sigma$ on $K$ satisfy $\int |u|^2\,d\sigma=0$. The bad set is relatively closed. Along a convergent sequence take subsequences converging on the unit sphere of $E$ and weakly for the probabilities. The supports lie eventually in a compact subset of $D$. The limiting probability is a minimizer since its energy is at most $-\log c$ by lower semicontinuity and at least $-\log c$ by the **fixed** capacity of the limit. The integral passes to the limit by local uniform convergence.

No obstacle $F_h$ from the lemma is bad once its radii are sufficiently small for this $\lambda$. First, a minimizing measure on a finite disjoint union of disks is carried by their boundary circles. If the measure charged the interiors, restrict a positive portion to a region with positive distance to the edges and replace each point of that portion by a uniform circle of a common smaller radius $t>0$ about it. Formula (2) applied in turn to each variable shows no increase of any interaction and strict decrease for pairs of replaced centers less than $t$ apart. Such pairs have positive product mass by a finite cover with sets of diameter less than $t$. This contradicts minimality.

Second, a nonzero $u\in E$ cannot vanish on a whole one of these circles. On the enclosed disk its Dirichlet Rayleigh quotient would be $\lambda$ if the restriction were nonzero, whereas the first disk eigenvalue exceeds $\lambda$ by scaling for small radii. Vanishing throughout the disk would force vanishing on connected $D$ by interior analyticity of Helmholtz solutions. Hence on each circle the real analytic restriction has only finitely many zeros. A finite-energy probability has no atoms and cannot be supported on their finite union. The lemma now gives density of the good set.

Intersect these good sets over the countably many parent eigenspaces. No nonzero parent eigenfunction belongs to the extended form domain of the perforated set. Indeed if one did, testing it against restrictions of a minimizing probability to positive-mass Borel subsets, normalized to probabilities, would force it to vanish almost everywhere for that measure. These restrictions still have finite energy because the kernel is bounded below on the compact support.

Finally, if $\mu_i=\lambda_i$, take a nonzero vector in the extended span of the first $i$ perforated eigenfunctions orthogonal to the first $i-1$ parent eigenfunctions. Its Rayleigh quotient is at most $\lambda_i$, and expansion in the parent basis forces the quotient to equal $\lambda_i$ and the vector to lie in that parent eigenspace. This is impossible, including at repeated eigenvalues. Intersecting with the residual sets of Section 4 finishes Theorem 1. $\square$

## 6. Scope

All gaps above are in eigenvalue units for the homogeneous Dirichlet Laplacian. Neither a hypothesis on the mean Weyl spacing nor a continuity assertion for the whole spectrum under Hausdorff convergence enters the proof. The genericity concerns obstacles of a specified positive capacity in a given parent. It does not imply genericity among smooth or simply connected domains. The separate thin-obstacle theorem in thin-sets.md gives a deterministic high-shell statement under a covering hypothesis, and its affine-stretch corollary gives a residual irrational-rectangle family. The universal question and the Lipschitz Neumann case remain open. See [sources and comparison](sources.md) for the relation to earlier work.
