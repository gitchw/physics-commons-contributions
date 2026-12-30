# Radius, annular occupation and the volume of stationary sandpile avalanches in three dimensions

## 1. Results

Take the local limit of uniform recurrent sandpiles on wired cubes in $\mathbb Z^3$, with stable heights 0 through 5. Add a grain at 0. Let $A$ consist of all sites toppled at least once, $V=|A|$, and $U$ be the total number of topplings, counting multiplicity. Throughout,
$$
 B_s=\{x\mid \|x\|_\infty\le s\},\qquad
 \rho(F)=\max_{x\in F}\|x\|_\infty,\qquad \rho(\varnothing)=0,\qquad R=\rho(A).
$$
Define
$$
 D_r=\{x\mid r/4\le\|x\|_\infty\le 3r/4\},\qquad
 p(r)=\Pr(R\ge r),\qquad
 q(r)=\frac{1}{|D_r|}\sum_{x\in D_r}\Pr(x\in A),\qquad v(n)=\Pr(V\ge n).
$$
Thus $q$ is the probability that a site sampled independently and uniformly from a fixed annulus topples. Use integer $r\ge4$ and round tail thresholds upward when necessary. Constants can change between displays. The notation $\asymp$ denotes comparison by fixed positive constants.

**Theorem 1.** There is a constant $C$ and, for every $M>0$, a constant $C_M$ such that
$$
 p(r)\le C/r,\qquad
 \Pr(R\ge r,\ |A\cap D_r|\le t r^3)\le C_M t^M/r
 \quad (0<t\le1). \tag{1}
$$
The same sparse-crossing bound holds for the event that *some* wave reaches radius $r$ and has at most $tr^3$ sites in $D_r$. This stronger formulation allows the other waves to be arbitrary.

**Theorem 2.** For a positive probability function $f$, write $b_-(f)$ and $b_+(f)$ for the liminf and limsup, respectively, of $-\log f(k)/\log k$ along integers. For each sign separately,
$$
 b_\pm(p)=b_\pm(q)=3 b_\pm(v). \tag{2}
$$
Consequently the radius, annular toppling and cluster-volume tail exponents exist simultaneously. If the pointwise toppling exponent $\theta$ of Járai, Redig and Saada [JRS, §6.2] exists in the logarithmic sense of [BHJ, after Theorem 1.1], namely
$$
 \Pr(x\in A)=\|x\|_\infty^{-1-\theta+o(1)}\quad (\|x\|_\infty\to\infty),
$$
then the limit asked for in PC-91373 exists and equals $1+\theta$. The hypothesis concerns all distant sites. We do not deduce pointwise convergence from an annular average.

**Companion estimates.** Let $\alpha$ be the nonintersection exponent in [LLS, Proposition 2.1], and let $W_{\rm last}$ be empty when no site topples. Then
$$
 \Pr(\rho(W_{\rm last})\ge r)\asymp r^{-(1+\alpha)},\qquad
 \Pr(|W_{\rm last}|\ge n)\asymp n^{-(1+\alpha)/3}. \tag{3}
$$
Thus for the whole avalanche, with constants adjusted for small positive thresholds,
$$
 c r^{-(1+\alpha)}\le p(r)\le C/r,\qquad
 c n^{-(1+\alpha)/3}\le v(n)\le\Pr(U\ge n)\le Cn^{-1/3}. \tag{4}
$$
The radius lower bound is already in [LLS, Theorem 1.5]. We do not prove existence of any of the limits in (2) unconditionally, or identify the exponent of $U$.

## 2. A two-root estimate with an escape factor

In $B_N$ with exterior wired to a sink, take $N\ge 2r$. Allow additional sink vertices $K\subset B_{r/8}\setminus\{0\}$. Wire these to the sink and then wire 0 to that same root. Sample the uniform spanning tree (UST) of the quotient, retaining edge labels. Split the roots back apart and write $T$ for the component of 0. Its law is denoted by $\mathbb P_K$. Equivalently Wilson's algorithm stops walks at 0 (red), the exterior or $K$ (blue), or the paths already built, inheriting their colour. See [H, §§2.1–2.2] and [LLS, §2.3]. Distinct edges to the wired vertex retain their multiplicities.

For ordinary simple random walk $S$ with law $P_z$, let $\sigma_b$ be the first exit from $B_b$, $b=\lfloor r/16\rfloor$, and put
$$
 e(K)=P_0\{S[1,\sigma_b]\cap(K\cup\{0\})=\varnothing\}.
$$
We work first with sufficiently large $r$. For $\|y\|_\infty\ge r/4$,
$$
 P_y\{\text{hit 0 before }K\text{ or exit from }B_N\}
 \le C e(K)/r. \tag{5}
$$
Indeed, reverse each first-hit trajectory. The reversed paths start at 0, have no positive-time visit to $K\cup\{0\}$, and end at $y$, with the same weight $6^{-\text{length}}$. Sum over lengths, stop the reversed walk at $\sigma_b$, and drop subsequent constraints. The remaining expected visits to $y$ are at most $C/r$ by the standard three-dimensional walk Green estimate $G_{\rm rw}(z,y)\le C/(1+\|z-y\|_\infty)$, since $\|z\|_\infty\le b+1$ at that exit. We use the ordinary visit-count normalization here, as opposed to the factor $1/6$ in Dhar's formula. The Green estimate also follows from the hitting estimate in [LLS, (2.3)] by translation and transience.

We will prove the uniform estimate
$$
 \mathbb P_K(\rho(T)\ge r)\le C e(K)/r. \tag{6}
$$
We will sum the first-attachment probabilities while retaining the factor in (5), even when a previous mesh has unusually hard-to-hit paths.

### A local hitting input

Use Euclidean balls $E(z,u)$ for this paragraph and the local trials below. Let $\gamma_z$ be the loop erasure of a walk from $z$ stopped on hitting the blue roots alone. Suppose these roots are farther than $2L$ from $z$. For any $J\ge1$ there are $a_J>0$ and $C_J<\infty$ such that for $1<s<L$, except with probability at most $C_J(s/L)^J$,
$$
 \sup_{w\in E(z,s/2)}
 P_w\{\text{avoid }\gamma_z\text{ until and including exit from }E(z,L)\}
 \le C_J(s/L)^{a_J}. \tag{7}
$$
Here the test walk is independent. [SS, Lemma 3.2] controls avoidance from $z$ of the part of the loop erasure in $E(z,L)\setminus E(z,s)$, simultaneously for all stopping indices for which the loop erasure leaves the outer ball. The stopped walk can be extended as an ordinary walk, so the estimate applies at its blue-root stopping index. Avoidance of this annular part is harmonic as a function of the starting site inside $E(z,s)$. The interior Harnack inequality gives (7), as in [SS, §3.1]. Avoiding the whole path is a smaller event. Here $E(z,u)$ is the closed Euclidean lattice ball, with exit on its exterior vertex boundary as in [SS].

### Meshes and the first red attachment

We prove more than (6). Fix $D>0$. There is an integer $m_0(D)$ such that for $m_0(D)\le m\le r$, if $\Lambda_0$ is *any* translate of the grid of spacing $\lfloor r/m\rfloor$ intersected with $D_r$, then
$$
 \mathbb P_K(\rho(T)\ge r,\ T\cap\Lambda_0=\varnothing)
 \le C_D \frac{e(K)}r m^{-D}. \tag{8}
$$
All translates are by lattice vectors. The construction varies the resolution as in [LLS, §§3–4]. Here all starts stay away from the origin and we count the first red attachment at **any** start, before red paths can help later walks.

Set $m_j=16^j m$ and use levels $0\le j\le j_{\rm end}$, where $j_{\rm end}$ is the largest index with $m_j\le r$. Define
$$
 a_j=\tfrac12-2^{-j-2},\quad
 h_j=\lfloor r/m_j\rfloor,\quad
 w_j=(a_{j+1}-a_j)r=2^{-j-3}r,\quad
 s_j=8r/m_j,\quad L_j=r/\sqrt{m_j}.
$$
Level $j$ consists of a translate of $h_j\mathbb Z^3$ restricted to $a_j r\le\|z\|_\infty\le3r/4$. Denote it by $\Lambda_j$. Process the levels in increasing order, then process every site of $\|z\|_\infty=r$ as a terminal level. Skip sites already explored. Within each level fix the order in advance. Finish Wilson's algorithm in any order. There are at most $C m_j^3$ starts at level $j$ since $h_j\ge r/(2m_j)$. The next level also has at most $C' m_j^3$ starts, including when it is terminal since $r<16m_{j_{\rm end}}$.

A red path to distance $r$ meets the terminal shell. On a crossing, if no site on level zero is red, a first red attachment must therefore occur by the end of the terminal level. Until this attachment, every explored branch is blue and the only red vertex is 0. For an attachment at a new start its walk must actually hit 0 before the existing blue set. The walk does not get to use any other red target.

For each $j$, consider histories up to the end of level $j$ with no red attachment. Each $z\in\Lambda_j$ then has its full path to a blue root already exposed. Call such a history bad if at least one of these paths fails the conclusion of (7) at $s_j,L_j$. Its **unconditional** probability, including the no-red requirement, is at most
$$
 C_J m_j^3(8/\sqrt{m_j})^J. \tag{9}
$$
To see this, couple to Wilson's algorithm with just the blue roots, using the same walks in the same order. Prior to a hit of 0 by a walk in the original exploration, the blue paths coincide in the two algorithms. In the blue-only algorithm the path from each fixed $z$ to its root has the marginal law in (7), by starting there first in Wilson's algorithm. The roots are at distance at least $r/8$ from $z$, larger than $2L_j$ once $m_0$ is large. A union bound proves (9). No conditional law of a path given avoidance of 0 was used.

Consider a possible first red attachment at a particular start of level $j+1$, with the terminal shell interpreted as the level after $j_{\rm end}$. Condition on the history just before this walk. If the history through level $j$ was bad, (5) still bounds the conditional probability of this attachment by $C e(K)/r$. Any additional blue paths only reduce the walk's chances.

On a good history through level $j$, the new walk starts at norm at least $a_{j+1}r$. To hit 0 it must first enter the band of width $w_j$ between the two inner mesh boundaries. Stop at its first site of norm at most $a_jr+3w_j/4$. The norm there is at least $a_jr+3w_j/4-1$. From this site run
$$
 k_j=\lfloor w_j/(16L_j)\rfloor
$$
successive trials, each up to exit from $E(z,L_j)$, with $z$ a closest grid point of level $j$ to the current site. A trial fails for the red walk if it touches blue. To check the geometry, $w_j/L_j=2^j\sqrt m/8$, which can be made uniformly large. A nearest point of the unrestricted grid is within $\sqrt3 h_j<s_j/2$ and $s_j/L_j=8/\sqrt{m_j}$. Each trial displaces the walk by at most $2L_j$, including the exit step, also bounding displacements during the trial. Thus the total displacement is at most $w_j/8$. The starting sites of all trials remain inside the band with margin at least $w_j/8$ on each side, for sufficiently large $m_0$. Their chosen grid points belong to $\Lambda_j$. The walk still has norm at least $r/4$ after the trials.

Choose $J$ first, then $m_0$ so that the right side of (7) is at most $1/2$. Successive applications of the strong Markov property bound the probability of avoiding blue through the trials by $2^{-k_j}$. Applying (5) at the end bounds the conditional probability of the first red attachment by $C 2^{-k_j} e(K)/r$. This argument only needs the paths from level $j$, even if more blue vertices have been exposed.

Summing over the possible first red starts after the initial grid gives the bound
$$
 \frac{C e(K)}r \sum_{j=0}^{j_{\rm end}}
 m_j^3\left(C_J m_j^{3-J/2}
       +\exp(-c\,2^j\sqrt m)\right).
$$
Here the factor $8^J$ is absorbed in $C_J$. For $J>2(D+6)$ the first series is $O_D(m^{-D})$, and the same holds for the second since $2^j\sqrt m\ge m_j^{1/4}$. This proves (8). With $m=m_0(1)$ fixed, the probability of a first red attachment on the initial grid is at most $C m^3 e(K)/r$ by (5). This gives (6) for large $r$.

### Random shift and small occupation

Write $F_t=\{\rho(T)\ge r,\ |T\cap D_r|\le tr^3\}$. We claim
$$
 \mathbb P_K(F_t)\le C_M e(K)t^M/r \qquad(0<t\le1) \tag{10}
$$
for large $r$. A crossing contains at least one site of $D_r$, so take $t\ge r^{-3}$. Choose $D=3M$, and for small $t$ put $m=\lfloor t^{-1/3}/4\rfloor$. Then $m\le r$ and $m\ge m_0(D)$ for all sufficiently small $t$ depending only on $M$. For larger $t$, (6) suffices with an adjusted constant.

Shift the first grid uniformly modulo $h_0$ in each coordinate, independently of the forest. Conditional on any forest in $F_t$, the chance that this grid meets $T$ is at most
$$
 |T\cap D_r|/h_0^3\le 8tm^3\le 1/8.
$$
Independence holds because the forest law is the same for every fixed order in Wilson's algorithm. Thus $\tfrac78\mathbb P_K(F_t)$ is at most the average over shifts of the left side of (8). This proves (10).

## 3. Transferring the bounds to all waves

Let $\nu_N$ be the uniform recurrent law in the wired cube $B_N$. After the addition, while 0 is unstable, topple it once and stabilize away from 0 to make a wave. Let $W_1,\ldots,W_\ell$ be the resulting wave sets. Each site topples at most once per wave. For a property $\mathcal E$ of a wave,
$$
 \mathbb E_{\nu_N}\sum_{i=1}^{\ell}\mathbf 1_{\{W_i\in\mathcal E\}}
   =g_N(0,0)\,\mathbb P_\varnothing(T\in\mathcal E),\qquad
 g_N(0,0)=\tfrac16 G_{{\rm rw},N}(0,0). \tag{11}
$$
Indeed [BHJ, Lemmas 2.5, 2.7 and 2.10] identify the intermediate configurations, once each over the full collection of waves, with two-root forests, and their number divided by the recurrent count is $g_N(0,0)$. The normalization is uniformly bounded in dimension three. This is a counting identity. In general its left side cannot be replaced by the probability for $W_1$. For example, start with height 5 throughout $B_{r+1}$. The first wave covers this cube by propagation from 0. Every site in $B_r$ has then recovered its pre-wave height (6 at the origin after the addition), so the second wave also covers $B_r$. Such a cylinder has probability at least $6^{-|B_{r+1}|}$ in every sufficiently large box and in the limit. Raising those heights to 5 preserves recurrence by the burning test [BHJ, §2.3] and has at most $6^{|B_{r+1}|}$ preimages. Thus even for a radius threshold the count strictly exceeds the first-wave indicator in expectation.

A union of waves reaches $r$ exactly when at least one wave reaches $r$. If this union has at most $tr^3$ sites in $D_r$, any wave reaching $r$ also satisfies that restriction. Use (11) with (6) and (10), and $e(\varnothing)\le1$, to get both assertions of Theorem 1 in finite volume. A bounded range of small $r\ge4$ causes no problem since a crossing requires $tr^3\ge1$ in the sparse event.

Pass to the local limit by coupling the configurations to agree eventually on every fixed cube, possible by weak convergence on the product of finite height spaces. The infinite avalanche is almost surely finite [LLS, Lemma 2.13]. For each such realization, a cube containing the toppled sites and their neighbours, together with the origin, suffices to replay a complete legal stabilization wave by wave. Once the initial heights agree there and the wired boundary is farther out, the same topplings occur and all other sites remain stable. Thus even events involving the full list of waves converge by bounded convergence of indicators. This proves (1) without interchanging an unbounded wave count and a limit.

For the upper tail of $U$, use Dhar's formula [LLS, (2.8)]. For $l=\lfloor n^{1/3}\rfloor$,
$$
 \Pr(U\ge n)\le p(l)+\frac1{6n}\sum_{x\in B_l}G_{\rm rw}(0,x)
 \le C/l+C l^2/n\le C'n^{-1/3}.
$$
This is the truncation argument of [LLS, §5] with (1). The inequality $V\le U$ is deterministic.

## 4. Last wave and the ordinary UST past

Write $\mathcal P_N$ for the vertices whose oriented paths to the sink pass through 0 in the ordinary wired uniform spanning tree, including 0 itself. Let $\mathcal P$ be the infinite-volume past. For an event $\mathcal E$ excluding the empty set,
$$
 \tfrac16\Pr(\mathcal P_N\in\mathcal E)
 \le \nu_N(W_{\rm last}\in\mathcal E)
 \le \Pr(\mathcal P_N\in\mathcal E). \tag{12}
$$
In fact, by [BHJ, Corollary 2.8] a wave is last precisely when some neighbour of 0 is outside it. For a two-root forest with $d$ edges from 0 to the other component, adjoining any one of them gives an ordinary tree whose past is exactly the 0-component. Deleting the outgoing edge of 0 reverses this operation uniquely. The forest is counted once for a last wave if $d>0$ and $d$ times for ordinary trees, where $d\le6$. The denominators agree by the burning bijection. This is the usual last-wave comparison, here used in both directions.

For radius and cardinality thresholds, (12) passes to the limit. The wave side was handled in §3. For the tree side, oriented wired trees converge locally to the oriented wired forest [H, §§1–2]. Reaching radius $r$ can be witnessed by a reversed directed path from 0 up to its first hit of that shell. Having at least $n$ vertices can be witnessed by a connected rooted subtree of $n$ vertices in $B_n$. Both tests are local.

### Past radius upper bound

First expose the path $\Gamma_N$ from 0 to the sink by Wilson's algorithm. It has the loop-erased walk law. Given the path, the remaining edges have the uniform tree law with all its vertices wired together. After splitting these roots, the past of 0 is its component. For the increasing event of reaching $r$, we can keep just 0, the sink and
$$
 K_N=(\Gamma_N\cap B_{r/8})\setminus\{0\}
$$
as roots for an upper bound. Indeed, the tree with fewer wired vertices stochastically dominates the more wired tree as sets of original labelled edges [H, proof of Lemma 2.2]. One can see this by adding auxiliary edges connecting the newly wired vertices to the root and conditioning on including all of them versus none, by negative association. Paths in the split forest witnessing connection to 0 are increasing in this edge representation. In particular we use this comparison only for radius, since small occupation alone is decreasing.

By (6),
$$
 \Pr(\rho(\mathcal P_N)\ge r)\le (C/r)\,\mathbb E e(K_N).
$$
At fixed $r$ the exit time $\sigma_b$ uses only sites in $B_{r/8}$ for sufficiently large $r$. Couple the walk from 0 to the sink to the initial segment of an infinite walk up to exit from $B_N$. Its loop erasure stabilizes on finite sets by transience. Indeed the last visits determining any finite initial portion stabilize, and one can choose that portion to extend past the last walk visit to a given finite set. Thus, with $\Gamma$ the infinite loop-erased walk from 0 and $S$ independent,
$$
 \lim_{N\to\infty}\mathbb E e(K_N)
  =\Pr\{S[1,\sigma_b]\cap\Gamma=\varnothing\}\asymp r^{-\alpha}
$$
by [LLS, Proposition 2.1]. Consequently
$$
 \Pr(\rho(\mathcal P)\ge r)\le C r^{-(1+\alpha)}. \tag{13}
$$

### Occupation lower bound from path reversal

Set $H_r=B_{4r}\setminus B_r$ and $X_r=|\mathcal P\cap H_r|$. Wilson's algorithm, first from 0 and then from the selected site $x$, gives
$$
 \mathbb E X_r
 =\mathbb E\sum_{j\ge1}\mathbf 1_{\{S_j\in H_r,\ S[1,j]\cap\Gamma=\varnothing\}},
 \qquad S_0=0. \tag{14}
$$
For fixed $\Gamma$, the event for $x$ is that the walk from $x$ first hits $\Gamma$ at 0. Reverse each such walk up to that hit, preserving its probability, and sum over $x\in H_r$ and lengths. This counts visits with multiplicity on the right.

Let $F_u=\{S[1,\sigma_u]\cap\Gamma=\varnothing\}$ and $l=\lfloor\delta r^2\rfloor$. By [LLS, Proposition 2.1], $\Pr(F_{4r})\ge c r^{-\alpha}$ and $\Pr(F_{2r})\le C r^{-\alpha}$. Starting at $\sigma_{2r}$ the chance of a displacement of maximum norm at least $r/2$ within $l$ steps is at most $4l/r^2$, by the maximal inequality for the squared Euclidean displacement, a nonnegative submartingale of mean $l$ at step $l$. This bound applies given $\Gamma$ and the stopped walk. Therefore the probability of $F_{4r}$ with such a displacement is at most $4\delta\Pr(F_{2r})$. Choose $4\delta C<c/2$. On what remains of $F_{4r}$, at least $l$ steps after $\sigma_{2r}$ are spent in $H_r$ before $\sigma_{4r}$ and avoid $\Gamma$. This proves
$$
 \mathbb E X_r\ge c' r^{2-\alpha}.
$$
By (13), $\Pr(X_r>0)\le C r^{-(1+\alpha)}$. Since $X_r\le C_0 r^3$,
$$
 c' r^{2-\alpha}\le
 u r^3\Pr(X_r>0)+C_0 r^3\Pr(X_r\ge u r^3).
$$
For fixed $0<u<c'/(2C)$ this gives $\Pr(X_r\ge ur^3)\ge c''r^{-(1+\alpha)}$. It supplies the matching lower bound in (13) and a volume lower bound by taking $r=\lceil(n/u)^{1/3}\rceil$. Conversely $|\mathcal P|\le(2\rho(\mathcal P)+1)^3$ gives the volume upper bound from (13). Now (12) gives (3). The inclusions $W_{\rm last}\subseteq A$ and $V\le U$ complete (4).

## 5. Logarithmic exponents

Fix $0<\varepsilon<1$ and set $t=r^{-\varepsilon}$. Take $M$ with $M\varepsilon>\alpha$. By (1) and (4), the sparse-crossing probability is $o(p(r))$. Hence, for all sufficiently large $r$,
$$
 c r^{-\varepsilon}p(r)\le q(r)\le p(\lceil r/4\rceil),\qquad
 v(\lceil r^{3-\varepsilon}\rceil)\ge p(r)/2,\qquad
 v(n)\le p\left(\left\lceil (n^{1/3}-1)/2\right\rceil\right)
 \quad(n\text{ large}). \tag{15}
$$
For the first lower bound, take the expected fraction of occupied sites in $D_r$ on the nonsparse crossing event, using $|D_r|\le C r^3$. The other lower bound uses $V\ge |A\cap D_r|$. The two upper bounds follow from the annulus location and the cube containing $A$.

For clarity, if a nonincreasing positive tail $f$ is sampled at integer indices $k_j\sim c j^a$ with $c,a>0$ and $k_j$ nondecreasing, then the two limits inferior and superior of $-\log f(k_j)/\log j$ are $a b_-(f)$ and $a b_+(f)$. Between consecutive distinct indices, monotonicity sandwiches the numerator and the ratio of the endpoint logarithms tends to one. The bounds (4) ensure finite exponents here. Apply this observation to $p,v$ on the two sides of (15). No monotonicity of $q$ is needed. For each sign we obtain
$$
 b_\pm(p)\le b_\pm(q)\le b_\pm(p)+\varepsilon,\qquad
 (3-\varepsilon)b_\pm(v)\le b_\pm(p)\le 3b_\pm(v).
$$
Letting $\varepsilon$ decrease to zero proves (2). Pointwise logarithmic convergence in the sense stated in §1 implies $q(r)=r^{-1-\theta+o(1)}$ by the fixed annulus ratios. This gives the conditional identity.

## 6. The remaining gap

In finite volume (11) counts each large wave and (12) picks the last one. The difference persists in the scaling question. For example the expected number of waves reaching $r$ is of order $1/r$ in the infinite law. For the upper bound apply Fatou's lemma to the coupling in §3 and use (6), (11). For the lower bound, every toppling at $(r,0,0)$ is in a separate wave reaching $r$, and its expected toppling count is of order $1/r$ by Dhar's formula. Thus the conditional mean number of such waves given $R\ge r$ is comparable to $1/(r p(r))$. The estimates above do not determine its growth. In particular (1) controls how thin a long wave can be, without controlling how many such waves occur together.

## References

- [LLS] X. Li, R. Liu and D. Shiraishi, [Tail exponents of the three-dimensional uniform spanning tree and Abelian sandpile](https://arxiv.org/pdf/2605.19419v2), version 2. In particular see Theorems 1.1, 1.3, 1.5 and 1.6, Proposition 2.1, §2.4, the meshes in §§3–4, and Remarks 3.5 and 5.2.
- [BHJ] S. Bhupatiraju, J. Hanson and A. A. Járai, [Inequalities for critical exponents in d-dimensional sandpiles](https://arxiv.org/pdf/1602.06475v2), §§1–2.
- [H] T. Hutchcroft, [Universality of high-dimensional spanning forests and sandpiles](https://arxiv.org/pdf/1804.04120v2), §§1–2 and 9.
- [SS] A. Sapozhnikov and D. Shiraishi, [On Brownian motion, simple paths, and loops](https://arxiv.org/pdf/1512.04864v1), Lemma 3.2 and §3.1.
- [JRS] A. A. Járai, F. Redig and E. Saada, [Approaching criticality via the zero dissipation limit in the abelian avalanche model](https://arxiv.org/pdf/0906.3128v4), §6.2.
