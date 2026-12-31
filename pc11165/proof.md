# Arbitrarily delayed perfect Bell activation with one qubit per party

**Physics Commons PC-11165 · partial result**

## 1. Three qubits

For every prescribed copy budget we construct a bound entangled state that remains Bell local for that entire budget, yet wins a nonlocal game perfectly at a finite larger copy count. We first prove the result on three qubits with explicit constants. Section 7 extends it to every number of parties $m\ge3$.

Let $|\pm\rangle=(|0\rangle\pm |1\rangle)/\sqrt2$. Use the Shifts unextendible product basis (UPB) of [Bennett et al., Eq. (6)](https://arxiv.org/pdf/quant-ph/9808030),

$$
 v_1=|0,1,+\rangle,\quad v_2=|1,+,0\rangle,\quad
 v_3=|+,0,1\rangle,\quad v_4=|-,-,-\rangle.
$$

Set $e=(|0\rangle+i|1\rangle)/\sqrt2$, $P=|e\rangle\langle e|$, $G_t=P+t(I-P)$ for $0<t\le1$, and

$$
 R=\frac{I_8-\sum_{j=1}^4 |v_j\rangle\langle v_j|}{4},\qquad
 \rho_t=\frac{G_t^{\otimes3}R G_t^{\otimes3}}
                  {\operatorname{Tr}(G_t^{\otimes3}R G_t^{\otimes3})}.
 \tag{1}
$$

The source supplies identical copies of $\rho_t$. Equation (1) defines the state. No operation on a supply of $R$ is part of the experiment. The denominator equals $(1+t^2)^3/8$, since the expectation of $G_t^2$ on each of the four real local rays is $(1+t^2)/2$.

**Theorem.** Every $\rho_t$ is entangled, separable across each bipartition and bound entangled in the sense of [PC-11165](https://openrsi.foundation/openrsi-physics/commons/p/PC-011165/). Write $K(t)$ for the least copy count giving an ordinary Bell violation with collective local POVMs.

**Perfect play.** Every state in (1) admits a perfect quantum strategy for a finite three-player game with classical value strictly below one. A sufficient copy count is

$$
 k=8(3L-2),\qquad
 L=\left\lceil \big[2(t^2+1+t^{-2})^2-1\big]^2\right\rceil .
$$

In particular $K(1)\le 6920$ for the original Shifts state.

**Delay.** For every integer $N\ge1$, all $0<t\le t_N$ have $K(t)>N$. The model covers arbitrary choices of local POVMs on the whole local block. The following conservative constants suffice.

$$
\begin{aligned}
 s&=4^N,\quad p=3s,\quad \gamma=s^{-2},\quad
 Q=1024s^3,\quad \delta=\gamma/(128s),\\
 B&=16 Q^p\,2^{p+1}p!+7\big[8(1+2/\delta)^p+3\big],\\
 \eta&=\gamma/(8B),\qquad t_N=\delta\eta/(32N).
\end{aligned} \tag{2}
$$

**Robustness.** For each $N$ a full-dimensional ball of positive definite, strictly PPT three-qubit states separable across each cut has first violation strictly after $N$ and finite. Section 6 gives a radius. The noisy states need only win above the classical value.

These statements use no communication, additional shared quantum systems, filtering or discarded trials. In particular $K(t)\to\infty$ as $t\downarrow0$, even though **all** fixed positive parameters give eventual perfect play. The endpoint is a product state. Sections 3 and 6 also cover every four-vector orthogonal three-qubit UPB, with adjusted constants. This does not decide eventual violation for every bound entangled state.

The two ingredients have different roles. The product zeros of the state give the game. Separate convex decompositions across three cuts give a positive expansion of the Born probabilities with summable coefficients, even at their zeros. Concentrating the normalized local effects near one point then turns that expansion into a local model.

## 2. Geometry of the source

The four vectors are orthonormal. At each laboratory their factors are the four distinct rays $0,1,+,-$. A nonzero qubit vector is orthogonal to at most one ray, so no nonzero product vector is orthogonal to all four products. Thus the range of $R$ contains no product. Invertible local maps preserve this property. A fully separable density operator has a product in its range.

For the cut $A|BC$ let $u_j$ be the $A$ factor and $w_j$ the $BC$ factor. The Gram matrix of the $w_j$ is block diagonal with groups $(1,2),(3,4)$, with unit diagonals and off-diagonals of absolute value $1/2$ **within** each group. In each two-dimensional group replace $w_j$ by a unit vector $w'_j$ perpendicular to it in that group. The four $u_j\otimes w'_j$ are an orthonormal basis of the complementary subspace, since the two $u_j$ within each group are orthogonal. This is the cut decomposition of Bennett et al. Cyclic symmetry gives the other cuts. Consequently $R$ and $\rho_t$ are separable on each cut. Tensor powers and LOCC preserve separability on each fixed cut, even on individual branches. No pure entanglement among the parties can be distilled.

We will use two consequences for $S=R^{\otimes N}$, regrouped by laboratory. Its local dimension is $d=2^N$ and the real dimension of the Hermitian matrices is $s=d^2$. First, each single-site versus rest decomposition uses $s$ product projectors with weights $1/s$. Second, writing $P_0=P^{\otimes N}$, compression at any one site gives

$$
 \langle e|R|e\rangle
 =\tfrac14(I_4-\tfrac12\sum_j |w_j\rangle\langle w_j|)
 \succeq I_4/16,\qquad
 \langle e^{\otimes N}|S|e^{\otimes N}\rangle\succeq \gamma I.
 \tag{3}
$$

Indeed all four local squared overlaps are $1/2$, and the Gram matrix has largest eigenvalue $3/2$.

## 3. Finite perfect play

We extend the two-player construction of [Huff, Theorem 15 and Corollary 16](https://hexagonmath.org/pdf/2612.02235v1), using the dual-basis presentation in [Kuprel, Section 9.4](https://github.com/Kuprel/oqm-n12/blob/ee77490c0a9a9b4aed3fb3ea122fc3dbaec55ff0/N12.tex). A collision here requires **all three** answers to coincide.

In the four products use the normalized local vectors proportional to $G_t^{-1}u$ in place of each local $u$. The resulting products lie in $\ker\rho_t$. At a site every two letters form a basis. Before normalization each transformed vector has squared norm $(1+t^{-2})/2$. The original determinant of any pair has magnitude at least $1/\sqrt2$, and $\det G_t^{-1}=1/t$. Thus the absolute determinant of any normalized pair is at least $b=\sqrt2\, t/(1+t^2)$.

For a normalized pair with overlap magnitude $r$, multiply both columns by $(1-r^2)^{-1/4}$ and take the dual basis of this scaled pair. If $X$ is the scaled column matrix then $(X^{-1})^\dagger$ is its dual. The eigenvalues of $XX^\dagger$ are $(1\pm r)/\sqrt{1-r^2}$, mutual inverses. Both the scaled and dual frame operators are therefore bounded above by $\kappa I$, where

$$
 \kappa=\frac{1+\sqrt{1-b^2}}{b}, \qquad
 \frac{\kappa^2+\kappa^{-2}}2=2/b^2-1=t^2+1+t^{-2}.
$$

The identity follows by squaring $\kappa+\kappa^{-1}=2/b$. This uses Huff's balancing of the primal and dual frames at each node.

**Families.** Index eight positions by the binary triples in a fixed order. At one site a family is a tree of depth eight. At each prefix choose any two of the four letters, and follow both branches. A leaf has word $\omega$ of length eight. On the path use the scaled local column and its dual in the basis at that prefix. For site $i$ form $g_\omega$ by tensoring the column at positions whose $i$th bit is zero and the dual at the other positions. Form $h_\omega$ by the reverse rule. Then

$$
 \sum_{\omega}|g_\omega\rangle\langle h_\omega|=I.
$$

Sum from the last letter backwards, using the dual-basis identity or its adjoint. For the same word at three sites, **any** choice of one of $g,h$ at each site uses three original transformed columns at one common position. The corresponding product belongs to $\ker\rho_t^{\otimes 8}$ even if the trees differ.

Write $p_\omega=|g_\omega+h_\omega\rangle\langle g_\omega+h_\omega|/4$ and $b_\omega=|g_\omega-h_\omega\rangle\langle g_\omega-h_\omega|/4$, with sums $U,V$. Then $U-V=I$. For the matrices $J_g,J_h$ of all leaf columns we have $J_g J_h^\dagger=I$ and both are square of size $2^8$. Write $F=J_g J_g^\dagger$. Then $J_h J_h^\dagger=F^{-1}$. Both are bounded above by $\kappa^8 I$. Indeed at a node of remaining depth $a$ the frame is a sum over its two branches of a local outer product tensored with the descendant frame. Bound each descendant by $\kappa^{a-1}I$ and sum the two outer products, starting at depth zero with scalar one. This allows the pair to depend on the whole prefix. Consequently

$$
 U=\tfrac14(F+F^{-1}+2I)
 \preceq \tfrac14(\kappa^8+\kappa^{-8}+2)I
 =\left[2(t^2+1+t^{-2})^2-1\right]^2 I\preceq LI.
$$

Here each eigenvalue of $F$ lies in $[\kappa^{-8},\kappa^8]$. At $t=1$ the ceiling gives $L=289$.

**Game.** There are $3L-2$ blocks of eight copies. A question names $L$ distinct blocks and a family for each. A legal answer names one of these blocks and a leaf word in its family. Illegal answers and triple collisions lose. Take uniform independent questions.

To see the classical obstruction, suppose deterministic legal strategies never collide. Color each block-word pair by a player who never returns it, which exists by independence of the question sets. Within a block propagate colors up the complete four-ary word tree. At each node at least two children have one color. Use that color for the node. Following two such children recursively gives a family of the root color. At least $L$ blocks have the same root color. Ask that player for those blocks with those families. Every legal answer has been declared unavailable to that player. This contradiction also bounds randomized strategies by convexity.

**POVM.** On each named block set $C=V/(L-1)$, $D=(LI-U)/(L-1)$. Both are positive, $C+D=I$ and $U/L=C+D/L$. For each nonempty subset $T$ of the named blocks choose its first member $\ell$. Use $p_\omega/L$ on $\ell$ for a singleton and $b_\omega/(L-1)$ otherwise. Tensor with $C$ on the other blocks in $T$, with $D$ on the remaining named blocks, and with identity elsewhere. Add the terms with the same answer $(\ell,\omega)$. Upon summing the words the nonsingletons supply precisely their terms in the expansion of $\bigotimes(C+D)$. Each singleton also supplies $1/L$ of the all-$D$ term, giving completeness. A triple collision has zero probability by the common position property, expanded linearly for the sums and differences. Thus one collective POVM per player wins on every question triple.

This game works throughout the invertible local orbit of Shifts, with the norm bound adjusted. The same argument gives a general sufficient criterion for $m$ players. Suppose finitely many kernel products have no nonzero product in their common orthogonal complement. In any coloring by $m$ colors some color spans at its site, since otherwise the tensor of orthogonal witnesses contradicts the hypothesis. Retain a basis there, use $2^m$ positions indexed by bit strings, and use $m(L-1)+1$ blocks, with $L\ge2$ bounding all the finitely many $U$. In each laboratory all trees obtained by choices of local bases from the list are allowed as families. Every site has at least one basis since otherwise a vector orthogonal to its full list gives a common orthogonal product. The same completeness and collision calculations apply, including for kernel products specified on a fixed block of copies.

Conversely, suppose that on a particular power a nonzero product is orthogonal to every product in the kernel. Refine any proposed perfect strategy on that power into rank-one effects. On each local question choose a ray having nonzero overlap with the corresponding factor of that product, possible by completeness. Every tuple of chosen rays has nonzero product overlap and hence strictly positive Born probability. The corresponding deterministic answers must win every tested question tuple. Thus the kernel condition on some power is equivalent to perfect play with a strict classical gap on some power. It is a criterion for perfect play only.

## 4. A positive expansion with control near a fixed input

Let $\mathcal X$ be the local density matrices on $\mathbb C^d$, with Hilbert–Schmidt distance. Define

$$
 f(z_1,z_2,z_3)=\operatorname{Tr} S(z_1\otimes z_2\otimes z_3),
 \qquad D_0=\{z\in\mathcal X:\|z-P_0\|_2\le\delta\},\quad
 F_0=\mathcal X\setminus D_0.
$$

Here $\|\cdot\|_2$ is the Hilbert–Schmidt norm. We prove the following expansion on **all** of $\mathcal X^3$.

$$
 f(z_1,z_2,z_3)=\sum_\lambda c_\lambda
           \prod_{i=1}^3 h_{i\lambda}(z_i),
 \qquad c_\lambda\ge0,\qquad \sum_\lambda c_\lambda\le B. \tag{4}
$$

The sum is countable, the functions are Borel and $[0,1]$-valued. On $D_0$ every factor is at least $\eta$ and is $1/\delta$-Lipschitz. No linearity of the factors is required. Thus (4) decomposes a function and does not imply separability of $S$.

We will use a simple conversion. For $|u_i|\le1$ and sign $\xi$,

$$
 1+\xi\prod_i u_i=2\sum_{\epsilon_1\epsilon_2\epsilon_3=\xi}
                     \prod_{i=1}^3\frac{1+\epsilon_i u_i}{2}. \tag{5}
$$

This follows by expanding the sign average. Thus a nonnegative constant $a$ plus signed product terms of total absolute coefficient at most $a$ can be written as a positive sum of products with coefficient mass at most $8a$. Allocate the magnitude of each coefficient from the constant and apply (5), retaining any leftover constant. For a product cell multiply each factor by the indicator of its own local cell, including for constant terms. The product then vanishes elsewhere in the region.

### 4.1 The region where all three inputs are far

Separate cut decompositions are essential here. For **each** $i$ there is an identity

$$
 f(z)=\sum_{r=1}^{s} p_{ir}(z_i) g_{ir}(z_{-i}),
 \qquad 0\le p_{ir}\le1,\quad g_{ir}\ge0,\quad \sum_r g_{ir}\le1.
 \tag{6}
$$

Use the expectation of the single-site projector as $p$ and the weighted expectation of the other projector as $g$, from Section 2. In particular the other projector may be entangled between the remaining sites.

On $F_0^3$ use levels $j=0,1,\ldots$ with $\tau=2^{-j}$. At each site bin the $s$ numbers $p_{ir}$ separately. Split $[0,\tau]$ and each interval $[2^{-l-1},2^{-l}]$ for $0\le l<j$ into $Q$ equal parts. Assign shared endpoints to the interval on the right, with $1$ included at the end. These partitions refine each other since $Q$ is even. There are at most $[Q(j+1)]^p$ product cells. In a single local cell any two values of a coordinate satisfy

$$
 |p'_{ir}-p_{ir}|\le (p_{ir}+\tau)/Q .
$$

Changing one input changes $f$ by at most $(f+\tau)/Q$ by (6). Over a product cell, $f+\tau$ can thus grow by at most $(1+1/Q)^3\le1+4/Q$.

Stop subdividing a nonempty cell when $M=\sup f$ on it satisfies $M\ge\tau$. Then $M\le2\tau$ by the parent test (at level zero use $f\le1$). Throughout the cell $0\le M-f\le 4(M+\tau)/Q\le8M/Q$. All points with $f>0$ are covered at a finite level, and the uncovered points contribute zero.

On a stopped cell choose a basis of matrices from each local cell for its real span, of size at most $s$, with volume at least half the supremum for bases from that cell. Such a choice exists because the cell is bounded and the supremum in its span is positive. The coordinates of any matrix of that cell have magnitudes at most two by column replacement, and sum to one by trace. Interpolate $f$ using these coordinates in all three slots. Subtracting $M$ from every coefficient gives $f-M$ because the coordinates sum to one. After dividing each coordinate function by two, the total absolute coefficient is at most

$$
 s^3\cdot 8\cdot 8M/Q\le M/2.
$$

Equation (5) now gives a positive expansion on this rectangle of mass at most $8M$. Over all stopped cells the mass is at most

$$
 16 Q^p \sum_{j\ge0}(j+1)^p 2^{-j}
 \le16 Q^p\,p!\,2^{p+1}. \tag{7}
$$

Indeed $(j+1)^p\le p!\binom{j+p}{p}$. All coordinates used on a cell are restrictions of linear functions. Countably many fixed choices of bases suffice. This handles zero probabilities without dividing by them or assuming a positive minimum.

### 4.2 Rectangles with at least one near input

A region is specified by the set $J$ of far sites, with the other sites near. For $J$ proper keep $D_0$ as a single cell at every near site, centered at $P_0$. Partition $F_0$ at each far site into Borel cells of radius $\delta$ about points of $F_0$. At most $(1+2/\delta)^s$ centers suffice by a maximal separated set and disjoint balls of radius $\delta/2$ inside the ball of radius $1+\delta/2$. Break ties by index.

On each product cell with centers $z_i^*$, $f(z^*)\ge\gamma$ by (3). Expand each $z_i-z_i^*$ in a fixed real orthonormal Hermitian basis and divide its coefficients by $2\delta$ to obtain functions $u$ in $[-1/2,1/2]$. Multilinearity gives $f$ as its center value plus signed products, using $u=1$ for an unchanged site. Each raw matrix contraction with $S$ is bounded by one since the centers and basis matrices have operator norm at most one. The total absolute coefficient outside the center is therefore at most

$$
 (1+2s\delta)^3-1\le\gamma/4.
$$

For unchanged sites take the constant factor one directly, or use (5) and drop identically zero terms. The available constant after subtracting $\gamma/2$ is at least $\gamma/2$ in each cell. Thus $f-\gamma/2$ on this region has a positive expansion of mass at most $8(1+2/\delta)^p$. Each near factor is one or has values in $[1/4,3/4]$ and Lipschitz constant at most $1/\delta$.

### 4.3 Extending the factors consistently

We need every factor to be positive near $P_0$, even when it was introduced to describe a far input. Process the eight regions in decreasing order of $|J|$. For each new product term on a region $J$, extend its far factors by the constant $\eta$ on $D_0$, and its near factors by zero on $F_0$. Such terms affect only regions indexed by subsets of $J$. Begin with Section 4.1.

On a subsequent region $J$, previously added terms can contribute only from strict supersets $J'$. Their restrictions have the form $\sum_l a_l\prod_i b_{il}$, with the scalar $\eta^{|J'\setminus J|}$ included in $a_l$ and the corresponding factors replaced by one. Assuming the preceding mass is at most $B$, $A=\sum_l a_l\le\eta B=\gamma/8$. Add the expansion for $f-\gamma/2$ from Section 4.2, together with the correction

$$
 (\gamma/2-A)+\sum_l a_l(1-\prod_i b_{il}).
$$

This brings the total on this region to $f$. Each complement is the sum of the three products $(1-b_{il})\prod_{j<i}b_{jl}$, with unused slots equal to one. A near factor equal to one gives zero upon complementation and its term is dropped. The other near factors and their complements retain the interval $[1/4,3/4]$ and the Lipschitz bound. Thus the asserted near-factor description before extension holds inductively. The correction adds mass at most $\gamma/2+3A\le3$. Together with (7) and the seven proper regions this proves the assumed running bound $B$ by induction. After extension the constant $\eta$ also meets the required bounds. This proves (4).

## 5. Normalized local responses for all POVMs

Fix $N$ and $0<t\le t_N$. Put $H=G_t^{\otimes N}$ and $Z=H^2/\operatorname{Tr}H^2$. For a local setting with effects $E_a$ write

$$
 w_a z_a=H E_a H/\operatorname{Tr}H^2,\qquad
 w_a=\operatorname{Tr}(H E_a H)/\operatorname{Tr}H^2.
$$

Drop zero weights or assign those outcomes probability zero. Thus $\sum_a w_a z_a=Z$, $\sum_a w_a=1$. These are formulas for computing responses from a POVM, valid for collective effects. The target joint probabilities are

$$
 \frac{\prod_i w_{i,a_i}}{f(Z,Z,Z)} f(z_{1,a_1},z_{2,a_2},z_{3,a_3}). \tag{8}
$$

For every such decomposition of $Z$, using $\operatorname{Tr}z_a^2\le1$ and Cauchy–Schwarz,

$$
 \|Z-P_0\|_2\le\sum_a w_a\|z_a-P_0\|_2
 \le\sqrt{2(1-\operatorname{Tr}P_0 Z)}
 =\sqrt{2[1-(1+t^2)^{-N}]}
 \le\sqrt{2N}\,t\le\delta\eta/16.
$$

Hence $Z\in D_0$ and $W=\sum_{a:z_a\in D_0}w_a\ge1-\eta/16\ge1/2$. For a factor $h=h_{i\lambda}$ write $\bar h=\sum_a w_a h(z_a)$. On the entire domain $|h(z)-h(P_0)|\le\|z-P_0\|_2/\delta$, since for far inputs the right side exceeds one. Thus $|\bar h-h(Z)|\le\eta/8$.

For each local setting use the following hidden weights and responses, suppressing the setting and site indices on $w,z,W,\bar h$ and $h$ on the right. Only the responses depend on the setting.

$$
 \pi_\lambda=\frac{c_\lambda\prod_i h_{i\lambda}(Z)}{f(Z,Z,Z)},\qquad
 q_i(a|\lambda)=\frac{w_a}{h(Z)}
 \left[h(z_a)+\frac{\mathbf{1}_{D_0}(z_a)}{W}(h(Z)-\bar h)\right].
 \tag{9}
$$

The hidden weights sum to one and are setting independent. The correction has magnitude at most $\eta/4$ and is applied only where $h\ge\eta$. The responses are nonnegative and sum to one. The positive normalizer $f(Z,Z,Z)$ also follows from $Z$ being positive definite.

For exact reproduction, multiply (9) and sum. In each slot the bracket acts by the linear functional

$$
 \mathrm{ev}_{z_a}
 +\frac{\mathbf 1_{D_0}(z_a)}{W}
   \left(\mathrm{ev}_Z-\sum_b w_b\mathrm{ev}_{z_b}\right).
$$

By (4) these three linear operations act on $f$ in separate slots. Every term containing a difference vanishes because $f$ is affine separately and $\sum w_a z_a=Z$. The remaining term is exactly (8). Absolute convergence follows from the mass bound. This last cancellation is why a product expansion by itself, without normalization, would be insufficient.

The model works simultaneously for any finite settings and outcomes. For general measurable POVMs one can use the scalar trace measure of $H E(\mathrm{d}a)H/\operatorname{Tr}H^2$ and its matrix density of trace one almost everywhere. Using this density for $z_a$ and integrating the bracket of (9) divided by $h(Z)$ against the scalar measure gives probability laws by boundedness and Borel measurability. Any smaller number of copies can simply ignore unused factors in the $N$-copy experiment. This proves the lower bound without any restriction to product measurements.

## 6. Robustness and size of the bounds

Fix $N$ and $0<t\le t_N$. Let $k=8(3L-2)$ and $q$ be the number of local questions in Section 3. Explicitly,

$$
 q=\binom{3L-2}{L}6^{255L},
$$

since a binary tree of depth eight has $255$ internal nodes, each specifying one of six pairs. Every deterministic classical strategy loses with probability at least $q^{-3}$ on uniform inputs. Take any $0<\alpha\le 1/(2kq^3)$ and the trace-norm ball of density operators

$$
 \left\|\omega-\left[(1-\alpha)\rho_t+\alpha I_8/8\right]\right\|_1
 \le \alpha/128 .
$$

Then $\omega=(1-\alpha)\rho_t+\alpha\sigma$, where $\|\sigma-I_8/8\|_1\le1/128$. In the Pauli expansion of $\sigma$ the 63 nonidentity coefficients inside the common factor $1/8$ each have magnitude at most $1/128$. Thus $\sigma$ is a mixture of $I_8/8$ with positive weight and states $(I_8\pm W)/8$ for Pauli strings $W$. Each is fully separable in a product eigenbasis. This proves strict positivity and strict PPT on all cuts for $\omega$, and separability on each cut.

Through $N$ copies, expand the mixture over subsets. Each branch has at most $N$ copies of $\rho_t$ and fully separable extra factors. Sample the latter's product decomposition as shared randomness, and compress each collective POVM against the local extra states, giving a POVM on the remaining factors. The result is local by Section 5. On $k$ copies the probability of the all-$\rho_t$ branch is at least $1-k\alpha$, so the same game has loss at most $k\alpha<q^{-3}$. This calculation uses the unconditional mixture. Entanglement follows from the violation, and bound entanglement from cut separability. These balls have nonempty interior in the trace-one Hermitian space.

The bounds are existence estimates. Equation (2) has $\log(1/t_N)=O(N4^N)$ by $p!\le p^p$. For example, taking any fixed $0<c<1/2$ and $N=\lfloor c\log_2\log_2(1/t)\rfloor$ gives $t\le t_N$ for sufficiently small $t$. Thus $K(t)$ grows at least on the order of $\log\log(1/t)$, while our sufficient count is $O(t^{-8})$. No sharp rate is asserted.

### Extension to arbitrary four-vector orthogonal UPBs on three qubits

At each site every two local rays must be distinct. If two coincided, that site could annihilate both letters and the other two sites could annihilate the remaining letters separately, contradicting unextendibility. Each site therefore accounts for at most two orthogonal pairs, necessarily disjoint. All six pairs must be covered, so each site accounts for exactly two pairs and they occur at no other site. This implies the same two-group structure of the complementary factors $w_j$ as in Section 2. Inside each group the two vectors are independent since their factors have distinct rays. Hence the cut decompositions still hold.

Choose a local basis making the four rays real at each site. Take the first orthogonal pair as coordinate axes, then adjust their relative phase to make one vector of the second pair real. Its orthogonal ray also has a real representative. Use $e$ from (1) in each of these bases. Write $r_*$ for the maximum absolute overlap of complementary factors within a group, over all sites, and $a_*$ for the smallest absolute determinant of a pair of unit local columns at any site. Then $r_*<1$ and $a_*>0$. The same compression calculation gives a lower bound $(1-r_*)/8$ on one copy. In (2) replace $\gamma$ by $[(1-r_*)/8]^N$. In Section 3 use $b=2a_*t/(1+t^2)$ and $L=\lceil(\kappa^8+\kappa^{-8}+2)/4\rceil$. All remaining estimates use only the cut decompositions, the compression bound and the local frame inequalities. Thus every such UPB has the delay and robustness conclusions along its own family. Independently, every invertible local image of its complementary state admits eventual perfect play by the general kernel criterion.

## 7. Arbitrarily many parties with one qubit each

**Corollary.** For each $m\ge3$ there is an $m$-qubit family, PPT across all cuts and separable across every single-site versus rest cut, whose least Bell-violating copy number tends to infinity although each member permits eventual perfect play. Every proper marginal has full rank. There are also open balls with the delay and eventual strict violation. For $m>3$ we do not require separability across nonsingleton cuts.

A proper marginal cannot give perfect play on any number of copies. Here and below the game must have a strict classical gap. Indeed every combination of nonzero local effects has positive probability on a positive definite state, so choosing such an outcome at each question gives a classical perfect strategy whenever the quantum strategy is perfect.

### 7.1 Sufficient geometric conditions

Use $n<2^m$ orthonormal product rows forming an unextendible set, with real unit local vectors. At each site group rows by the unordered pair of orthogonal local rays to which the entry belongs. Require that **within each group the vectors on the remaining sites be linearly independent**. Let $R$ be the normalized complementary projector with denominator $2^m-n$ and define $\rho_t$ as in (1) using $m$ sites.

Fix a site. The spans $V_g$ of the remaining-site vectors for different groups are orthogonal, since the corresponding local rays are nonorthogonal. Within group $g$, let $V_{g,0}$ and $V_{g,1}$ be the spans corresponding to the two rays of its local basis. Inside $\mathbb C^2\otimes V_g$ the complement is the orthogonal direct sum of each ray tensored with the complement of its associated span in $V_g$. Outside the sum of the groups the entire first qubit is free. This gives a decomposition into $2^m-n$ rank-one projectors product across this cut, with equal weights after normalization.

Compression on $e$ gives $(2I_{V_g}-P_{g,0}-P_{g,1})/[2(2^m-n)]$ in that group, where $P_{g,j}$ projects onto $V_{g,j}$. This is positive definite because the intersection of the two spans is zero. On the unused subspace the result is identity divided by $2^m-n$. Let $\mu>0$ be the minimum of these compression eigenvalues over all sites. Tracing out any site of $\rho_t$ gives full rank, since even compression there on $e$ gives full rank by invertibility on the remaining sites. Further partial traces preserve positive definiteness.

As in [Bennett et al.](https://arxiv.org/pdf/quant-ph/9808030), partial transposition on any subset preserves positivity of a UPB complement (it conjugates local entries of the orthonormal product rows). The invertible changes in (1) preserve PPT by congruence. The range contains no product, and separability across every single-site cut rules out distillation of pure entanglement. The general game of Section 3 applies.

### 7.2 Quantitative changes for the local model

To apply Sections 4–5, take

$$
\begin{aligned}
 s&=4^N,\quad p=m\max\{s,(2^m-n)^N\},\quad \gamma=\mu^N,\\
 Q&=16m(2s)^m,\quad \delta=\gamma/(32ms),\\
 B&=2^{m+1}Q^p p!\,2^{p+1}
 +(2^m-1)\big[2^m(1+2/\delta)^p+m+1\big],\\
 \eta&=\gamma/(8B),\quad t_N=\delta\eta/(32N).
\end{aligned}
$$

The cut decomposition now has $(2^m-n)^N$ entries per site, so the count of product cells is at most $[Q(j+1)]^p$. The parity identity (5) uses all sign strings of length $m$ with prescribed product, with coefficient two as before. Summing the expansion over signs cancels each proper nonempty subset by flipping one sign inside it and one outside. The mass bound for a constant $a$ is $2^m a$.

The ratio bound for $f+\tau$ is at most $(1+1/Q)^m\le1+2m/Q$. Thus the stopped-cell variation is at most $4mM/Q$ and the interpolated absolute coefficient at most $(2s)^m 4mM/Q\le M/2$. This yields the first term of $B$ by (7). On the other regions the expansion at the centers costs at most $(1+2s\delta)^m-1\le\gamma/4$ beyond the constant. Both exponential estimates follow from $(1+x)^m\le 1/(1-mx)$ for $0\le mx<1$. Each correction in Section 4.3 uses the telescoping complement with $m$ terms and has mass at most $\gamma/2+m\gamma/8\le m+1$. The second term of $B$ covers all these regions. Concentration at each site is unchanged. Equation (9) with $m$ factors reproduces the probabilities because a difference in even one slot still vanishes.

For robustness use $I_{2^m}/2^m$ in Section 6 and radius $\alpha/(2\cdot4^m)$, so the sum of magnitudes of the nonidentity Pauli coefficients is less than one. Take $\alpha\le1/(2k\prod_i q_i)$ for the chosen game on $k$ copies with $q_i$ local questions. The same mixture argument gives both bounds.

### 7.3 Real qubit lists for all $m$

We use the orthogonality-graph method of the qubit UPB literature, particularly [Johnston, The Minimum Size of Qubit Unextendible Product Bases](https://www.njohnston.ca/wp-content/uploads/2013/02/qubit_upb.pdf) and [The Structure of Qubit Unextendible Product Bases, Sections 2–3](https://www.njohnston.ca/wp-content/uploads/2014/01/qubit_upb_structure.pdf). We need the independence test in Section 7.1 in addition to unextendibility. No minimality or novelty of the UPB lists is claimed.

Rows are vertices. An ordinary column is a perfect matching, using a different real orthogonal pair of rays for each edge. For instance pair $j=0,1,\ldots$ consists of normalized $(1,j)$ and $(-j,1)$. A doubled column is a partition into four-vertex blocks, each split into two pairs, with the same ray on the two vertices of a pair and its perpendicular on the other pair. Use a fresh basis per block. Each such block accounts for four edges. A complete graph on even $h$ vertices splits into $h-1$ perfect matchings. On $\{\infty\}\cup\mathbb Z_{h-1}$ match $\infty$ to $j$ and $j-u$ to $j+u$ for $1\le u\le h/2-1$. Each finite edge has a unique midpoint modulo $h-1$.

* For odd $m$ take $n=m+1$ and the $m$ ordinary columns of this factorization. A nonzero product can annihilate at most $m$ rows. Each group has two rows, distinguished on every other column, proving independence.
* For even $m\ge6$ let $r=1$ if $m\equiv2\bmod4$ and $r=3$ otherwise. Take $n=m+r+1$, a multiple of four. In particular $n/2-1\ge r$. Partition the vertices into pairs and use one ordinary column for the within-pair edges. Factor the complete graph on the $n/2$ pairs. Use $r$ of its matchings as doubled columns. For each other matching use two ordinary columns, splitting the four cross edges of each matched pair of pairs into the two possible perfect matchings. Every edge occurs once. There are $1+r+2(n/2-1-r)=m$ columns. A product can annihilate at most $m-r+2r=n-1$ rows. For a doubled group the four remaining-site vectors are independent because there are at least three ordinary columns. To isolate any one of the four vectors, annihilate each competitor at a different ordinary column, retaining nonzero overlap with the target there and choosing nonorthogonal factors elsewhere. For an ordinary group a different ordinary column suffices.
* For $m=4$ use the six-row pattern of Johnston, Section 3.1, with $0,1,a,A,b,B$ the successive rays in the three bases above. The rows are

$$
 0000,\quad 0aa1,\quad 10ba,\quad 1aBb,\quad a1AB,\quad AA1A .
$$

Every pair differs by perpendicular rays at a site. Repetition occurs only in columns one and two. The repeated row pairs in column one are $\{1,2\},\{3,4\}$ and in column two $\{1,3\},\{2,4\}$. They intersect across columns, so at most five rows can be annihilated. For column one the four-row group splits by column two into two independent rays with distinct column-three rays within each pair. The other group has distinct column-two rays. For column two the groups are $\{1,3,5\}$ and $\{2,4,6\}$, each with distinct rays in both columns one and three. Isolate each target by annihilating its two competitors separately there. For columns three and four all groups have size two and all first-two-column strings are distinct. These checks give the required independence.

## 8. What is different from the preceding results

[Huff](https://hexagonmath.org/pdf/2612.02235v1) proves a bipartite perfect-play criterion. [Kuprel](https://github.com/Kuprel/oqm-n12/blob/ee77490c0a9a9b4aed3fb3ea122fc3dbaec55ff0/N12.tex) proves bipartite activation by realignment and an arbitrary-delay theorem for PPT inputs. [Commons #13891, Section 7](https://github.com/hmyuuu/OP/blob/fd0d6cdf0e8e81df36984468a7bc754d8514eb65/problems/pc-003114-inverse-peres-ppt-many-copies-filtering/proof.md) extends a delayed family via entangled tree edges, with entanglement across every cut and a lower bound allowing heralded filters. For the three-qubit states in (1) every grouping into two laboratories stays separable on all powers. The obstruction survives local processing across the grouped cut. Hence a bipartite violation, including one selected by spectator outcomes, cannot witness our conclusion. The Bell inequality tests for a decomposition with three separate local response functions. It does not imply genuine multipartite nonlocality in the Svetlichny sense.

[Tendick, Kampermann and Bruß](https://arxiv.org/pdf/1904.07899) exhibit hidden nonlocality after local filters on a different three-qubit state. [Singh and Banik](https://arxiv.org/pdf/2610.19905) study filtering orbits and distinguish the known three-qubit example from UPB complements. Here the same source state has a local model through a prescribed copy budget and later wins perfectly, with no heralding at any stage. The lower bound concerns ordinary POVMs only. The problem for a general bound entangled input, including the residual bipartite case, remains open in this work.
