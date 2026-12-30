# Six parameters do not suffice for the sphere polycycle $T_{2,1}$

## 1. Statement and outline

**Theorem.** Let $v$ be a central $C^3$ field as in [Physics Commons PC-14977](https://openrsi.foundation/openrsi-physics/commons/p/PC-014977/), with the incidence and sides of $T_{2,1}$ in [IKS, §§3.5 and 3.7](https://arxiv.org/pdf/1506.06797#page=21). There is one unfolding

$$
U:(\mathbb R^7,0)\longrightarrow (C^3(TS^2),v)
$$

smooth as a Banach-space-valued map, with the following property. For every continuous germ $h:(\mathbb R^7,0)\to(\mathbb R^6,0)$, in every sufficiently small neighborhood of zero there are $p,q$ with $h(p)=h(q)$ for which $U(p)$ and $U(q)$ have inequivalent directed orbit portraits. In particular **every six-parameter unfolding through $v$ is nonversal**.

Here $C^3(TS^2)$ denotes the Banach space of $C^3$ sections. We use arbitrary local test unfoldings, as in [Goncharuk and Kudryashov, §5.3](https://arxiv.org/pdf/2003.01269#page=24). If a family $V$ reproduced $U$ via $h$, both fields at a coincidence would have the portrait of $V(h(p))$. This uses only transitivity of orbital equivalence. There is no regularity or transversality condition on $V$ in this obstruction. This proof gives no existence assertion for seven parameters.

Write $A=L_1$, $B=L_2$, $C=L_3$. Denote the exterior saddle by $E$ and the saddle inside the $A,B$ circuit by $I$. Use the given semistable periodic orbit $D$ of multiplicity two. The five edges are $AA,AB,BA,BC,CB$, with the first letter denoting the tail. The crucial operation is to open **one edge between $A$ and $B$**. Two winding connections can close simultaneously, replacing one edge by two. This leaves six connections with especially simple one-sided perturbations, in addition to $D$.

Our observables are the existence of a semistable periodic orbit (attracting on one side and repelling on the other) and the number of saddle-to-saddle orbits, including homoclinic ones. Both are intrinsic to a directed orbit portrait. In particular we never read winding numbers from an individual portrait.

## 2. A dimension obstruction from successive changes

Let $F$ assign portraits on $[0,d]^k$ with $d>0$, and write

$$
S_j=(0,d]^j\times\{0\}^{k-j},\qquad 0\le j\le k.
$$

Suppose that for each $j\ge1$ no portrait in $S_{j-1}$ is equivalent to any in $S_j$. If $h$ is continuous and equality of $h$-values implies equivalence of portraits, its target cannot be $\mathbb R^{k-1}$.

Indeed, start with the point $S_0$. Inductively take a closed $j$-box in $S_j$ whose opposite faces in each direction have disjoint images under $h$. At $j=0$ there are no face conditions. Thicken the box in coordinate $j+1$ by $[0,b]$, leaving later coordinates zero. For small $b>0$ the old separations persist by uniform continuity and the positive distances between disjoint compact images. The new bottom and top have disjoint images by the hypothesis on successive sets. By compactness again we can replace $[0,b]$ by $[a,b]$ with $0<a<b$ small enough to retain that separation. This gives the next box entirely in $S_{j+1}$.

At $j=k$ identify the resulting box affinely with $[-1,1]^k$. The boundary is an antipodal sphere by radial projection. [Borsuk–Ulam](https://kam.mff.cuni.cz/~matousek/ba-a4.pdf#page=69) forces a coincidence at two opposite boundary points, which belong to opposite faces in at least one coordinate. This is impossible.

The box may depend on $h$. In particular moving a bottom face inward uses continuity of $h$, even if the two resulting faces carry identical portraits. One does not need injectivity on any stratum or a distinction between the two signs of a splitting.

## 3. Replacing an edge by two connections

We show that arbitrarily close to $v$ in $C^3$ there are fields containing the six prescribed connections

$$
AA,\quad YX,\quad BC,\quad CB,\quad EY,\quad XI,
\qquad \{X,Y\}=\{A,B\},
\tag{1}
$$

with $D$ unchanged. Here $XY$ is the edge that opens. At this stage other accidental connections are allowed.

### 3.1. The two passages

Use the edge $XY$ of the second inner circuit on the section in [IKS, §§3.3–3.5](https://arxiv.org/pdf/1506.06797#page=16). Each of the inner and outer circuits uses this edge once. For the inner circuit take forward time, for the outer take backward time. Their passage exponents are

$$
a_i=\lambda_1\lambda_2,\qquad
a_e(t)=(\lambda_1^2\lambda_2^2\lambda_3 e^t)^{-1}.
\tag{2}
$$

Both lie strictly between zero and one on a small compact interval $|t|\le t_0$ with $t_0>0$. The loop exponent $\lambda_1<1$ will be used separately.

To implement $t$, first vary the stable eigenvalue at $C$ by the factor $e^t$ with a localized linear perturbation in eigenvector coordinates. Fix the equilibrium and all other eigenvalue data. Restore the edge gaps by independent small perturbations on disjoint regular subarcs away from the saddles and away from a reserved box on $XY$. Indeed the signed gaps are differentiable by hyperbolic continuation and finite-time transport. A transverse bump on the relevant subarc changes its gap to first order with nonzero derivative and has zero first derivative on the other gaps. This gives the family with all gaps zero by the implicit function theorem. One can measure each gap on the two short branches continued to a section on that edge. The entire construction avoids $D$ and preserves the incidence and sides by continuation.

Use entrance and exit sections of the reserved box in forward time, with coordinate zero on the restored edge and positive direction toward the $A,B$ interior. Inside the box add a parameter moving the flow transversely toward that interior, using a smooth nonnegative bump positive on part of the central passage. Denote the resulting passage by $T_{t,b}$, parametrized so $T_{t,b}(0)=b$. It is increasing in the section coordinate, nondecreasing in $b$, with positive parameter derivative on the central passage. Indeed in longitudinal time the scalar transverse equation acquires a nonnegative forcing, and the scalar variation-of-constants formula gives these signs. Smooth ambient coordinates with positive longitudinal component suffice for the bump. We use $b\ge0$.

From the exit back to the entrance on the inner side the rest of one circuit has map $f_t(x)$ for $x\ge0$. From the entrance back to the exit in reverse time on the exterior side, use positive distances measured in the **negative** section direction and denote the corresponding map by $g_t(x)$. The rest of each circuit misses the perturbation. These maps vanish at zero, are increasing, and satisfy uniformly

$$
f_t(x)\asymp x^{a_i},\qquad g_t(x)\asymp x^{a_e(t)}.
$$

This is the saddle passage estimate [IKS, Lemma 5, (32a)](https://arxiv.org/pdf/1506.06797#page=26) composed with regular transitions. In reverse time each saddle ratio is inverted. In the exterior circuit both $A$ and $B$ occur twice and $C$ once. For the estimate alone one can straighten the local stable and unstable curves, writing the two equations as $\dot u=u(\alpha+O(u+w))$ and $\dot w=-w(\beta+O(u+w))$ in a positive quadrant. The integral of $u+w$ across a fixed small saddle box is uniformly bounded by exponential growth of $u$ and decay of $w$. Integrating the two logarithmic derivatives gives the power $\beta/\alpha$ up to bounded factors. No nonresonance assumption is used.

The two iterated maps starting at zero are therefore

$$
F_i(x)=T_{t,b}(f_t(x)),\qquad
F_e(x)=-T_{t,b}^{-1}(-g_t(x)).
\tag{3}
$$

The initial values $F_i(0)$ and $F_e(0)$ are respectively the positions of the outgoing branch of $X$ on the exit section and the backward branch of $Y$ on the entrance section. Both are positive for $b>0$. This sign is what allows the two connections at a common parameter.

### 3.2. Exact coincidence

Mark a small positive position $D_i(t)$ on the exit section belonging to the incoming branch of $I$ winding in backward time, and a small exterior distance $D_e(t)$ on the entrance section belonging to the outgoing branch of $E$ winding in forward time. These are continued from fixed finite crossings at $t=0$. Choose them as small as necessary and then shrink $t_0$ so they stay positive and small. The forward arc from the first mark to $I$ and the backward arc from the second to $E$, with endpoints included, are compact and disjoint from the central edge. Localize the bump in the reserved box sufficiently close to that edge to miss both arcs, uniformly after shrinking the interval. Thus the marks are independent of $b$.

For clarity we verify the continuity and estimates needed for the coincidence, following the sparkling connection method of [IKS, Lemmas 3–4](https://arxiv.org/pdf/1506.06797#page=18). Suppress the subscript and let $a=a_i$ or $a_e(t)$, $D_*=D_i(t)$ or $D_e(t)$. For fixed constants $c,K_0>0$ on a sufficiently small domain,

$$
c(b+x^a)\le F(x)\le K_0(b+x^a),\qquad F(x)>2x\quad(0<x\le D_*).
\tag{4}
$$

For the exterior bound use $T_{t,b}(0)-T_{t,b}(T_{t,b}^{-1}(-g_t(x)))=b+g_t(x)$ and the derivative bounds for the box passage. Those bounds can be fixed at half the positive lower and twice the upper derivative bounds of the original box by reducing the allowed $b$ after localizing the bump. Thus the constants can be fixed before taking very small marks. The expansion follows from $a\le a_+<1$.

For all large integers $r$ there is a unique small $b_r(t)>0$ with

$$
F^r(0)=D_*(t).
$$

Indeed, stop an iteration when it reaches or exceeds the mark. At $b=0$ it stays zero. At a fixed small upper value of $b>0$ it reaches the mark in uniformly bounded time by (4). The first iterate is strictly increasing in $b$ for small $b$ (for the inverse passage use $T_{t,b}^{-1}(0)$ near zero and the strict sign of the bump there), and the later ones are strictly ordered while below the mark, by (3) and monotonicity. Equivalently iterate $\min(F(x),D_*)$ and take the least $b$ reaching the mark by step $r$. The threshold has no overshoot by continuity and cannot reach the mark earlier, since $F(D_*)>D_*$ would give a strict overshoot by the next step for slightly smaller $b$. Thus the uncapped equation holds there. Strict ordering gives uniqueness, and limits of thresholds as $t$ varies solve the same equation by continuity of the finite iterates, giving continuity of $b_r$.

Write $x_j=F^j(0)$ at the threshold and $u_j=\log(1/x_j)$ for $1\le j\le r$. Since $x_j\ge cb$ and $x_j^a\ge x_j$,

$$
|u_{j+1}-a u_j|\le K,\qquad
|u_r-a^{r-1}u_1|\le K/(1-a_+)
$$

with a constant $K$ independent of the marks and $r$. Indeed $c\le x_{j+1}/x_j^a\le K_0(1+1/c)$, so one can take $K=\max(|\log c|,|\log(K_0(1+1/c))|)$. Take the marks small enough that $u_r=\log(1/D_*)>1+K/(1-a_+)$, also bounded above for the chosen positive marks on the compact interval. Since $x_1\asymp b$, we obtain uniformly

$$
\log\log(1/b_r(t))=r\log(1/a)+O(1).
\tag{5}
$$

In particular the thresholds tend uniformly to zero. These estimates use only bounded errors.

Put $P=-\log(\lambda_1\lambda_2)>0$ and $Q=\log(\lambda_1^2\lambda_2^2\lambda_3)>0$. For each large $n$ take $m$ nearest to $nQ/P$. Subtracting the exterior expression in (5) from the interior one gives

$$
\log\log(1/b_{i,m}(t))-\log\log(1/b_{e,n}(t))
=mP-n(Q+t)+O(1)=-nt+O(1).
$$

The rounding error is at most $P/2$ even when $Q/P$ is rational or very small. The signs at $-t_0,t_0$ are opposite for large $n$. There is an **exact equality** of the two thresholds at some $t_n=O(1/n)$. Reaching the respective marks joins $X$ to $I$ in forward time and $Y$ to $E$ in backward time. The four untouched edges give (1). The fields converge to $v$ in $C^3$. Irrationality, a transverse intersection of the two threshold graphs and a uniform size of a tubular neighborhood of the new connections are all unnecessary.

## 4. Keeping precisely the desired connections

Fix one field $W$ obtained in Section 3. Here and below smallness in local constructions may depend on this field. Its equilibria are hyperbolic and finite by compactness and continuation. We can perturb it arbitrarily little in $C^3$ so that (1) are its **only** saddle connections and all periodic orbits except $D$ are hyperbolic, while fixing the six trajectories and a neighborhood of $D$. We give details so that extra branches at the winding saddles require no assumption.

Take disjoint small closed isolating disks about the equilibria, and a thin closed annulus about $D$ disjoint from the six closed-up edges and the disks. Take both boundary circles transverse to the field, with flow crossing both in the same radial direction. To see this, choose an increasing angular time around $D$. The scalar return displacement has a double zero and can be made positive on both sides by the radial sign convention. For small initial radii on either side, subtract a small positive constant from the radial differential equation until the one-turn displacement vanishes. Such constants tend to zero since the parameter derivative of the return is strictly negative. Each auxiliary periodic graph is transverse to the original flow. The two graphs lie on their respective sides for sufficiently small initial offsets, since the required correction is quadratic in that offset and the uncorrected separation from $D$ is of first order over one turn. The annulus contains no other periodic orbit. A periodic orbit cannot cross a transverse boundary circle on the sphere, since every crossing would have the same sign.

Let $K_*$ be the union of the disks, annulus and six edges with endpoints. Use a smooth function $\rho$ zero there and positive on its complement, obtained for instance by summing nonnegative bumps on a countable cover of that open complement with coefficients ensuring convergence in every derivative. With $J$ the positive quarter-turn for an oriented metric, use

$$
W_s=W+s\rho JW.
$$

This changes no zeros, fixes the local saddle branches in the disks and preserves all of (1). Any additional saddle connection has a segment where $\rho>0$. Otherwise it could not travel between the local branches outside the disks except along a prescribed orbit, by uniqueness. The disks can be chosen to cut only the incident ends of the prescribed edges, with no complete nonconstant orbit contained in one disk. Any periodic orbit other than $D$ also meets $\rho>0$.

For a regular trajectory segment starting at a fixed point $z$ and meeting $\rho>0$, the endpoint $\Phi_s^T(z)$ has parameter derivative strictly transverse to $W_s$ at time $T>0$. In fact the variational integral transports $\rho JW$ at each intermediate point by the remaining flow derivative. The remaining flow derivative preserves orientation and transports the velocity to the terminal velocity. The oriented area of $(W_s,\rho JW)$ is $\rho|W|^2$, so the transverse contributions all have the same sign and some are strictly positive.

Choose fixed points on the outgoing and incoming local saddle branches inside the disks. At any additional connection the equation $\Phi_s^T(z_{\rm out})=z_{\rm in}$ has invertible derivative in $(s,T)$ by the preceding observation. Such pairs are isolated, hence countable over the finitely many branch choices. This excludes only countably many $s$.

For periodic orbits use a countable collection of short transverse sections intercepting every orbit that meets $\rho>0$, locally in parameter. Such sections follow from flow boxes with a fixed transversal for nearby parameters and second countability in parameter times phase space. On each, with $z=z(x)$, consider

$$
\Phi_s^T(z(x))=z(x),\qquad T>0.
$$

Near solutions meeting $\rho>0$ this is a one-dimensional smooth locus (at least $C^1$), again by the two derivatives in $(s,T)$. The transverse multiplier is positive because the flow preserves orientation. Where it equals one, the derivative in $x$ of the difference is tangent to the flow, so $s$ restricted to this locus has zero derivative. The critical values have measure zero by the one-dimensional Sard theorem. Equivalently, in a compact coordinate interval cover the zero-derivative set by intervals on which the derivative has magnitude below $\epsilon$, taking disjoint components of this open set. Their images have total length bounded by $\epsilon$ times the interval length. Use countably many compact intervals. Thus we can choose $s$ arbitrarily small avoiding both exceptional sets.

Write $w$ for such a field. We still have $w$ arbitrarily close to $v$, with the original sectors at $A,B,C$ and the same double orbit.

## 5. Seven successive portrait changes at $w$

### 5.1. Where trajectories can go

The only possible directed circuits in (1) are the loop $AA$ and the two edges $BC,CB$. There is just one directed edge between $A$ and $B$, and $E,I$ are terminal in one direction each. The following side information matters.

- At $A$ the two other branches are outside the loop. A nearby trajectory can keep following the loop only on its inside. There the exponent of the return map is $\lambda_1<1$, so the return distance exceeds the starting distance sufficiently near zero. This loop cannot attract a forward trajectory.
- At $B$ the other two branches are outside the heart $BC\cup CB$, and at $C$ they are inside it. Hence a passage from one heart edge to the other following the heart requires the interior at $B$ and the exterior at $C$. A trajectory shadowing a circuit cannot switch sides on an edge. This is the nonmonodromic heart of [IKS, §§2.1.2 and 3.5](https://arxiv.org/pdf/1506.06797#page=4).

These properties concern local sectors. The new long connections use the same local half-branches at $X,Y$ as the original $XY$. In particular the attachments stated above are unchanged.

Every unstable saddle branch of $w$ outside the six assigned outgoing branches ends at a sink, an attracting periodic orbit or the attracting side of $D$. Indeed, by [Poincaré–Bendixson on the sphere, Theorem 2.2.15](https://bpb-us-e2.wpmucdn.com/sites.ua.edu/dist/8/406/files/2025/12/ET-Book-V01.pdf#page=133), the remaining possibilities would be a connection to a saddle or approach to a closed chain of connections. Section 4 excludes the former, and the two sector checks exclude the latter. Hyperbolic sources and repelling periodic orbits cannot be forward limits of such a branch.

### 5.2. A local affine family

Use seven independent perturbations of $w$, each linear in its scalar control.

First take a transverse bump supported strictly inside the annulus of Section 4. Give its control $u$ the sign for which $u>0$ creates two hyperbolic periodic orbits near $D$. Indeed one can change the return displacement at zero to first order by a negative transverse bump in the positive-displacement coordinates of Section 4. The displacement then has a negative minimum for small $u>0$, is strictly convex near zero and is positive away from zero on both sides locally. This gives exactly two simple zeros. The annulus may be taken inside that return chart, meaning that every complete orbit staying in it crosses the section within that chart. No periodic orbit crosses either boundary and the outside field is unchanged along this first axis. Thus for the first step the unique semistable orbit is lost. Moreover a trajectory entering through the incoming boundary is trapped before it can reach the other boundary, both for $u=0$ and for small $u>0$, by a periodic orbit separating the boundaries.

Next orient the sphere so that **left** along $AA$ is the exterior of the loop. In disjoint regular boxes, one on each of the six actual connections of $w$, use transverse perturbations with controls $z_1,\ldots,z_6$ moving the outgoing branch to the left of the incoming continuation at positive control. The boxes miss the annulus and the saddle neighborhoods. For this fixed $w$, even the long winding edges admit such boxes. After small incident ends are removed the six arcs are disjoint compact embedded arcs. A sufficiently small box meets only a single passage of its own arc.

We claim that in a sufficiently small nonnegative cube the **exact** number of saddle connections is

$$
N(u,z)=\#\{j:z_j=0\}.
\tag{6}
$$

First, sections on the unassigned outgoing branches near the saddles have small intervals of points that are captured for every sufficiently small choice of the nonnegative controls. At $w$ follow each branch for finite time into a trapping neighborhood of its hyperbolic attractor, or across the incoming boundary of the annulus. Hyperbolic trapping persists, and capture in the annulus was just checked. There are only finitely many such branches.

Each zero control leaves its whole assigned connection intact. For a positive control, follow the broken unstable branch. It arrives strictly to the left of the designated incoming separatrix, since the only change along the edge is the bump in its own box. At the saddle it passes into the adjacent sector and leaves strictly to the left of the outgoing branch bounding that sector. For example, in an oriented chart with flow entering down the positive vertical axis, its left side is the quadrant to the right of that axis. It leaves along the positive horizontal axis on the upper side, again the left side of the flow. If that outgoing branch is assigned, the next regular transition preserves transverse order and takes its center to the center or to the left. A point already strictly on the left stays strictly on the left. In signed transverse coordinates on sections outside the two saddle disks, the regular map $R$ has $R(0)\ge0$ and $R(x)>R(0)$ for $x>0$. Thus no later transition can land it on the next stable separatrix.

For precision, on the six directed edges consider the successor rule that at the head follows the outgoing branch adjacent on the left, stopping if unassigned. The rule has no cycle. Any cycle would have to be supported on $AA$ or the heart. The loop cannot repeat on the exterior side. For the directed heart, left is consistently the same side of the Jordan curve along both edges, whereas the two vertices require opposite sides. Thus after at most six edge visits the route reaches an unassigned exit. It then enters a capture interval. All the required near-edge passages really occur for sufficiently small controls. In each fixed sector the map to an outgoing section tends to its central endpoint as the incoming distance tends to zero. Regular maps are continuous, and the number of transitions and of routes is bounded. Consequently shrinking the cube once suffices even if some positive controls are arbitrarily small compared with others. There is no long-time uniformity requirement as $w$ varies.

This exhausts the unstable branches of all saddles and proves (6). In particular a detour creating a new saddle connection cannot compensate for a broken edge on this side of parameter space.

The optional [finite check](check.py) follows this successor rule for both choices of $XY$ and either side of the heart. It only checks the combinatorics. The sector and capture arguments above are needed to relate that rule to actual trajectories.

### 5.3. Applying the dimension obstruction

Order the coordinates as $(u,z_1,\ldots,z_6)$. In the notation of Section 2, $S_0$ and $S_1$ differ by existence of a semistable orbit. On $S_j$ for $1\le j\le7$ the connection count is $7-j$. Consecutive strata therefore have inequivalent portraits. No assertion about the number of periodic orbits is needed once a connection is broken. Section 2 applies with $k=7$.

## 6. One unfolding through the prescribed field

The neighborhoods in Section 5 could shrink very fast. To handle the germ quantifier, choose fields $w_j$ from Sections 3–4 with

$$
\|w_j-v\|_{C^3}\le 2^{-j^2},\qquad j\ge 1.
$$

Write the affine family at $w_j$ as $w_j+M_j y$, with $M_j\colon \mathbb R^7\to C^3(TS^2)$ linear. Its conclusion holds on some cube $[0,d_j]^7$ with $d_j>0$. Let $p_j=2^{-j}e_1$, $r_j=2^{-j-3}$, and let $\chi$ be a smooth bump supported in the open unit ball, equal to one on the half-ball. Choose $\delta_j>0$ with $\delta_j\|M_j\|\le 2^{-j^2}$. Set

$$
U(p)=v+\sum_{j\ge1}\chi\left(\frac{p-p_j}{r_j}\right)
\left(w_j-v+\delta_j M_j\left(\frac{p-p_j}{r_j}\right)\right).
$$

The balls are disjoint and avoid zero. Every derivative of order $l$ of the $j$th summand is bounded in $C^3$ norm by $C_l 2^{-j^2}r_j^{-l}$, summable for each $l$. Thus the map is smooth in the parameter, jointly $C^3$ in parameter and phase, and $U(0)=v$. For

$$
p=p_j+(r_j/\delta_j)y,\qquad
y\in[0,\min(d_j,\delta_j/(4\sqrt7))]^7
$$

it agrees exactly with $w_j+M_j y$. Every neighborhood of zero contains such a whole cube. Restricting any proposed continuous parameter map to one of these cubes contradicts Sections 2 and 5. This proves the theorem.

## 7. Relation to earlier work and scope

- [Ilyashenko, Kudryashov and Schurov, §5.2, Conjecture 1](https://arxiv.org/pdf/1506.06797#page=35) pose the six-parameter assertion. Their sparkling asymptotics and diagram invariant are the starting point. Here the two sequences are made to meet while the double orbit is kept. We use the resulting **individual field** to construct successive changes in a test unfolding. We do not infer nonversality from inequivalence of generic families.
- [Goncharuk and Kudryashov, §§5.3–5.4](https://arxiv.org/pdf/2003.01269#page=24) formulate the continuous-map issue. This proof does not require preservation of their numerical invariant under such maps. [Ilyashenko, Minkov and Shilin](https://link.springer.com/article/10.1134/S1560354726060018) study weak equivalence of standard subfamilies for the two-saddle tears of the heart. Neither their arithmetic hypotheses nor a homeomorphic change of base enter here.
- [Denis Titov, PC-14976, issue 10812](https://github.com/OpenRSI-Foundation/physics-commons/issues/10812), [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/6b5f27cb609bb1b40a45ec30e55c901a55195f48/pc-14976/proof.md), uses Borsuk–Ulam and a single smooth germ with small test regions for a different finite-regularity degeneracy. Those ideas are used here. The additional step is to build the required dimension obstruction from successive strata in the specified polycycle, without requiring a preassigned sphere of pairwise inequivalent antipodes or a high-order periodic orbit.
- [A. V. Dukov, *Saddle connections*, Definition 4 and Theorem 4](https://www.mathnet.ru/php/archive.phtml?jrnid=sm&option_lang=eng&paperid=10096&wshow=paper) treats the birth of systems of connections inside a neighborhood of the chosen basis connections. With the original five edges as basis, $EY$ and $XI$ in (1) are both exterior in that terminology, because $E$ and $I$ are outside a sufficiently small neighborhood of the graph. Section 3 proves their joint occurrence directly.
- [PC-14980, issue 14703](https://github.com/OpenRSI-Foundation/physics-commons/issues/14703), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/ba882ea9c21e34fa1cc13514b68bcaa540663546/pc14980/proof.md), concerns functional moduli with two double cycles and moderate equivalence. Its arc classification is not used here. The broader nonversality announcement for codimension twelve in [Ilyashenko's slides, p. 32](https://www.mathnet.ru/PresentFiles/27099/globiff.pdf#page=32) concerns a different configuration.

The conclusion is a lower bound on the base dimension for versality at this stratum. It does not settle the higher-dimensional clause of the original conjecture or classify continuous maps of arbitrary unfoldings.
