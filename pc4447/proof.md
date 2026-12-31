# A finite twist orbit for each supported contact structure

## 1. Claim and dependence on prior work

Fix a closed, connected, oriented, irreducible three-manifold $M$ with nonempty torus JSJ decomposition, **all of whose pieces have finite-volume hyperbolic interiors**. Allow loop edges and multiple edges. Consider transitive smooth Anosov flows $X$ for which the following holds.

**Condition (T).** For each canonical torus there is an embedded representative in its isotopy class transverse to $X$, with a circle leaf of the weak stable trace and a circle leaf of the weak unstable trace representing linearly independent classes in the first homology of that torus. Topological transversality in flow boxes suffices. The representatives need not be chosen simultaneously. There are no prescribed slopes, determinants or plug models.

**Theorem.** Subject to the inputs below, on this fixed $M$ these flows have only finitely many **marked** periodic data sets and only finitely many orbit equivalence classes via homeomorphisms isotopic to the identity. In particular they give only finitely many classes for [PC-4447](https://openrsi.foundation/openrsi-physics/commons/p/PC-004447/). The same finiteness applies to their topological orbit models up to the equivalence in the question. This is a partial result for the nonsingular case. The example in [the appendix](example.md) shows why this case occurs.

For a flow $X$ on $M$ put

$$
P_X=\{g\in\pi_1 M\setminus\{1\}:\ g\text{ fixes a point in the lifted orbit plane}\}.
$$

This is conjugacy invariant, includes inverses and uses arbitrary traversals of closed orbits. We keep the marking on $\pi_1 M$. We do not require preservation of the direction of time for the final equivalence. The ambient orientation must be preserved, as in [K3, Problem 3.21](https://math.berkeley.edu/sites/default/files/surv-295-ruberman-watermarked-author-pdf.pdf#page=145). An isotopy from the identity guarantees this. If arbitrary changes of coordinates are used to pass to topological models, a full homeomorphism orbit splits into at most two under the orientation-preserving subgroup, by the orientation character.

The first new step is to restore **isotopy** finiteness of each sign of the supporting contact structure in this family. This uses a finite-index stabilizer separately for each flow and a finite number of ambient twist orbits. There is no uniform-index assumption. It controls classes crossing arbitrarily many JSJ tori, which are outside a restriction to individual vertex groups. The second step recovers peripheral periodic classes using common totally linked points, with no assumption of contact detection for those classes.

Here and below we take the following as external inputs, including their stated marking conventions.

* **BP** — [Barthelmé–Paulet, v1, Definitions 2.8, 7.1 and Corollary 5.17](https://arxiv.org/html/2608.13526v1). On a quasi-transverse torus for a transitive pseudo-Anosov flow the three-dimensional twist in a compact-leaf direction has a self orbit equivalence **in that mapping class**. We use the stated corollary for the nonsingular case and embedded transverse tori. Its marked formulation is essential. An equivalence to the pushforward under an unspecified homeomorphism would be automatic and insufficient.
* **BM** — [Bowden–Massoni, Theorem D](https://arxiv.org/abs/2510.15325v2). An orbit equivalence of oriented smooth Anosov flows respecting the weak orientations has a smooth representative in its isotopy class carrying the supporting bicontact structure to one deformable to the target through bicontact structures. We only use the resulting separate contact isotopies. We use the usual identification of smooth and topological mapping classes in dimension three, see [the dimension-three comparison in Remark 10.6](https://arxiv.org/pdf/1907.03949#page=25).
* **CGH** — [Colin–Giroux–Honda, Théorème 6](https://www.numdam.org/article/PMIHES_2009__109__245_0.pdf#page=2). Tight structures of fixed finite Giroux torsion on a closed three-manifold have finitely many orbits modulo isotopy and torus twists. We use the incompressible-torus formulation in [BC, Theorem 2.2](https://arxiv.org/html/2609.03700v2). For oriented Anosov flows we use supporting pairs with tight, zero-torsion components as in BC §§3 and 6.2, with the negative sign treated on the oppositely oriented manifold. Counting coorientations if needed costs a factor of at most two on a connected manifold.
* **BC** — [Bowden–Colin, v2, §5](https://arxiv.org/html/2609.03700v2). We assume only the following restricted form of their Theorem 5.1 on the orienting cover. Separate isotopies of the supported contact structures imply equal periodicity for each nonidentity element with **cyclic centralizer**. See §4 for the precise scope and the discrepancy in the text. We do not assume the disputed scalloped detection step.

* **BFM** — [Barthelmé–Fenley–Mann, Theorems 1.1 and 1.3](https://e.math.cornell.edu/people/mann/papers/scal4.pdf). For transitive Anosov flows equality of the unoriented periodic data gives equivalence up to isotopy and possible periodic Seifert flips. No such piece occurs here. We use the classification on the base manifold.

[Yu, PC-13032, §8 of the pinned proof](https://github.com/hmyuuu/OP/blob/05ad585149ecafdb2ef61e021001fdf40cf6f391/problems/pc-013032-finiteness-anosov-pseudo-anosov-flows-closed-toroidal-3-manifold/proof.md) addresses descent of **unmarked** finiteness and uses BP for twists inside free Seifert pieces. We do not claim that descent or BP's graph and skew cases. Here the target is different. On an all-hyperbolic decomposition BP's all-skew hypothesis would give a globally skew flow by BP §7, Lemma 7.5 and the first case of Proposition 7.7. A skew orbit plane is a diagonal strip with Hausdorff leaf spaces and no adjacent lozenges sharing a side. It cannot have a transverse incompressible torus, whose trace has no corner orbit and would require side adjacencies by BP Proposition 2.11. The obstruction persists in finite covers. [Chen, PC-13033](https://github.com/Schuture/physics-commons-solutions/blob/83595e351b5b949581bef66c522770f73c8ecc39/swarm/PC-013033/solution.md) treats a fixed hyperbolic drilled manifold. No such fixed exterior is assumed in our theorem.

## 2. From two circle directions to finitely many marked contact pairs

Fix once and for all the connected finite cover $p:N\to M$ with group

$$
H=\ker(\pi_1 M\longrightarrow H_1(M;\mathbb F_2)).
$$

It is finite index since $M$ is compact. Both orientation characters of the strong line bundles factor through mod-two homology. Thus for every $X$ the lifted flow $Y$ has orientable strong lines and oriented weak foliations after choices. The cover inherits the ambient orientation. The lift is smooth Anosov. To check transitivity, closed orbits are dense downstairs by the Anosov closing lemma and transitivity. Every lift of a periodic point is periodic, since a full circuit permutes a finite fiber. Thus the nonwandering set upstairs is all of $N$. The spectral decomposition of an Anosov flow into finitely many disjoint closed transitive basic sets and connectedness give transitivity. For another direct proof, on a connected space dense periodic points give arbitrarily fine chains between any two open sets, using full periods along a finite chain of nearby periodic points. Anosov shadowing then gives transitivity, as in the appendix.

The inverse images of the canonical tori are the JSJ tori of $N$ and cut it into hyperbolic pieces, by [Aschenbrenner–Friedl–Wilton, Theorems 1.14–1.15](https://arxiv.org/pdf/1205.0202#page=13). Every embedded incompressible torus is isotopic to one of them. Indeed, after minimizing intersections, any remaining intersection gives essential annuli in the cut pieces, which are acylindrical. Boundary-parallel annuli can be removed starting with an outermost one. A disjoint incompressible torus is peripheral by atoroidality. These are the standard JSJ torus arguments, see also [Hatcher, Notes on Basic 3-Manifold Topology, §1](https://pi.math.cornell.edu/~hatcher/3M/3M.pdf).

Topological transversality is enough even for a smooth flow. In the short flow collar of a compact topological transversal the signed time coordinate is continuous with flow derivative one. On a smaller collar approximate it uniformly by a smooth function with positive flow derivative. In each smooth flow box the coordinate has the form $t+f(x)$, so smooth just $f$, then use a finite smooth partition of unity. The flow derivatives of the partition introduce error bounded by a fixed constant times the uniform approximation error. The zero level meets every short collar fiber exactly once and slides to the original torus by an ambient isotopy along the fibers. It has the same two circle classes since both weak foliations are flow saturated.

Lift each isotopy to a transverse representative. On each component of its preimage a lift of either compact leaf closes after finitely many circuits. Its homology pushes forward to a nonzero multiple of the original class, so the two lifted directions are still independent. This also proves that the test on the **base** suffices for (T) on $N$.

Write $S_1,\ldots,S_r$ for the fixed JSJ tori of $N$. In the oriented mapping class group let $D$ be generated by all twists on incompressible tori. There is a surjection

$$
q\colon\bigoplus_{j=1}^{r} H_1(S_j;\mathbb Z)\longrightarrow D .
$$

Indeed, in a product collar with torus coordinate $x\in\mathbb R^2/\mathbb Z^2$ a twist by $v$ sends $(x,t)$ to $(x+\rho(t)v,t)$ with $\rho$ constant 0 and 1 near the respective ends. Multiplication adds vectors. Disjoint collars commute. Moving an embedded torus by isotopy transports this rule, with a possible sign for the normal choice. Equivalently, changes of torus coordinates act through their integral linear parts, since torus diffeomorphisms are isotopic to affine maps. We require no injectivity of $q$.

For this particular $Y$ choose the two classes $a_j,b_j$ on each $S_j$ transported from its transverse representative. A transverse torus is quasi-transverse with zero tangent orbits. Apply BP Corollary 5.17 to **each** compact leaf, stable and unstable (or reverse time). A self orbit equivalence on a connected manifold has a constant sign along flow lines, by local flow boxes. Its square preserves the time direction and hence the weak stable and unstable foliations individually. Its fourth power also preserves both chosen weak orientations, since each sign for the square is constant. The ambient sign is positive already in the twist class. BM Theorem D applied to these powers shows that

$$
q\left(\bigoplus_j (4\mathbb Z a_j+4\mathbb Z b_j)\right)
\subseteq
\operatorname{Stab}_D([\xi_+(Y)])\cap\operatorname{Stab}_D([\xi_-(Y)]) .
$$

Here brackets mean contact isotopy. The smooth representative supplied by BM is sufficient because the action on these brackets factors through the smooth mapping class. This argument never differentiates an orbit equivalence.

The sublattice on the left before projection has finite index

$$
I(Y)=\prod_j 16\,|\det(a_j,b_j)|.
$$

Consequently **each** of the two $D$-orbits meeting this flow is finite, of size at most $I(Y)$. To pass to a whole family, fix a sign. CGH gives a finite list of $D$-orbits of available contact isotopy classes. Discard those not meeting the family. In each remaining orbit choose one flow realizing a member. The preceding bound for that one flow bounds the size of the entire orbit. Summing over this finite list proves finiteness of the actual isotopy classes. Repeat for the other sign and take the Cartesian product. This proves marked contact-pair finiteness without any requirement that the two separate CGH changes of coordinates agree.

In particular, on any one fixed oriented cover the same argument proves contact finiteness whenever the group generated by incompressible torus twists has a finite-index subgroup represented by oriented self orbit equivalences for each lifted flow. The two independent directions give a geometric sufficient condition, including in the presence of loop edges. With parallel directions the displayed lattice has infinite index in the corresponding summand. The argument gives no general conclusion in that case.

## 3. Periodic data descend with the marking

By the cyclic-centralizer part of BC specified in §1, the finite list of ordered contact isotopy pairs on $N$ yields only finitely many restrictions of $P_Y$ to elements with cyclic centralizer in $H$. Section 4 and the [relative rigidity lemma](recovery.md) give a unique full marked $P_Y$ for each restriction. This is stronger than an unmarked list modulo automorphisms of $H$.

The universal covers and lifted flows for $M$ and $N$ are the same, so the two orbit planes agree and the upstairs action is the restriction to $H$. For each $g\ne 1$ in $\pi_1 M$ we have $g^2\in H$ and

$$
g\in P_X \quad\Longleftrightarrow\quad g^2\in P_Y .
$$

Indeed a fixed point gives a fixed point of the square. Conversely a point fixed by the square is periodic for the plane homeomorphism induced by $g$. This homeomorphism preserves orientation, because a deck transformation preserves both the orientation of the three-manifold and the time direction. The Brouwer plane translation theorem gives a fixed point, possibly a different point. The orbit plane is a plane and the fundamental group is torsion free, so the square is nontrivial. See also [Fenley–Pinsky–Shannon, §§2 and 4](https://arxiv.org/abs/2607.28139v1) for this plane argument. In particular no equality of embedded prime orbits or of their minimal periods is presumed.

This single inverse-image operation, identical for every flow on $M$, proves finiteness of the **marked** downstairs sets $P_X$. BFM Theorem 1.1 applies to any two with the same set. There are no Seifert components to flip, and the resulting isotopy equivalence is orientation preserving on $M$. No homeomorphism chosen on $N$ has been asserted to descend.

## 4. Removing the need for scalloped contact detection

There is a genuine scope issue in BC v2. Lemma 5.3 is stated generally. Section 5.3 starts with a hyperbolic assumption, saying that its purpose is to exclude scalloped behavior. Its Corollaries 5.9 and 5.12 distinguish the two rotation cases for nonperiodic cyclic quotients in that argument. The conclusion of §5 first excludes scalloped regions by assumption, then proceeds to discuss them and claims detection. The opening of §6.2 expresses a reservation about the general toroidal theorem. We therefore retain **as an explicit preprint hypothesis** only detection for cyclic-centralizer elements on a toroidal manifold, as in the loxodromic and parabolic portion of the conclusion of §5. We have not independently proved that contact implication or inferred it from the statement of BC Theorem 1.3. In particular, that theorem about individual hyperbolic pieces alone would not control crossings.

Here we verify the geometric hypotheses needed for the independent recovery argument. Work on $N$ throughout. In the JSJ tree, stabilizers of two incident distinct edges have trivial intersection by cusp malnormality in a torsion-free finite-volume hyperbolic vertex group. Indeed they stabilize distinct cusp points, and nonidentity parabolics have a unique fixed point. An element translating along the tree has cyclic centralizer since it acts by translations on its axis and the kernel fixes two consecutive edges. A nonperipheral elliptic element fixes just one vertex and is loxodromic in that vertex group, so has cyclic centralizer by discreteness and torsion freeness. These assertions apply to all their nonzero powers. Thus the elements with noncyclic centralizer are exactly those in conjugates of edge groups. An element with cyclic centralizer cannot preserve a scalloped region even up to powers, since such a stabilizer is virtually rank-two abelian by [Barthelmé–Frankel–Mann, Lemma 2.33](https://arxiv.org/html/2211.10505), giving a noncyclic centralizer for some power.

Conversely let $A$ be a lifted edge group. Each of our two compact trace circles yields an element of $A$ preserving a lifted weak leaf, hence having a fixed point by Axiom (A1) of the same paper. Their classes are independent. The orbit plane is not the product plane by its Theorem 2.5, since the manifold contains a hyperbolic vertex group and is not a suspension torus bundle. Apply the proof of [Barbot–Fenley, Lemma 5.3](https://arxiv.org/pdf/1007.0578#page=24) separately starting with the two directions in $A$. Each primitive direction has a fixed point by the plane power test. Each gives an $A$-invariant bi-infinite chain with that direction fixing the vertices. The two chains cannot coincide, since a point stabilizer is cyclic. Their Lemma 5.5 gives a common scalloped region, invariant under $A$. See also BFM Definition 2.7 and Proposition 2.14. This argument does not require that the two directions be an integral basis. The nonseparated leaves of the region exclude a skew plane. Thus hypothesis 2 of [the relative rigidity lemma](recovery.md) holds for both actions.

The lemma applies and recovers all the missing data. In particular, the conclusion no longer requires a finite list of peripheral slopes. The comparison uses the proofs of Proposition 4.14 and Lemma 5.20 of Barthelmé–Frankel–Mann only up to the bijection on noncorner fixed points. It avoids assuming that their later lozenge correspondence already holds for a missing peripheral element.
