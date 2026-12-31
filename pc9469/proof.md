# A criterion on the image of π₂ for PC-9469

## 1. Result

Let Q be a closed connected oriented spin manifold of dimension n ≥ 4. Give Y = S⁎Q its canonical cooriented contact structure. Write X = D⁎Q. The projection identifies π₁(Y) with G = π₁(Q) and π₂(Y) with π₂(Q), by the sphere bundle sequence. These identifications also hold for X. Here S⁎Q and D⁎Q are the unit cotangent sphere and disk bundles for a metric on Q.

Let W be **any** topologically simple exact filling of Y in the question. In particular c₁(W) = 0 and i₁ from G into π₁(W) is injective. We take based homotopy groups and write

    i₂ : π₂(Y) → π₂(W),       B = im i₂ .

The action of G on B is through i₁. A character below is a homomorphism of abelian groups to the nonzero complex numbers under multiplication.

**Theorem.** Suppose B has a nontrivial character with finite orbit under G. Then i₁ is an isomorphism and W is 1-uniruled in the precise sense of PC-9469. It suffices that **i₂ is nonzero** if either

1. G is virtually abelian, or
2. B is finitely generated as an abelian group.

More explicitly, there is a number 0 < Λ(W,λ) < ∞ such that for every dλ-compatible J with λ ∘ J = dϕ near the boundary, where the boundary is a regular maximum level, and every interior point p at which J is integrable on a neighborhood, there is a proper nonconstant J-holomorphic curve through p in the interior. Its source is a connected genus-zero Riemann surface S with H₁(S,ℚ) = 0 and its dλ-area is at most Λ(W,λ). The number is allowed to depend on the filling.

In the first case, if π₂(Q) ≠ 0, the canonical filling satisfies the premise of PC-9469. Every possible exception to filling independence for this Y has to kill all of π₂(Y). This gives the conclusion for every Weinstein filling in that case. The second case also applies to every nonzero i₂ when π₂(Q) is finitely generated as an abelian group.

Section 5 constructs examples for every n ≥ 6 with G = ℤⁿ, π₂(Q) = ℤ² as an abelian group, and **no nontrivial invariant character at all** on π₂(Q). In those examples i₂ is either zero or injective. In the latter case the theorem applies. Section 6 proves that neither the canonical filling nor any of its connected finite covers admits an untwisted semidilation over any field.

Use a coorientation-preserving boundary identification. Even if one reads the kernel condition alone in PC-9469, the sign of a defining form relative to the standard one is constant by connectedness. The fiber antipodal map on S⁎Q reverses that sign and covers the identity on Q, so the hypotheses are unaffected. The cotangent splitting identifies the complex tangent bundle of X up to homotopy with the pullback of the complexification of TQ. Its determinant is trivial by orientability. Splitting off the complex normal line at the boundary gives c₁(ξ) = 0.

The ADC assertion for this dimension range is [Z1, Definition 3.5 and Example 3.7]. Only the contractible orbits below each cutoff enter, with Conley–Zehnder index plus n − 3 strictly positive. No uniform lower bound on the sequence of contact forms is used.

The relative handles of a Weinstein filling have index at least n, so for n ≥ 4 the boundary induces isomorphisms on π₁ and π₂. It also induces an injection on H², giving c₁ = 0 from the boundary.

## 2. A transfer argument on covers

For §§2–3 allow X to be any topologically simple exact filling of a connected cooriented ADC boundary with π₁(Y) → π₁(X) an isomorphism. Use positive boundary identifications for both fillings. Denote universal covers by a tilde. A subscript H on X or Y indicates the connected cover corresponding to a finite-index subgroup H of G. The boundary of X_H is Y_H. We always work in the contractible loop sector, over ℂ in §§2–5.

An admissible line system on L₀M, the contractible free loops of M, is a rank-one local system trivialized on constant loops. By the evaluation fibration with its section, π₁(L₀M) is the semidirect product of π₂(M) by π₁(M). Thus admissible line systems correspond to invariant characters of π₂(M) [Z1, §3.4]. On a simply connected cover every character works.

**Transfer lemma.** Assume the following data exist.

- An admissible line system ρ on L₀X_H with SH(X_H,ρ) = 0.
- An admissible line system σ on L₀W̃. On one component C of the preimage of Y its restriction agrees with the pullback of ρ from Y_H, respecting the trivializations on constants.

Here C is a copy of Ỹ since i₁ is injective. No extension of the cover Y_H to a finite cover of W, or invariance of σ under deck transformations of W̃, is assumed.

Then i₁ is onto and W is 1-uniruled. Moreover, on identifying C with Ỹ, the image of Hᵈ(W̃) → Hᵈ(C) contains the image of

    Hᵈ(X_H) → Hᵈ(Y_H) → Hᵈ(C)                           (1)

for every d. The same inclusion holds for each further connected finite cover of X_H on which SH with the pulled back system vanishes.

### 2.1. Which cochains and which comparison are used

We give the coefficient argument because applying either of [Z1, Propositions 3.16 and 3.19] alone would miss a hypothesis here. Use the positive, full and Morse complexes of [Z1, §§2–3], with action convention A = −∫λ + ∫H dt. For a cover M′ → M and an admissible line system τ upstairs, replace the fiber at each contractible orbit x of the base by

    ∏ over lifts x′ of x of τ(x′),

tensored with its orientation line. Use the analogous product at each Morse critical point. Take a finite base action window first, then the direct limit over windows as in [Z1, (2.7) and Proposition 3.4]. All geometric data are chosen downstairs. This construction uses no analytic compactness assertion for arbitrary curves escaping on a noncompact cover.

For each contributing cylinder, specifying its output lift uniquely determines the whole lift, including the input lift, since the circle in the cylinder maps to a contractible loop. Use parallel transport along the lifted family of parametrized loops from input to output. In a cap use the constant loop at the marked end and the given trivialization along the Morse part. The same rule applies to continuation, boundary evaluation, restriction and homotopies. At a fixed output coordinate only finitely many terms occur, by the finite base window and the compact zero-dimensional counts downstairs. Thus infinite products cause no summation over an infinite fiber. Along each compactified one-dimensional family the lift from a fixed output persists, and parallel transport agrees at the ends with composition along the broken paths. Consequently the signed boundary identities hold componentwise. In particular, the differentials square to zero, the continuation homotopies lift, and the Morse term computes ordinary cohomology of M′ by the lifted Morse cells with product cochains [Z1, §3.3].

Write δ for the degree-one connecting map from positive cohomology to H⁎(M′) and P for its composition with boundary restriction. The homotopy identifying P with the exterior evaluation count is [Z1, §3.1, especially Proposition 3.2]. Both ends of that homotopy use the same transports by the preceding lifting rule. We only use the direct limit of finite-window maps. We never interchange an infinite product with a direct limit.

For clarity, the comparison needed below can be made in one sufficiently large window for each input class. In [Z1, Proposition 3.12 and the proof of Theorem A] the two base fillings admit common data outside the stretching hypersurface in that window. The rigid positive differential cylinders and the rigid counts defining the exterior representative of P lie there and agree, with orientations. This is exactly where ADC and injectivity on π₁ enter. Contractible asymptotic orbits in a filling are contractible in Y, and an additional negative puncture in the exterior would subtract strictly positive degree in the index argument. The integral gradings match because the Chern classes vanish.

We use that proposition for the base curves, including its regularity convention [Z1, Remark 3.13 and Propositions 2.17, 3.3–3.4]. It does not assert that arbitrary holomorphic curves agree between fillings.

The common exterior retracts to Y. Thus the two lifted counts on specified exterior components agree whenever the systems agree there. For an input with lifts on Y_H, pull its coordinates back to C by the covering C → Y_H and put zero on every other exterior component over Y in W̃. Every contributing exterior cylinder or cap stays in one component. Hence this prescription takes positive cycles to positive cycles and gives the same pullback followed by extension by zero for P.

The finite cover complex computed by lifting base data on X is the usual one on X_H. Indeed contractible orbits and trajectories there project to the contractible sector below, every base orbit lifts on each sheet, regularity is inherited by the local diffeomorphism, and a cofinal sequence of slopes lifts to a cofinal sequence.

There is a minor Morse convention here. A lifted Morse function can have several minima. Use the comparison from small nondegenerate Morse perturbations in [Z1, Proposition 2.10] downstairs and lift its counts. On the positive action layers it is triangular with identity on the associated graded (trivial cylinders have identity transport), and on the constant layer it is lifted Morse continuation. This proves the same quasi-isomorphism by filtration and direct limit. Uniqueness of the minimum will only be used on the target base in §3.

One can use the common window data for any given finite-cover class by filtered continuation at fixed Hamiltonian [Z1, Proposition 2.14 and (3.1)]. Equivalently the inclusions and identity-up-to-homotopy continuation in that proof lift by the same rule. No common choice of Floer data for all windows and both full complexes is needed.

### 2.2. A class supported on a single boundary component

The tautological sequence and SH(X_H,ρ) = 0 make δ onto H⁎(X_H). Apply the preceding comparison to a preimage of any class there. The result under P on W̃ is its boundary value from (1), extended by zero. Since P factors through H⁎(W̃), this proves (1).

For the unit the result is the function equal to 1 on C and 0 elsewhere. Restriction from H⁰(W̃) gives only constant functions since W̃ is connected. Thus C is the entire inverse image of Y. The cosets of i₁(G) in π₁(W) index these components, so i₁ is onto. Moreover the lifted twisted δ for W hits the class 1 of H⁰(W̃). This last statement only uses the connecting map. No ring or unit in an infinite-cover Floer theory is required.

## 3. From the lifted connecting map to one area bound

We detail the passage to the compact domain, adapting the vanishing case of [Z1, Theorem 5.4]. The input is the hit on H⁰ just proved, with products over lifts. No implication from existence of curves to a nonzero count is being used.

**Fix the geometry for the action cutoff.** Perform §2 with fixed enlargements of both fillings in their completions. Use the same positive nondegenerate contact form β for ξ, multiplied by one sufficiently large constant c. In the radial coordinate for each original boundary form α the new boundary is the graph r = cβ/α > 1. Thus both outer forms equal cβ as required in [Z1, §3.2]. Write V for the enlargement of W. This is another filling of the same contact manifold with the same homotopy data. Identifications of covers and line systems transport by the collar retraction. Take a small fixed ε > 0 such that the inner truncation V₀ at level 1 − ε in the Liouville collar of V contains W in its interior. On the source and its finite cover this changes only the radial cutoff. Symplectic cohomology with the transported line system is unchanged by the cofinal continuation comparisons in the same completion. The two radial functions differ by a positive factor bounded above and below on the compact boundary. Thus one may interleave the exhausting Hamiltonians, with the same continuation identities by parallel transport.

Take Zhou's Hamiltonian on the completion of V, zero throughout V with all nonconstant orbits outside V [Z1, §2.1]. Fix a Morse function as in [Z1, Definition 2.1] with its unique minimum m in the interior of V₀. Since the connecting map δ in §2.2 hits 1, there is a finite action cutoff −D at which this happens. The filtration is by actions at least −D. Here D > 0 is fixed before prescribing an almost complex structure or point. Indeed the positive representative has finitely many base generators. At a given generator the product over sheets has no effect on action. For this fixed Hamiltonian continuation in J preserves the cutoff and acts by the identity on the constant Morse cohomology [Z1, Propositions 2.14 and 2.17]. The componentwise argument in §2.1 applies to these homotopies, too.

**Prescribe J.** Given any convex compatible J₀ on V₀, extend it as in [Z1, Proposition 5.3 and proof of Theorem 5.4]. On the collar the potential has strictly positive radial derivative since dϕ(Z) = dλ(Z,J₀Z) > 0. After an additive shift it can be continued with positive radial derivative to equal the radial coordinate near the outer boundary. One may interpolate with an increasing cutoff where the radial coordinate lies above the shifted continuation.

Use the extension with λ ∘ J = dϕ on that collar and cylindrical near the outer boundary. The regularity step in [Z1, Proposition 2.8 and the paragraph following (5.1)] permits perturbations near the nonconstant Hamiltonian orbits, keeping J₀ and the intervening collar fixed. The relevant nonconstant solutions have an end there. Lifts and line weights change neither that regularity problem nor its solutions.

The degree-zero Morse cochain representing 1 has value 1 at every lift of m. There is no Morse coboundary in degree zero. Therefore a positive cocycle at this cutoff has a nonzero contribution to at least one such coordinate under the connecting cochain map. At a fixed coordinate this is a finite sum. Forgetting lifts and weights gives an actual solution u of [Z1, (5.1)] through m with one nonconstant asymptotic orbit of action ≥ −D. It is defined on the plane, holomorphic over the interior of V, and has Floer energy at most D by the fixed-Hamiltonian energy identity. On the holomorphic portion the energy is symplectic area.

**Cut the curve.** The component S of the inverse image of the interior of V₀ containing 0 has compact closure in the plane because of the asymptotic orbit. The restriction is proper into the interior, since S is relatively closed in the full inverse image and inverse images of compact sets in that interior stay away from infinity. It is nonconstant, since otherwise a boundary point of S would also map to m by continuity.

Here are details excluding holes. Take a regular radial level just inside the outer boundary of V and above V₀ in the cylindrical collar. The compact connected sublevel component containing 0 is a planar surface with boundary. Any inner boundary would enclose a disk with a portion mapping above that level. On the part of this disk above the level, the Floer energy is the integral of the exact form d(u⁎λ − H dt) in cylinder coordinates. The disk is away from the punctures 0 and infinity. H vanishes on the level and J is cylindrical there, so Stokes gives a nonpositive integral. Indeed on the oriented boundary the integrand reduces to the outward normal derivative of the radial coordinate, up to a positive factor, and this derivative is negative at a regular level for the superlevel region. This is the no-escape calculation of [Z1, Lemma 2.5].

Thus the compact component is a disk. Any simple closed loop in S now bounds a disk in that larger disk. If this smaller disk reached the boundary of V₀ or beyond, the extended potential would have an interior maximum there. The potential is strictly plurisubharmonic on the collar since −d(dϕ ∘ J) = dλ. The maximum principle rules this out, using a slightly lower collar level if necessary. Thus the smaller disk lies in S. This proves genus zero and H₁(S,ℚ) = 0.

**All points and the original boundary.** For any interior point p of V₀ choose a Hamiltonian diffeomorphism supported in the interior taking m to p. Such a map is obtained along a path using finitely many local Hamiltonian translations in Darboux charts. Apply the fixed-minimum argument to the pullback of the prescribed J₀ and push the curve forward. Convexity is unchanged near the boundary, integrability near p pulls back near m, and the area bound is unchanged.

Finally take the prescribed convex compatible structure on W and extend it compatibly to V₀, convex near the latter boundary, by the contractibility of compatible structures. Restrict the preceding curve to the component over the interior of W containing the marked point [Mc, Theorem 2.2]. To see the topology directly, a simple loop in this component bounds a compact disk in the planar source. If the disk meets or crosses ∂W, use a regular level of the convex potential just inside W, above the loop's image wherever it meets the collar. On the nonempty portion outside that inner level, Stokes gives area equal to the integral of λ on its boundary. The same outward derivative sign gives a strictly negative integral, impossible. The primitive here is the very same λ throughout V₀. Properness follows by relative closedness as before, and a constant component would contradict properness on a noncompact open surface. This proves the required statement for W with Λ = D. All curves used for the conclusion are downstairs, even when the coefficient system exists only on an infinite cover.

## 4. Obtaining the character

Return to X = D⁎Q. Let χ on B have a finite orbit and be nontrivial. Since ℂˣ is divisible, χ extends as an abelian-group character to π₂(W). For example, take a maximal extension by the union-of-chains argument. An omitted element can be added by assigning a root of the value of its least positive multiple already in the subgroup, or by assigning 1 if no such multiple exists. On W̃ this gives σ. No equivariance of the extension is needed.

The composite χ ∘ i₂ is fixed by the finite-index stabilizer H of χ in G. Identify π₂(X_H) with π₂(Y) as above. This character defines the required ρ on L₀X_H. With compatible basepoints the systems match on C. In particular only the restriction, and not the extension, has to be periodic under the boundary group.

The base Q_H is closed oriented and spin. By the cotangent isomorphism with local coefficients [Ab, Remark 4.1.2 and Corollary 6.1.2], [AFO, proof of Theorem 2] and [Z1, proof of Theorem D], SH in the contractible sector is the shifted homology of L₀Q_H with the corresponding line system. There is no orientation or spin twist here. Restriction to the based contractible loop space Ω₀Q_H has nontrivial monodromy χ ∘ i₂ on π₁(Ω₀Q_H). This connected H-space has zero twisted homology by [AFO, Proposition 3]. All fibers of evaluation therefore have zero homology with these coefficients. Its homology spectral sequence gives zero on the free loop component. This proves vanishing for this particular system, also on every further connected finite cover by the same π₂ calculation. The transfer lemma proves the first assertion.

If B is nonzero and finitely generated as an abelian group, take a nonzero character through B/pB for a prime p making this quotient nonzero. Its orbit is finite.

More generally, suppose G has a finite-index free abelian subgroup F. This holds in the virtually abelian case since G is finitely generated. Put R = ℤ[F], a Noetherian Laurent polynomial ring in finitely many variables. The universal cover chain complex of the associated finite cover of Q has finitely generated free cellular terms over R. Thus H₂(Q̃,ℤ) = π₂(Q) and its quotient B are finitely generated R-modules. A nonzero such B has a simple quotient R/𝔪, by finite generation and maximality. This field is finite by [Stacks, Proposition 10.35.19] applied over ℤ. Any nontrivial additive character of that field gives a character of B with finite F-orbit, hence finite G-orbit. This proves the two sufficient conditions and all the general assertions in §1.

## 5. Examples in which there is no invariant line downstairs

Fix n ≥ 6. Start with

    Q₀ = Tⁿ # (S² × Sⁿ⁻²) # (S² × Sⁿ⁻²).

This is spin, and collapsing the two summands gives a degree-one map to the torus inducing an isomorphism on π₁. Write t₁,…,tₙ for the generators of ℤⁿ. Over R = ℤ[ℤⁿ] the module π₂(Q₀) is free on two generators e₁,e₂. Indeed in the universal cover of the torus remove the locally finite lifts of the summing balls and attach the punctured summands. The punctured Euclidean part has H₂ = 0 by excision in these dimensions, and the gluing spheres have H₁ = H₂ = 0. Mayer–Vietoris and Hurewicz give the assertion with translates indexed by the deck group.

Let A be the integer matrix with columns (0,1) and (−1,1). Perform framed surgeries on 2-spheres representing the following list of R-module relations, for j = 1,2.

    t₁ eⱼ − A eⱼ,             (tᵢ − 1)eⱼ  for 2 ≤ i ≤ n.

One can realize this finite list by disjoint embedded spheres by general position since 4 < n, using paths to the basepoint. Changing a path translates the corresponding relation and does not affect the generated submodule. Each normal bundle is oriented with w₂ = 0 because the ambient manifold and the sphere are spin. Oriented bundles of rank n − 2 ≥ 4 over S² are classified by π₁(SO(n − 2)) = ℤ/2, detected by w₂, so the bundles are trivial. The trace is obtained by 3-handles and is spin since the obstruction in relative degree two vanishes. Its outgoing boundary Q is closed oriented and spin.

The 3-handles preserve π₁ and impose exactly the displayed relations on π₂ by cellular homology of the universal cover of the trace. From Q the dual handles have index n − 2 ≥ 4, hence preserve both π₁ and π₂.

The resulting module is ℤ² with t₁ acting by A and all other generators acting trivially. Indeed the relations reduce all translates to integer linear combinations of e₁,e₂ since det A = 1, and this action on ℤ² supplies the inverse map. The collapse map to the torus extends over the trace since π₂(Tⁿ) = 0. The oriented boundary relation in torus homology thus gives degree one for the resulting map f from Q to Tⁿ, which still induces an isomorphism on π₁.

Now det(A − I) = 1 and A³ = −I. Thus the coinvariants of π₂(Q) vanish, while on the sixfold cover Q₆ defined by the first coordinate modulo six the action is trivial.

In particular no nontrivial rank-one system on L₀Q trivial on constants exists. Also the ordinary Hurewicz map in degree two is zero because it factors through these coinvariants. On the other hand the theorem applies to X and to every W with i₂ nonzero.

For the stronger dichotomy, intersect the stabilizer in §4 with the subgroup defining Q₆. Write Q′ for this further finite cover. Its π₁ acts trivially on π₂. The lift f′ to the corresponding torus cover is still of degree one, by multiplying degrees in the covering square. It is the classifying map of the universal cover. Hence pullback in H³ from the group to Q′ is injective by Poincaré duality.

The low-degree sequence [AFO, Proposition 6] gives the surjection

    H²(Q′,ℂ) → H²(Q̃,ℂ)ᴴ = Hom(π₂(Q),ℂ),

where H here denotes the further subgroup and acts trivially on the indicated vector space. The cotangent disk bundle retracts to the base, and the sphere projection induces an isomorphism on π₂. Thus (1) gives classes on W̃ detecting every nonzero element of π₂(Y) = ℤ². Indeed for any nonzero vector there is a complex linear functional on its complexification nonzero on that vector. A sphere killed in W would be nullhomotopic in W̃ after lifting, a contradiction. This proves injectivity whenever i₂ is nonzero. The proof does not assume this further finite cover extends to W.

## 6. Separation from untwisted semidilations

**Cup product obstruction.** Let M be a closed oriented spin n-manifold and K a field. If some n classes in H¹(M,K) have nonzero product, D⁎M has no k-semidilation over K for any finite k with ordinary coefficients.

Here are details including the action of degree-one classes, since excluding just a dilation would be insufficient. Use the contractible component, which is closed under the differential and contains every contribution to the constant term. Use the cohomological grading of [Z2] with u of degree two, and truncate at any finite N using the powers 1, u⁻¹, …, u^(−N). Write E_N for the truncated full complex after the direct limit in slope and C_N for its Morse subcomplex. We use [Z2, §§2.1–2.2 and 3.3, Propositions 3.20 and 3.22]. In this model the constant subcomplex is a direct sum of copies of ordinary Morse cochains with their displayed shifts. Its differential has no higher operations. One fixes the truncation before taking the slope limit. The auxiliary parameter complex can be taken through level 2N or higher, keeping only the powers through u^(−N).

By the truncated comparison in [Z2, proof of Proposition 3.22], the continuation from a small Morse perturbation is an isomorphism on ordinary cohomology and respects the splitting. Filtering by the finitely many u-powers therefore gives the comparison also for this truncation.

We need that the kernel of H(C_N) → H(E_N) is stable under multiplication by classes in H¹(M,K) applied separately to each Morse summand. We prove this without a product on equivariant symplectic cohomology.

For a class a, use the two-dimensional coefficient system with transport along a loop g of the base manifold given by

    (b,c) ↦ (b + a(g)c, c).

Pull it back to the disk bundle and completion. This is an extension of the trivial line by itself, with subline the first coordinate. Decorate the parametrized Floer counts of [Z2, (3.3)–(3.6) and Proposition 3.20] by this transport. More explicitly, fix a reference point on each parametrized orbit. Follow the trajectory in the direction from input to output at a fixed circle coordinate and join its limiting points to the reference points along the asymptotic orbits. At a constant end include the Morse trajectory. Arbitrary arcs on the asymptotic orbits have the same transport between given endpoints since the orbits are contractible. Varying the circle coordinate sweeps out a strip with the corresponding end arcs, so the transport is independent of this choice and of the representative modulo simultaneous rotation.

On a broken trajectory the intermediate arcs cancel up to full turns of a contractible orbit. Thus the weights are locally constant on the compactified families and compose on their boundary strata. The signed identities proving the truncated differential and continuation maps now hold with these coefficients. This construction uses only the contractible sector, and adds no new moduli problem.

The splitting persists. In the model with the Hamiltonian zero on the compact part, the constant-to-constant counts are Morse trajectories for the ordinary differential and the higher constant operations are empty. Equivalently in the small-Morse model the free parameter symmetry excluding rigid higher constant counts is unchanged.

The continuation inclusions of [Z2, Proposition 3.20] on old generators have identity transport. Reduction to the subline and projection to the quotient therefore give a commutative diagram of short exact sequences of complexes, one for C_N and one for E_N, each of the form

    0 → ordinary complex → complex with the extension → ordinary complex → 0.

Exactness survives the slope limit over a field. By naturality, the connecting maps preserve the indicated kernel. On the Morse summands the connecting map is cup product by a up to the choice of sign for transport. Indeed lift a cocycle c to (0,c) in local frames. In the singular cochain formula with values at the first vertex, only the first face requires transport along the initial edge. The first coordinate of the coboundary is, up to sign, a on that edge times c on the opposite face. This computes the asserted product under the Morse identification with local coefficients, which is natural for the subline and quotient by the Morse cell construction. The u-shifts are all even.

Suppose there were a semidilation. The truncated characterization [Z2, Definitions 2.4 and 3.4, Proposition 3.5 and the tautological sequence] gives, for some finite N, a class in that kernel whose degree-zero, u⁰ coefficient is 1. Take its homogeneous part of total degree zero. It has the form

    1 + a₂ u⁻¹ + a₄ u⁻² + … + a(2N) u^(−N),

where each coefficient of u^(−j) lies in degree 2j of H⁎(M,K).

Indeed the connecting image is in the kernel by exactness. One can also choose a finite polynomial cycle representing the positive class and lift it to the full complex, increasing N if needed. Apply the n connecting maps from the degree-one factors successively. Every j > 0 term vanishes by dimension. The nonzero top cup product at u⁰ would belong to the kernel.

This is impossible. For N = 0 the map on the top class is injective, and Hᵈ(E₀) vanishes for d > n.

Under the ordinary cotangent isomorphism these assertions say that a point maps nontrivially by inclusion of constants into H₀(L₀M,K), and negative homology vanishes. Evaluation splits that inclusion.

For the constant map identification use the action filtration of [R, Remark 14.1] with the corrected oriented chain isomorphism [AS, §§2–3, Theorem 3.1]. Ritter works there in characteristic two. For spin M the correction sign is always +1 with the indicated trivializations. The filtration argument uses the action inequality and the small sublevel inclusion, which are unchanged by orientation signs. Thus the small sublevel identifies the Morse term by Poincaré duality, over K as well. See also [Ab, Corollary 6.1.2].

For finite N the subcomplex with power u⁰ in E_N is E₀. For N ≥ 1 multiplication by u identifies the quotient with E_(N−1) shifted down by two in degree. Filtering by powers shows Hᵈ(E_j) = 0 for d > n for all j. This quotient has zero cohomology in degree n − 1, since this is degree n + 1 in E_(N−1) before shifting. The long exact sequence gives injectivity in degree n from E₀ to E_N. This proves the contradiction.

In §5, pull back the n coordinate classes of the torus. Their product pairs to 1 by degree. In each connected finite cover use a fresh integral basis in degree one on the corresponding torus cover. The lifted map has degree one, so the new product also pairs to 1 after choosing the orientation of the basis. This avoids multiplying the product by the covering degree in positive characteristic. Hence the obstruction applies over every field. In particular [Z2, Corollary C] excludes ordinary semidilations on every topologically simple filling of the example boundary, over the fields of that result.

## 7. Scope

[Z1, Question 5.14] asks for filling independence. [Z2, Corollary C and Theorem 3.27] settle the case of an ordinary semidilation. [Z2, Remark 3.28] discusses the converse. Section 6 together with §5 separates the geometric property from that ordinary certificate.

[AFO, Theorems 2–4 and Corollary 2] supply twisted vanishing and bounded planes in their setting. [Z1, Theorem D] uses extendible twists for cotangent fillings with additional cohomological hypotheses. Here the twist on the cover of W need have no deck invariance, even under the stabilizer on the boundary. The finite cover is used on X alone. In a different problem, [Neighbor, Theorem C1] uses a transgressed system on the original filling and extension in degree two over Weinstein fillings to study Lagrangian sphere bounds. The example in §5 has no such nontrivial boundary character.

An extension as a group character need not be invariant. For instance on (ℤ/3)² let a generator act by (x,y) ↦ (x + y,y). It fixes the first axis, yet an invariant character must kill that axis, the image of the generator minus the identity.

The results [Sh, Theorems 1.10–1.11] start with ordinary vanishing, which fails in §5.

[MZ, published Theorem 5.13] gives the geometric conclusion for all exact fillings when planarity is one. We neither assume nor calculate planarity. In particular we do not infer a value of planarity from failure of an untwisted semidilation, or apply the comparison in [MZ, Theorem 4.6] outside its stated hypotheses. Nothing here turns arbitrary proper curves in the initial filling into a cycle. The case i₂ = 0, other boundaries without the transfer data, and the full implication in PC-9469 remain unresolved by this argument.

Bibliographic keys and links are in [README.md](README.md).
