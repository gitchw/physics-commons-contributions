# Which end parameters survive polynomial comparison?

## 1. Claim and dependence on previous work

Consider smooth connected oriented complete noncompact nonflat Ricci-flat Riemannian four-manifolds with curvature norm O(r⁻²), for distance r to a point. The **existence** of a list covering them is due to Li and Zhang [LZ, v3, §1.1, Theorems 1.1 and 1.2, Table 1, §5]. We use their preprint as a theorem, without an independent verification of its collapse analysis. Smoothness on compact sets makes their bound with 1+r equivalent to this one. We use the pointwise version directly. Neither a lower bound for volume growth nor any symmetry, holonomy, complex structure or assumption on the fundamental group is required. Their end chart, inverted if necessary, already gives the estimates for all k in PC-13011. Splitting, or the one-end statement in the question, identifies this with the whole tail. A line would entail a flat product in dimension four.

Here is a refinement of that classification. The difficulty is that the list has redundancies at exactly the precision stipulated in the question. For example, a shear can change a flat lattice on every slice and have a contribution that decays as a power in the four-metric. A change in a logarithmic term can be invisible on the cone and still be too large.

Use model radial arclength t, allowing a bounded constant shift. For two ends with metrics g and h write **P** for the existence of a diffeomorphism F between neighborhoods of infinity, taking infinity to infinity in both directions, such that for one ε > 0,
```
|∇g^k (F* h − g)|g = O(t^(−ε−k))   for every integer k ≥ 0.       (1)
```
Here F* denotes pullback and ∇g^k means the k-fold covariant derivative with the connection of g. Write **P0** for just the k = 0 condition, still with positive ε. The witnesses in these definitions may differ. Throughout, a model quotient means a free isometric quotient of a tail, with compact cross sections, as in [LZ]. Use orientable quotients. We allow either sign for the comparing diffeomorphism, as in the question.

**Theorem A (identification of end parameters).** On the entire model list below, P0 and P define the same equivalence classes. The following test is necessary and sufficient.

1. Different rows of the table below are inequivalent, with the presentations in each row consolidated as specified. In the Euclidean, screw and circle bundle rows use the isometry data of §3.
2. In the other two rows take the cross-section fundamental groups with their actions. Test for an isomorphism of the full groups. Restrict it to compatible finite index translation lattices as specified in §4. On the abelian vector space, or the horizontal quotient in the Heisenberg case, match the **increasing filtration by length growth and the Euclidean forms on its successive quotients**. In the Heisenberg case also match the central length to relative power accuracy. Section 5 gives finite scalar and linear tests for these conditions for a given isomorphism, including the two radial constants in the logarithmic case.
3. For classification up to homothety first allow one positive constant scale on the target. Equivalently, for h = dt² + G(t), apply the test with G replaced by c²G(t/c), c > 0. In particular the classification requires no choice of preferred coordinates on the actual instanton.

The test is an orbit description. It does not require, or promise, a terminating search over the isomorphisms of infinite groups. Its necessity permits arbitrary changes of chart, even ones mixing radius and fiber. Its sufficiency constructs a chart with all derivative estimates on the original end.

**Theorem B (realizations).** For each unordered nonflat Kasner triple there are continuum many pairwise inequivalent ends, even up to homothety, on smooth complete four-dimensional examples satisfying the problem. For a fixed triple these examples are locally isometric to one another, have quadratic volume growth and the same ray cone. Section 7 gives the explicit comparison of generic twist parameters. The construction uses the classical periodic Weyl solution. We claim the distinction of the resulting ends under (1), without a claim of priority for the local solutions, the method of taking screw quotients, or the exponents alone.

**Theorem C (a different quotient).** For every nonflat triple a complete example has full restricted holonomy and no nonzero global Killing field. For distinct exponents both Weyl blocks have simple spectrum on a tail. These are finite quotients with local angular symmetry. See §7.5.

### Models and normalization

| Row | Universal cross section | Metric or parameter data | Ball volume order |
| --- | --- | --- | --- |
| Euclidean | S³ | Euclidean polar metric, finite spherical group | R⁴ |
| Screw | S² × R | flat product on the cover, including rational, zero and irrational screws | R³ |
| Circle bundle | S³ | nonzero Euler number ALF, Hopf lift | R³ |
| Abelian | R³ | cylinder, Kasner including flat, flat ALG | R for cylinder, R² otherwise |
| Heisenberg | Heisenberg group | sinh, power (ALH*) and log Bianchi II, including ALG* | R^(4/3) for ALH*, R² otherwise |

All rows include further finite isometric quotients. The first three are described below on universal covers. The last two have compact translation covers of their slices, as in [LZ, §5]. For the volume orders integrate the slice volume in t, using the formulas below. A basepoint ball lies between radial truncations at R plus or minus a bounded constant, up to a compact set, by using the compact inner slice and the unit radial speed. This also gives the leading coefficients when used below. In particular, subquartic growth removes exactly the Euclidean row from the covering list. A cone of dimension two can have cubic growth.

In the abelian row write the invariant slice form as
```
G(t) = Σ t^(2pᵢ) ℓᵢ²                                            (2)
```
for a constant coframe on the translation space. Either all pᵢ vanish (cylinder), or Σpᵢ = Σpᵢ² = 1. A flat triple has weights 0,0,1. A rational growing covector direction in this case gives the flat ALG presentation, including its constant connection shifts [LZ, (5.3)]. Irrational directions are allowed. The Heisenberg data are given in §5, including the change of variables from (5.5).

For reference, [LZ, Table 1] gives the following stronger bounds for t^k times the norm in (1) in the original comparison chart. Here p is the largest Kasner power on the cover or in the rescaled limit, and c > 0. The cylinder gives O(exp(−ct)), the nonflat Kasner and sinh cases O(exp(−c t^(1−p))), and ALH* gives O(exp(−c t^(2/3))). Flat Kasner and logarithmic Bianchi II with ray cone give O(t^(−A)) for every A > 0. For the ALG and ALG* presentations the power can be any γ strictly between zero and 2π divided by the circumference of the circular link on the chosen cover. Both cubic rows give O(t⁻¹) and the Euclidean row O(t⁻⁴). Changing to an equivalent model by our test need only retain **some** positive power.

Two different rows cannot be confused. The volume exponent separates the finite-group possibilities, the screw group is virtually infinite cyclic, and the last two groups are virtually free abelian of rank three and virtually Heisenberg respectively. A finite index subgroup of a Heisenberg lattice contains powers of two elements with nonzero commutator, hence is nonabelian. Any comparison induces an isomorphism on fundamental groups at infinity because the tails are products with compact slices.

## 2. What an arbitrary comparison implies on slices

Use t on the source and s on the target. Write g = dt² + G(t), h = ds² + H(s). The finite quotient actions can be taken independent of radius. Indeed on each truncated model in the list the distance to its missing inner boundary in the metric completion is radial arclength minus a constant. A self-isometry preserves it and then preserves its gradient. This applies on a tail on which the quotient is defined. The slice forms satisfy
```
|∂t G|G ≤ C/t                                                       (3)
```
and likewise for H. This follows directly for (2), from the formulas in §3, and from the estimates in §5 for the Heisenberg row.

Suppose P0 holds. Reduce the exponent to some 0 < η < min(ε,1). Radial segments starting on a fixed compact slice give s ≤ t + O(t^(1−η)) uniformly. The inverse initially has bounded distortion far out, so t ≤ C s there by the reverse argument. Now the inverse metric error is O(s^(−η)) by comparability and inversion of positive forms. Applying the radial segment argument to the inverse gives
```
s(F(t,x)) = t + O(t^(1−η)).
```
The projection of F on a fixed slice to the target cross section, denoted f_t, has Lipschitz constant at most 1 + O(t^(−η)) between G(t) and H(t). In fact projection drops the radial derivative and (3) compares H(s) and H(t) by integrating the logarithmic derivative on each fixed vector. The inverse comparison gives maps in the opposite direction with the same bound.

The slice maps induce inverse homotopy equivalences. To see this, choose nested product tails on which successive maps are defined, and deform the intermediate radial coordinate to a sufficiently large constant within the intermediate tail. The projected composition is homotopic to the identity. The maps at different sufficiently large radii are homotopic. This argument also works after lifting to corresponding covers. Fix lifts of F and its inverse that are inverse on sufficiently far out sets in the universal covers. This fixes an isomorphism of deck groups, independent of t. In particular on corresponding compact oriented covers the slice maps have absolute degree one. The volume inequality for a degree-one-in-absolute-value map, applied both ways in dimension three, gives
```
Vol(H(t)) / Vol(G(t)) = 1 + O(t^(−η)).                            (4)
```
These conclusions require no derivative estimate on the metric error.

P0 is symmetric and transitive by the radial comparison and the ordinary pullback inequalities. The same holds for (1). Indeed the difference of the two Levi-Civita connections is the inverse pulled-back metric contracted with first derivatives of the error (with the usual permutations and factor 1/2). Its j-th derivative is O(t^(−1−ε−j)) by differentiating the inverse. Expanding successive covariant derivatives thus preserves the indicated decay orders when changing connections. This also proves the assertions about composing charts with the actual instanton. In particular two admissible models of one instanton must pass our test, and every model passing the test is admissible for that instanton.

## 3. Spherical and screw data

We use the elementary fact that an onto 1-Lipschitz map of a compact metric space to itself is an isometry. Indeed its iterates have a uniformly Cauchy subsequence by compactness and equicontinuity. Surjectivity makes the positive difference iterates uniformly close to the identity. Distances cannot have decreased strictly in the first iterate. We will identify two round spheres of the same radius when using this fact.

**Euclidean.** Require orthogonal conjugacy of the actions on the unit three-sphere. On the universal covers the projected slice maps at radius t are equi-Lipschitz on unit spheres with constants at most 1 + o(1). They are onto by degree and equivariant for the fixed group isomorphism. Any uniform subsequential limit is onto, hence a round isometry giving the conjugacy. It extends radially, proving sufficiency.

**Screw.** Write the universal metric as
```
dt² + t² g(S²) + dy².
```
Require conjugacy of the full deck actions by a product of a round isometry and a line isometry. Indeed each deck map acts by (Aγ u, σγ y + bγ) for u on S², since it preserves every slice metric and hence both summands separately. This includes the generator rotating by 2πβ and translating by a length ℓ in [LZ, (5.7)]. The group projects faithfully to the line isometry group. An element in the kernel would be an orientation-preserving rotation of the sphere, with a fixed point, since the full quotient is oriented. The image is discrete by properness and compactness of the sphere, and cocompact. It consists of a translation lattice, possibly extended by a reflection. Its translation subgroup is characteristic, being the identity together with all elements of infinite order.

On S² × {0} compose the lifted slice maps with sphere projection. The result has absolute degree one since inclusion at zero and projection are homotopy equivalences. The Lipschitz bound on the unit sphere is 1 + o(1). At any fixed y the spherical component differs from its value at zero by at most (1 + o(1)) |y|/t in spherical distance. Thus a limiting sphere isometry intertwines every Aγ with the corresponding target action, even when Aγ has infinite order. The slice volume is 4πt² times the primitive translation length divided by the index of the translations. By (4) this length agrees. A line isometry realizes the prescribed group isomorphism on the line actions by matching the direction of the chosen translation and, if present, the center of one corresponding reflection. This proves necessity. The product conjugacy is an isometry of the ends.

**Circle bundle.** On the universal cover of a nonzero Euler number model put
```
g = V(dr² + r² π* g(S²)) + a² V^(−1) θ²,
V = 1 + a/(2r),                    a > 0.                          (5)
```
Here π is the unit Hopf bundle, θ has period 2π and curvature one half of the oriented unit sphere area form, with consistent sign conventions. This is [LZ, §5.3.1] with a = |n| U∞. The degree-|n| fiber cover pulls the connection back to nθ up to gauge, since the curvatures agree and a closed one-form on S² is exact. Radial arclength t satisfies t/r → 1. Require equality of a and conjugacy of the finite groups by a lift of a round isometry preserving θ up to sign.

To prove this criterion first observe that the deck actions preserve the two terms of the slice forms separately, as their coefficient ratio varies. They cover round isometries Bγ and take θ to σγ θ, where σγ = det Bγ by curvature. Every round isometry B has such a lift. In the unit sphere in complex dimension two, unitary transformations induce the rotations of the Hopf base and complex conjugation induces a reflection. For example the base can be represented by the traceless Hermitian matrices 2zz* − I for unit z, with rotations induced by conjugation by SU(2). Two such lifts over the same base map differ by a constant fiber rotation, since the derivative of their gauge difference vanishes. The universal slice volume divided by t² tends to 8π²a. The lifted version of (4) therefore fixes a.

Divide the lifted slice metrics by t². The sphere projections π f_t on the universal slice S³ are equicontinuous in a fixed smooth metric by §2 and (5). They vary by O(1/t) along a Hopf fiber. A uniform subsequential limit factors through a map B of S², onto by surjectivity of f_t. Testing along horizontal lifts of shortest spherical arcs shows that B is 1-Lipschitz. It is a round isometry and intertwines the base actions. In particular the paired signs σγ agree.

It remains to match the actions on the total spaces. For large t in the subsequence, move f_t(x) by horizontal transport along the unique short geodesic from π f_t(x) to Bπ(x). This gives a continuous map f over B equivariant for the full groups, because the target deck maps preserve the horizontal distribution. Fix a standard lift L of B. Write f(x) = exp(iφ(x)) L(x), using fiber rotations. The phase admits a continuous real lift since S³ is simply connected. For the prescribed isomorphism γ ↦ γ′, write γ′ L = exp(i dγ) L γ with dγ constant, by the lift observation. Hence
```
φ(γx) = σγ φ(x) + dγ    modulo 2π.
```
The integer discrepancy is constant for each γ by connectedness. Averaging the real identities over S³ against an invariant probability measure gives the same congruences for a single constant phase. Rotating L by that phase gives the required conjugating isometry. Conversely it descends in (5), finishing the proof.

These arguments allow arbitrary further free finite quotients. Knowing just the unadorned cone in the screw case, or discarding vertical phases in the Hopf case, would miss parts of the test.

## 4. The lattice test on the two remaining rows

Let N be the translation group, either the additive three-space or the simply connected three-dimensional Heisenberg group. On a translation cover of a cross section the metric is left invariant on Γ₀ ∖ N, where Γ₀ is a lattice acting by left translations. The full deck group Δ on N contains such a lattice with finite index. The notation ∖ here denotes left quotient.

Each element of Δ is affine, a left translation followed by an automorphism. In the abelian case this follows from flatness on a fixed slice. In the Heisenberg case, at any fixed t the central line is the positive Ricci eigenspace of the **slice**. In an orthonormal left-invariant frame with only bracket [e₁,e₂] = b e₃, the Koszul formula gives sectional curvatures −3b²/4, b²/4, b²/4 on the 12, 13, 23 planes and diagonal Ricci. Thus a slice isometry preserves the vertical line and the horizontal distribution. It induces a Euclidean isometry on the plane quotient by the center, and takes the unit vertical covector to itself up to sign. Its pullback of the invariant coframe is a constant linear combination of that coframe. After a left translation to fix the identity this is a group automorphism, as seen by following flows of left-invariant fields. The homomorphism from Δ to its automorphism parts has finite image, being trivial on the original finite index lattice.

### Compatible lattices

For a candidate isomorphism ψ from Δ to Δ′, take a normal finite index subgroup Γ of Δ consisting of translations whose images are translations. This exists by intersection with the inverse image of the other translation subgroup and taking the normal core (intersection of its finitely many conjugates). Put Γ′ = ψΓ. Use these two matched compact covers. In the abelian case write V = N. In the Heisenberg case write V = N/Z(N), a real plane. The projected lattice spans V. Normalize its area to one and a generator of the central lattice to have coordinate period one. The projection is a rank two lattice and the central subgroup is infinite cyclic, also directly from the finite covers of the circle bundles of [LZ, §5]. The two chosen horizontal generators and one central generator present Γ with the commutator of the first two equal to a nonzero integral power of the third. This follows by projection to the plane and collecting the central powers. The absolute power is invariant under ψ.

The lattice isomorphism extends to a Lie group isomorphism A on the universal slices. For the Heisenberg case take logarithms of these three generators as a real basis and map them to the corresponding logarithms. The commutator relation preserves the bracket since the group has step two. The multiplication in exponential coordinates is X + Y + [X,Y]/2, which proves the extension claim. Write T for the induced linear map on V in either case. For the translation cover let H(t) be the Euclidean form on V making the projection a Riemannian submersion (the entire slice form in the abelian case), and in the Heisenberg case let z(t) be the length of the period-one center. Use primes to indicate the second model.

**Slice test.** The required conditions for ψ are, for some η > 0,
```
(1 − O(t^(−η))) H(t) ≤ T*H′(t) ≤ (1 + O(t^(−η))) H(t),
z′(t) / z(t) = 1 + O(t^(−η))                in the Heisenberg case. (6)
```
The first condition is a uniform inequality on all real vectors. We reduce (6) to constants in §5.

For necessity lift the maps of §2. If q and q′ denote the projections to V and V′, the difference q′ f_t − T q on N is Γ-periodic. For v in V choose the left-invariant horizontal lift X of v at time t. Its length is |v|H. The integral of X applied to that periodic difference is zero with respect to normalized invariant volume. Indeed its flow acts by right translation, preserving Haar volume here, as the displayed step-two multiplication law also shows. Thus the average of d(q′ f_t)(X) is Tv. The Lipschitz estimate in §2 and convexity of the target norm give
```
|Tv|H′ ≤ (1 + O(t^(−η))) |v|H.
```
The inverse gives the opposite inequality. For a Heisenberg cover the full slice volume equals the flat base area times z(t). Since T identifies the base lattices, (4) now gives the central condition. This avoids assuming that the comparison map preserves any fibration, even approximately.

### Descending the comparison and removing the connection term

We show explicitly why the group isomorphism in this test must be for the original ends. First A conjugates the translations in Γ. The discrepancies
```
cγ = ψ(γ) (A γ A⁻¹)⁻¹
```
centralize the left translations in Γ′ by normality. They are affine. An affine map centralizing that lattice is a right translation. Indeed after matching its value at the identity by a right translation, the remaining automorphism fixes each lattice generator and hence their logarithmic basis. Conjugation by A γ A⁻¹ acts on the group of right translations by its automorphism part. Call this action α. Then c is a cocycle,
```
c(γδ) = cγ α(γ)(cδ),
```
factoring with α through the finite group Δ/Γ. It has the form cγ = b α(γ)(b⁻¹) for one right translation b. To verify this first pass to the vector group modulo the center in the Heisenberg case, or use the whole vector group in the abelian case. The mean w of the projected cocycle satisfies cγ projected = w − α(γ)w by reindexing. Lift w to a right translation b₀. The cocycle b₀⁻¹ cγ α(γ)(b₀) now takes values in the center in the Heisenberg case, where the same averaging finishes the proof. Consequently D = b A intertwines the full actions and induces T.

In the Heisenberg case write the slice form as H(t) + z(t)² θ² with θ a fixed left-invariant form equal to one on the normalized central generator. The models in §5 have this property. Every deck map pulls θ back to ±θ by slice isometry. On the target let θ₁ be the transport by D of the source form with sign chosen to normalize it on the target center. It is left invariant because D is affine. Its difference from the target θ′ is horizontal and both forms transform by the same sign under each deck map, determined by the central generator.

For right translation by exp(X), the change of θ′ under pullback is the horizontal covector Y ↦ −θ′([X,Y]). This map from horizontal classes X modulo center to horizontal covectors is bijective since the bracket is nondegenerate there. Choose its value to be θ₁ − θ′. The corresponding class of X is fixed by every automorphism part of Δ′. Indeed applying an automorphism to both bracket entries multiplies the central coordinate by exactly the sign with which the difference transforms. Average a lift of X over the finite group of automorphism parts. The resulting right translation commutes with the full target action and corrects D to match the normalized central forms up to sign, leaving T unchanged.

This gives a fixed affine map on the original slices. The horizontal comparison and the matched central form now control orthogonal summands in the same splitting. With s = t it realizes the zeroth order comparison from (6). In particular there is no additional central shear obstruction, even for logarithmic lengths. This last adjustment matters because simply estimating a constant shear in an arbitrary chart can cost an inverse logarithm.

## 5. Reading (6) from constants

In this section we estimate relative errors by O(t^(−η)) for some η > 0. When derivative estimates are specified, we require the same bound after every fixed number of applications of Dₜ = t∂t, with constants allowed to depend on that number.

### Power lengths

For (2), use the indicated exponents and covectors. More generally suppose H is diagonal in a fixed coframe, with lengths t^p times positive constants up to relative errors O(t^(−η)) with derivatives. Include those constants in the covectors ℓᵢ. For each distinct weight p take
```
V≤p = intersection of ker ℓᵢ for pᵢ > p,
Qp  = Σ_{pᵢ=p} ℓᵢ² on V≤p / V<p.                                (7)
```
Here V<p is the preceding subspace, initially zero. Match all weights, the nested subspaces by T, and their displayed quotient forms. When a central length exists match its leading positive coefficient and exponent separately.

Indeed the weight of each nonzero v is the largest pᵢ with ℓᵢ(v) nonzero, recovered by the growth exponent of its length. The leading squared length divided by t^(2p) tends to Qp on V≤p. This proves necessity. In aligned bases T is block triangular, with isometries on diagonal blocks. A component from a higher weight to a lower weight is suppressed in orthonormal frames by t raised to the negative weight gap. This proves (6) and the derivative assertion for all the normalized matrix entries of the error. It also explains why the entire coframe modulo lattice isometries would in general overcount the ends. An equal-weight block retains its full form.

### Heisenberg normalizations

On the matched translation covers write the slice form using horizontal covectors σ₁, σ₂ of joint area one, central θ of period one, and dθ = m σ₁ ∧ σ₂ with |m| the commutator index above. In [LZ, (5.2)] the lengths multiplying σ₁, σ₂, θ and the arclength relation are
```
B exp(λu) √W,    C exp(μu) √W,    1/√W,
dt/du = BC exp((λ+μ)u) √W,         B,C > 0,    0 ≤ λ ≤ μ,
W = |m| sinh(2√(λμ) u)/(2√(λμ))   if λ > 0,
W = |m|u                            if λ = 0.                    (8)
```
Take u > 0 and t = 0 at u = 0 for the model. This normalization can be used anew on each finite translation cover. In detail if the projected lattice index is d and center index e, the new forms can be σᵢ/√d and θ/e. Replace m by md/e, u by u/(de), W by W/e², λ and μ by de times their values, and B and C by e√d times their values. Substitution gives (8) with exactly the old arclength. Under metric scaling by c² one may also simply multiply all three lengths by c and evaluate at t/c. In (8) this is u ↦ u/c², W ↦ W/c², (λ,μ) ↦ c²(λ,μ), (B,C) ↦ c²(B,C).

If λ > 0, put q = √(λμ), b = λ+μ+q and J = BC √(|m|/(4q))/b. Then t is J exp(bu) up to relative errors O(t^(−η)) with derivatives. This follows by integrating dt/du, whose relative error is O(exp(−4qu)) with every u derivative. An integration constant or a linear factor at b = 4q is absorbed by decreasing the positive rate. Since t/(dt/du) tends to 1/b with the same type of estimates, the assertion carries over to Dₜ. Read the leading lengths by replacing exp(u) with (t/J)^(1/b) and √W with √(|m|/(4q)) exp(qu). The two horizontal weights and the center weight are
```
(λ+q)/b,    (μ+q)/b,    −q/b.
```
If λ = μ = 0, use t = (2/3) BC √|m| u^(3/2) exactly. This gives horizontal weights 1/3,1/3 and central weight −1/3. Apply (7) in these power cases. Even the equal pair in the sinh case is distinguished from the ALH* pair.

### Logarithmic lengths

If λ = 0 < μ put
```
w = W = z(t)^(−2),   a = μ/|m|,   K = BC/|m|,
t = K ∫₀ʷ √v exp(av) dv,
H = w S² + w exp(2aw) L²,     S = B σ₁,    L = C σ₂.             (9)
```
Here S and L are covectors, with L the growing direction in the cotangent space. The ALG* presentation [LZ, (5.5)] is included. If x denotes its base radial coordinate, write w = W₀ + |n| log(x)/(L₀ ℓ), where L₀ is the angular circumference parameter. Take σ₁ = dX + p₁dΘ, σ₂ = dΘ, B = ℓ, C = L₀ exp(−aW₀), a = L₀ℓ/|n|, |m| = |n|. The central form includes the given horizontal shifts. Then √w dx is radial arclength, exactly as in (9), up to a choice of origin. No rationality assumption on the large covector is needed in (9).

**Test in this case.** Both sides must be logarithmic. Match a and K exactly, match L² by T, and match the restriction of S² to ker L by T. These conditions are necessary and sufficient.

In fact elementary integration at the upper endpoint gives
```
log t = a w + (1/2) log w + log(K/a) + O(1/w).
```
Thus w ∼ (log t)/a. The central length distinguishes the log case from any power case. The central ratio in (6) implies w′ − w = O(t^(−η) log t), where the prime denotes the second model. In particular this tends to zero. Subtracting the logarithm identities first determines a and then K. With the same radial origin, w is now identical. Dividing H by w exp(2aw) and taking the limit determines L². Restriction to its kernel gives the remaining form. Conversely the only remaining horizontal shear has size O(exp(−aw)) in orthonormal frames, which is O(√log(t)/t). Adjusting the central covector as in §4 gives (6). The derivative bounds follow because
```
Dₜ w = t / (K √w exp(aw)) = ∫₀ʷ (1 − y/w)^(1/2) exp(−ay) dy
```
is bounded, and its w derivative equals 1 − (a + 1/(2w)) Dₜ w. Induction gives bounded derivatives of every positive order of w under Dₜ and the same power saving for the shear after differentiation. A fixed radial shift changes the relative length estimates by O(1/t) with derivatives, as also follows by integrating the logarithmic length derivatives.

The need to match K illustrates the distinction between mere convergence and the tolerance of the question. With a fixed and different K the w difference tends to a nonzero constant, even though the central length ratio tends to one. Some tests can be redundant under area normalization. Including them makes the comparison independent of how the coframes are recorded.

## 6. All covariant derivatives

For (2) and (8) take a left-invariant frame on each slice divided by its lengths, together with ∂t. Length logarithms have bounded positive-order Dₜ derivatives by §5, proving (3). In this orthonormal frame the radial bracket coefficients are O(1/t) with all Dₜ derivatives. Up to antisymmetry the only possible nonzero spatial bracket coefficient has absolute value
```
|m| z / (horizontal length product).
```
It is O(1/t) with all Dₜ derivatives. In the sinh case its leading exponent is −1 − 2q/b, in the ALH* case it is −1, and in (9) the order is O(1/(tw)). Hence the Koszul formula gives the same bounds for the connection coefficients. The comparison of §4 has invariant error components with every Dₜ derivative O(t^(−η)) by §5. Spatial frame differentiation of these scalar components is zero, radial differentiation costs one power of t, and connection terms cost that same power. Induction gives (1) for each k, with one common positive exponent. The bounds descend because the constructed maps intertwine the full actions. The other rows had isometric witnesses. This proves Theorem A.

## 7. Distinct ends from complete periodic solutions

We give details of the realization so the regularity of a four-dimensional filling, the decay rates and the lattice marking are all explicit. The underlying construction is classical. Compare Korotkin and Nicolai [KN] for the static Lorentzian precursor, Khuri, Weinstein and Yamada [KWY, Example 2, (4.14), §§5.1–5.2] for the two equal rods and the ordinary periodic quotient, [KRWY, §4 and Remark 1] for the treatment of rod lengths, and [LS, §6.8] for the gravitational instanton description. Ozuch [O, Lemma 7.9, §7.2.3] also discusses untwisted angular identification and differentiated asymptotics. Our proof uses the Riemannian metric directly.

### 7.1 The metric

Fix 0 < a < 1, independent of the symbols in previous sections. In the half-plane ρ > 0 with axial coordinate z put an A interval of length a centered at each integer. The complementary intervals are called B. Define
```
f = −(1/2) Σ_{j in Z} [ ∫_{j−a/2}^{j+a/2} (ρ²+(z−s)²)^(−1/2) ds − bⱼ ],
b₀ = 0,      bⱼ = a/|j| for j ≠ 0.
```
The subtracted series converges locally with every derivative away from the rods by the O(|j|^(−2)) tail there. Reindexing a symmetric finite sum and passing to the limit shows period one. Reflection gives evenness in z. The potential satisfies fρρ + fρ/ρ + fzz = 0. Define k up to a constant by
```
kρ = ρ (fρ² − fz²),     kz = 2ρ fρ fz.                             (10)
```
The mixed derivatives agree by the equation for f. The half-plane is simply connected. Oddness of kz in z and periodicity of the derivatives imply that k is periodic. With two angles φ, ψ of period 2π take
```
g = exp(2(k−f)) (dρ² + dz²)
    + c₁² exp(2f) dφ² + c₂² ρ² exp(−2f) dψ².                     (11)
```
Here c₁,c₂ in (11) are positive angular constants, separate from the series subtractions.

For clarity, let h = k−f, U = f, V = log ρ − f, and take Euclidean derivatives on the half-plane. The two unit angular Ricci entries are −exp(−2h) times ΔU + ∇U·∇(U+V) and its V counterpart, hence zero. The base Ricci tensor in coordinate components is
```
−Δh I − Hess_(exp(2h) I)(log ρ) − dU² − dV².
```
These follow by the diagonal warped metric formula, or from the angular symbols Γ^φ_{iφ} = Uᵢ and Γ^i_{φφ} = −gφφ exp(−2h) Uᵢ and their ψ analogues. Mixed base-angular and off-diagonal angular terms vanish. The base off-diagonal entry is kz/ρ − 2 fρ fz, the diagonal difference is 2kρ/ρ − 2(fρ²−fz²), and the trace is −2Δk − 2|∇f|², using the equation for f. All vanish by (10) and its derivative.

### 7.2 Axes and corners

Collapse the φ circle on A and the ψ circle on B. On the interior of A, integration of the singular interval gives f = log ρ + h₁ with h₁ smooth in ρ²,z. On B, f itself is smooth in ρ²,z. Equation (10) gives k = log ρ + 2h₁ + k_A + O(ρ²) on A and k = k_B + O(ρ²) on B, with smooth remainders in ρ²,z and constants along the respective intervals. For example, after subtracting the first two terms on A the radial derivative is ρ times a smooth function of ρ²,z and the axial derivative vanishes on the axis. By periodicity one pair of constants suffices. Choose c₁ = exp(k_A), c₂ = exp(k_B). Then the radial and collapsing angular coefficients match on each open axis in polar coordinates, with smooth even errors divisible by ρ².

At an endpoint use Z equal to z minus the endpoint, with sign chosen so A lies on Z < 0. Put
```
x² = √(ρ²+Z²) + Z,    y² = √(ρ²+Z²) − Z,
ρ = xy,               Z = (x²−y²)/2.
```
Integrating up to the endpoint gives f = log x + h₂(ρ²,Z) with h₂ smooth. For log x alone the corresponding k is k₀ = log x − (1/2) log(x²+y²). The difference k − k₀ is smooth in x²,y² including the corner. Indeed the terms of (10) linear in the derivatives of h₂ give the one-form
```
2y (∂ρ h₂) dx − 2y (∂Z h₂) dy.
```
Writing U = ∂ρ h₂ and V = ∂Z h₂, the remaining terms are ρ(U² − V²) dρ + 2ρUV dZ. Since ∂ρ h₂ is ρ times a smooth function, the total is smooth in d(x²),d(y²) with smooth coefficients. Integration on a quadrant proves the assertion. The base metric is now exp(2(k−k₀−h₂))(dx²+dy²). The angular terms are c₁² exp(2h₂) x² dφ² and c₂² exp(−2h₂) y² dψ². The axis equalities extend to the corner by continuity. In each two-plane the difference of the two polar coefficients is divisible by the squared radius, so ordinary Cartesian coordinates give a smooth positive metric. The two primitive angular periods give ordinary four-space at the corner.

For any ξ = (ξ₁,ξ₂) in R² modulo Z² take the quotient by
```
(z,φ,ψ) ↦ (z+1, φ+2πξ₁, ψ+2πξ₂).                                  (12)
```
This is a smooth isometry also at the rods and corners, free and properly discontinuous by translation in z. Orientation descends. The region with bounded ρ has compact closure in the quotient. The quotient has just one product tail. It is connected, smooth, and noncompact.

### 7.3 Estimates on the actual metric

The mean over one period of fρ is a/ρ. To see this, differentiate the kernel and unfold the period in z for each source point in the fundamental interval, using
```
∫_R ρ (ρ²+s²)^(−3/2) ds = 2/ρ.
```
Every positive total derivative of order j of f is O(ρ^(−j)) at large ρ, by bounding the differentiated kernel by a constant times (ρ²+(z−s)²)^(-(j+1)/2) and integrating over the whole line. The zero-mean part of f and all its derivatives are O(ρ^(−N)) for every N. Indeed each has zero mean in z, so repeated use of the period-one mean-zero bound by the supremum of its z derivative proves this with arbitrarily many derivatives. Therefore
```
f = a log ρ + f₀ + rapid error,
k = a² log ρ + k₀′ + rapid error
```
with all coordinate derivatives, by (10) and integration from infinity for the second remainder. Write d = a(1−a), b = 1−d and t = exp(k₀′−f₀) ρ^b / b. Inserting the leading terms of (11) gives
```
dt² + D₀² t^(2p₀) dz² + D₁² t^(2p₁) d(φ/2π)² + D₂² t^(2p₂) d(ψ/2π)²,
(p₀,p₁,p₂) = (−d, a, 1−a) / b.                                     (13)
```
The Dᵢ are the positive constants read off from (11), independent of ξ. Each omitted coefficient in this frame is rapidly decreasing. Passing to ∂t and the normalized spatial frame costs only powers of ρ at every fixed order. Their connection has the bounds of §6. Thus (1) holds for every ε > 0 on these quotients. The radial length to infinity diverges, proving completeness. The sectional curvature of a radial plane and direction i for (13) is pᵢ(1−pᵢ)/t², and the spatial curvatures are −pᵢpⱼ/t². Comparison through order two gives nonflatness and O(t⁻²) curvature for the actual metric. Distance from a fixed point is comparable with t, slice volume grows as t, and the curvature energy is finite by integration of O(t⁻³) in t. The largest exponent is less than one, so the diameter of each slice is o(t) and the cone is a ray.

The displayed weights satisfy both Kasner equations. Conversely a nonflat triple has one negative and two positive entries (a zero would give the flat triple, and two negatives would force a weight above one). Setting a = p₁/(p₁+p₂) recovers (13) since the two Kasner equations give Σ_{i<j} pᵢpⱼ = 0. The endpoint choices a = 0 and a = 1 are excluded. Their formal triples are flat and one rod disappears.

### 7.4 Inequivalence under unrestricted end diffeomorphisms

Fix the triple, its ordering and the constants in (13). In period-one coordinates (z,X₁,X₂) on the quotient torus, the last two differentials in (13) are dXᵢ + ξᵢ dz. The unique negative-weight line in (7) is spanned by
```
vξ = (1, −ξ₁, −ξ₂).
```
Changing representatives for ξ makes the corresponding integral shear. An equivalence up to scale must match the two such lines by a matrix in GL(3,Z), since the exponent on a vector is independent of constant scale. Each orbit of lines is countable. Thus there are continuum many classes, even though all the quotients have the same local metric. This already uses P0 necessity, so no extra choice of lower derivative terms can identify them.

Here is the more explicit rule when 1,ξ₁,ξ₂ are linearly independent over the rationals. First, scale is fixed. The slice volume coefficient D₀D₁D₂ in (13) is multiplied by c² under the arclength-normalized homothety of Theorem A, so (4) forces c = 1. A comparing integral matrix must send vξ to ±vξ′ by the form on the negative-weight line. Independence now forces its first row to be (s,0,0), s = ±1. The remaining block is [n M], n integral and M in GL(2,Z), and one needs
```
ξ′ = s M ξ    modulo Z².
```
When p₁ < p₂ the matrix M must be upper triangular with diagonal entries ±1. For p₁ = p₂ it must preserve diag(D₁²,D₂²). Interchange indices if p₂ < p₁. These are exactly (7) on the plane represented by the last two coordinate vectors, after passing to the quotient by the negative line. Conversely choose n = Mξ − sξ′ and use the indicated matrix. The criterion is satisfied, proving sufficiency. For dependent twists (7) still applies without the simplified first-row rule. This proves Theorem B.

The classification in Theorem A concerns the metric error specified by PC-13011. It does not decide exact global isometry of fillings or whether every candidate quotient and every continuous parameter in [LZ] extends to a complete instanton. The examples in Theorem B establish occurrence for the indicated families. The list covering every actual end and its original rates remain credited to [LZ].

### 7.5 Realizing every nonflat triple without a global Killing field

**Theorem C.** For every triple in Theorem B there is also a complete oriented example with no nonzero global Killing field. Its end is a twofold quotient of a torus Kasner end and is inequivalent even under P0 to every torus end in Theorem B. Its restricted holonomy is SO(4). For distinct exponents it admits no compatible integrable orthogonal complex structure of either orientation on a tail.

Keep (11) but replace (12) by the generator
```
τ(z,φ,ψ) = (z+1, −φ, −ψ).
```
Both angular reflections extend over their polar coordinate planes and together preserve orientation. The translation makes the action free and proper. Its square is the period-two translation. Thus the double cover has all the estimates proved above, as does the quotient since τ preserves (13). Its end group is the semidirect product of Z² by Z acting by inversion, nonabelian in contrast to the group Z³ of (12). For example a horizontal generator and the period generator do not commute. This is an obstruction on the original end even though there is a common finite cover with the untwisted example.

Here is a check that **all** global Killing fields disappear, including any that might not have been visible in the ansatz. Lift one to the ordinary period-two cover. For the nonflat triple, the curvature invariant I = |Rm|² on this cover equals C t^(−4) for C > 0 up to a rapidly decreasing error with all derivatives, by §7.3. In particular ∂t I < 0 far out. Every sufficiently small positive regular value on this tail has a compact level component that is a graph ρ = ρ(z) with both angles free. Indeed choose a fixed large initial slice with I bounded below by a positive number and use strict radial monotonicity beyond it. The graphs foliate a neighborhood of infinity. The lifted field is tangent to each graph and its flow restricts to isometries there.

On such a three-torus the induced metric is
```
E(z) dz² + P(z) dφ² + Q(z) dψ²
```
with smooth positive periodic coefficients. The forms dφ, dψ and √(E/(PQ)) dz are closed and coclosed, the latter by the divergence formula. Each is fixed by the restricted flow. Indeed pullback along a flow leaves its cohomology class unchanged and the difference is an exact coclosed form on a compact connected manifold, hence zero by integration by parts. Evaluating these three invariant forms on the lifted field shows that it commutes with both angle rotations on each graph. For instance Cartan's formula makes the three evaluations constant on that graph. This holds throughout the foliated tail.

The field therefore preserves the squared lengths of the two angle generators. By (11) their product is c₁² c₂² ρ². It follows that the field kills ρ and f. The function fz cannot vanish throughout the tail. Otherwise the harmonic function fz would vanish on the whole connected half-plane by interior analyticity, contradicting the two different axis behaviors. On a connected open set where fz is nonzero the field has only angular components. There the mixed angular-base Killing equations make these components constant. Thus the lifted field is a constant linear combination of the two rotations globally. Indeed a Killing field vanishing on an open set vanishes everywhere by the Jacobi equation along geodesics. The double-cover involution negates both rotations, so only zero descends.

Finally, in the orthonormal frame of (13) the curvature operator on two-forms is diagonal, with the six entries given in §7.3, as follows directly from the connection of the power metric. None vanishes. The rapidly decreasing perturbation leaves this operator invertible sufficiently far out. The pointwise curvature endomorphisms then span the entire skew Lie algebra and lie in the restricted holonomy algebra by infinitesimal parallel transport around contractible rectangles. This proves the holonomy assertion. Complementary two-planes have the same curvature by the Kasner equations, so each Weyl block for (13) has eigenvalues pᵢ(1−pᵢ)/t². The difference for i and j is (pᵢ−pⱼ)pₖ/t² with the third spatial index k. For distinct powers the eigenvalues stay separated in both blocks on the perturbed end. The Riemannian Goldberg–Sachs implication for a Ricci-flat Hermitian four-metric in [LS, §3, immediately before Definition 3.1] excludes either orientation. We make no simple-spectrum inference at the repeated triple.

Theorem C concerns global Killing fields. The metric still has local angular symmetry, and its period-two cover has global rotations. It supplies a separate realization from the continuum assertion in Theorem B. At distinct triples the limiting Kasner metrics themselves have simple Weyl spectra in both orientations, as in [LS, §7.2, Question 6]. At the repeated triple we make no claim of a Type II filling. Earlier lists of Type II **ends** include skewed special Kasner models and further quotients [CS, Theorem 4.9 and following discussion].

## References and scope of use

- [PC] Physics Commons, [PC-13011](https://openrsi.foundation/openrsi-physics/commons/p/PC-013011/). Problem statement and review method.
- [LZ] Mingyang Li and Ruobing Zhang, [On the structure and asymptotic geometry of gravitational instantons](https://arxiv.org/abs/2612.10407v3), v3, 30 December 2026. General covering theorem as stated in §1.2, with notation and models of §5. Theorems A–C above are proved here. Only the application of A to **every** instanton needs the general existence theorem.
- [LS] Mingyang Li and Song Sun, [Geometry of gravitational instantons](https://arxiv.org/abs/2606.10443v1), §§1, 3, 5.2.4, 6.8, 7.2. The problem setting, the local Hermitian implication, lattice models and example context.
- [KN] D. Korotkin and H. Nicolai, [A Periodic Analog of the Schwarzschild Solution](https://arxiv.org/abs/gr-qc/9403029v1). Historical comparison with the periodic black hole and variable Kasner index, from the abstract.
- [KWY] Marcus Khuri, Gilbert Weinstein and Sumio Yamada, [5-Dimensional Space-Periodic Solutions of the Static Vacuum Einstein Equations](https://arxiv.org/abs/2009.01999v2). Example 2 and §§5.1–5.2.
- [KRWY] Marcus Khuri, Martin Reiris, Gilbert Weinstein and Sumio Yamada, [Gravitational Solitons and Complete Ricci Flat Riemannian Manifolds of Infinite Topological Type](https://arxiv.org/abs/2204.08048v2). Theorems 4–5 and §4, including Remark 1.
- [O] Tristan Ozuch, [Positive Einstein metrics on infinitely many four-manifolds](https://arxiv.org/abs/2610.08052v1). Comparison with periodic limits in Theorem 7.5, Lemma 7.9 and §7.2.3.

- [CS] Mingyang Li and Song Sun, [On conical asymptotically flat manifolds](https://arxiv.org/abs/2410.11168), Theorem 4.9. Earlier special Kasner model quotients in the Type II setting.

Credit for the periodic construction and for end existence is separated from the parameter and quotient results. In particular no classification of all possible smooth fillings of the Bianchi II data or all Kasner lattices is asserted.
