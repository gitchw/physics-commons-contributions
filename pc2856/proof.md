# Infinite elementary spectral invariants for Reeb flows with an invariant Lagrangian subbundle

## 1. Statement and scope

The answer to [PC-2856](https://openrsi.foundation/openrsi-physics/commons/p/PC-002856/) is **no**. Here is a criterion and a family in every requested dimension. Use the pointwise, unperturbed curve definition in the question, including all genera allowed there. An infimum over the empty set is +∞.

**Theorem.** Let λ be a smooth nondegenerate contact form on a closed manifold Y of dimension 2n − 1, with n ≥ 3. Suppose the linearized Reeb flow on ξ = ker λ preserves a continuous Lagrangian subbundle L for dλ. No orientability of L, filling, or restriction on contractible orbits is required. For a comeager set of globally cylindrical adapted J, the projection to Y of the union of the images of *all* the eligible connected curves, of arbitrary finite genus and action, has measure zero for any smooth volume density. Consequently

~~~
s_k^(R,≤g)(Y,λ) = +∞     for every R > 0, integer g ≥ 0 and k ≥ 1,
s̄_k(Y,λ) = +∞            for every k ≥ 1.
~~~

If n = 3 or if no periodic Reeb orbit (including any iterate) is contractible, only simple trivial cylinders occur for those J. In these cases the inner infimum at any finite tuple is exactly

- +∞ if some point projects to a nonperiodic point of Y,
- otherwise the sum of the minimal periods of the **distinct** underlying periodic trajectories met by the projections.

In particular, the theorem applies to every Anosov Reeb flow in these dimensions. Take for example the canonical contact form on the unit cotangent bundle of a closed real hyperbolic n-manifold. Already n = 3 gives a five-dimensional counterexample. Section 6 checks these assertions directly.

**Previous results.** H, Remark 2.4, asks about higher-dimensional finiteness. I, §7.1, gives the per-component genus cutoff and order of limits. Its linear growth lower bound alone leaves finiteness undecided. EGH, Proposition 1.7.3 and Corollary 1.7.4, give the negative-curvature index observation for the cotangent filling. B, Remark 3.15, explicitly uses it to obtain an infinite first elementary *domain* capacity for cotangent disks (there the base is stated to have dimension at least six). MP, Proposition 3.1, computes index parity from orientability of the invariant Lagrangian along an orbit. We use the full signed integer cancellation over a punctured surface below. This handles both signs of ends, including nonorientable data, and produces a single cylindrical J and a missed point for the contact invariant. The genericity theorem for cylindrical J is due to earlier work, as presented in W. No implication from a capacity of the filling to the invariant of its boundary is needed.

## 2. The cylindrical class and action

Write s for the real coordinate, X for the Reeb vector field, and φₜ for its time-t flow. Invariance of L means that dφₜ carries each L_y onto L at φₜ(y). Choose J translation invariant everywhere, with J∂ₛ = X, JX = −∂ₛ and J on ξ compatible with dλ. This is precisely the class in W, §1.3 (the contact case of Lecture 8). Indeed

~~~
d(eˢλ) = eˢ(ds ∧ λ + dλ).
~~~

The two summands act on the respective J-invariant blocks span(∂ₛ,X) and ξ. On a vector a∂ₛ + bX + v with v in ξ the associated quadratic form is eˢ(a² + b² + dλ(v,Jv)), positive away from zero. Thus this whole cylindrical class lies in every J_R in the question, even with the Reeb condition imposed throughout the middle band.

Consider one eligible connected map u = (a,f). Somewhere injective means in particular nonconstant. A closed domain is impossible by exactness and positivity of d(eˢλ). Properness rules out removable punctures. We use the usual finite set of punctures on a compact surface. They have the prescribed Reeb asymptotics, also covered by W, Proposition 1.23 (closed contact target, nondegenerate orbits, adapted J, finite Hofer energy and no removable punctures).

Let E₊ and E₋ denote the **unsigned** sums of the respective periods, with coverings counted. In oriented conformal coordinates (r,t), j∂ᵣ = ∂ₜ, writing π for projection onto ξ along ∂ₛ and X,

~~~
u* dλ(∂ᵣ,∂ₜ) = dλ(πuᵣ,Jπuᵣ) ≥ 0,
∫ u* dλ = E₊ − E₋.
~~~

Here and below forms on Y are pulled back as necessary. The identity follows by cutting off the ends and applying Stokes, using the forward orbit parameter at both ends. The boundary orientation is forward at a positive end and backward at a negative end. A nonconstant curve must have a positive end. Indeed, without one the nonempty set of punctures would make the right side negative. Unless πdu vanishes identically, continuity and positivity make the action inequality **strict**. If πdu vanishes, an asymptotically cylindrical curve is a trivial cylinder or a cover of one (W, discussion following Proposition 8.2). Only the simple cylinder qualifies. Indeed the image lies in an integral leaf of span(∂ₛ,X). A nonzero period of the pulled back λ around an end forces the leaf's trajectory to be periodic. Properness and the open mapping theorem then give a finite holomorphic covering of that cylinder, possibly branched. Degree greater than one precludes a point with a unique regular preimage.

With the Hofer cutoff convention 0 ≤ ρ ≤ 1, ρ′ ≥ 0, Stokes gives

~~~
∫ u* d(ρ(s)λ) = ρ(+∞) E₊ − ρ(−∞) E₋ ≤ E₊.
~~~

The integrand is nonnegative and cutoffs with limits 0 and 1 give equality. Rescaling the cutoff convention as in W changes no finiteness statement. In particular a simple trivial cylinder of period T has finite Hofer energy, zero dλ-area and **positive cost T**. No bound on the full d(eˢλ)-area is assumed.

## 3. The signed index contribution of the ends

We prove the only index identity needed here. For a connected curve of genus h with p positive and q negative punctures the unmarked Fredholm index, before target translations are divided out, is

~~~
ind(u) = (n − 3)(2 − 2h − p − q) + 2 c₁^τ
         + Σ₊ μ^τ(γ) − Σ₋ μ^τ(γ).                              (1)
~~~

This is W, Theorem 7.1 and the formula immediately after it. The Chern number is for the pulled back tangent bundle relative to the end frames, with the ∂ₛ,X complex line canonically framed. The indices μ are Conley–Zehnder indices of the linearized flow on ξ in unitary coordinates, with time increasing on each orbit (W, Remark 3.32). A frame is chosen on the parameter circle of each puncture, including every traversal of an iterated orbit. The formula permits separate frames at different ends.

**Path fact.** Suppose a continuous symplectic path Ψ on [0,1] starts at the identity, ends without eigenvalue 1, and preserves the fixed real Lagrangian in standard complex coordinates throughout. Then μ(Ψ) = 0.

In real and imaginary blocks, the symplectic conditions give

~~~
Ψ(t) = [ A(t)    A(t) S(t) ]
       [   0     A(t)^(−T) ],      S(t) symmetric.
~~~

Scaling S to zero preserves the initial condition and all endpoint eigenvalues because the matrices are block triangular. For the resulting block diagonal path D, complex conjugation K satisfies KDK = D. Conjugation by K reverses μ. To see this from G, Propositions 8–9, the index Ψ ↦ −μ(KΨK) has the homotopy property and the same loop rule as μ. Indeed the winding of a symplectic loop changes sign after conjugation, by deforming the loop to a unitary one and taking complex determinants. For a short exponential exp(t J₀ H) in the signature axiom, with H real symmetric, nonsingular and of norm less than 2π, conjugation replaces H by −KHK. Its signature changes sign. The characterization in G now gives the asserted reversal, so μ(D) = −μ(D) = 0. This reasoning allows general return maps, including shears and eigenvalues on the unit circle other than 1.

**Cancellation.** Replace the punctures by circles to obtain a compact surface F with boundary. The map f extends continuously to F, by the asymptotic orbit maps on the boundary, with their actual phases. Write V for the pullback of ξ. Because F has nonempty boundary it retracts onto a graph, and V has a global unitary frame τ (the unitary group is connected). Thus c₁^τ = 0. The end frames can be used up to homotopy, so continuity suffices. They can equivalently be smoothed on the boundary in their homotopy classes.

Let Λ be the pullback of L. Although Λ need not be orientable, Λ ⊕ Λ is oriented since its transition determinants are squares. Take an orthonormal real frame of Λ ⊕ Λ over F, again using the graph and connectedness of the oriented orthogonal group. Since this is Lagrangian, the frame defines a unitary frame σ of V ⊕ V. Write σ = (τ ⊕ τ) U, so U is a unitary matrix-valued map on **all** of F. No invariance of J under the Reeb flow is required.

At one boundary circle let Ψ be the path of the linearized flow in τ, starting at the identity and rescaled to time [0,1]. Nondegeneracy includes this precise iterate. In σ, the doubled path is

~~~
Φ(t) = U(t)⁻¹ (Ψ(t) ⊕ Ψ(t)) U(0).
~~~

It preserves the standard real Lagrangian, by flow invariance of L. Its endpoint has no eigenvalue 1 since U(1) = U(0). The path fact, direct sum, constant conjugation and the based loop rule (G, Proposition 8) imply

~~~
0 = μ(Φ) = 2μ(Ψ) − 2 wind(det U).
~~~

Indeed the left factor relative to the constant conjugate is the based loop U(t)⁻¹U(0). All windings here use *forward* orbit time. Their sum with positive-end signs + and negative-end signs − is zero, since det U extends over F and the signed boundary is the oriented boundary of F. This proves

~~~
Σ₊ μ^τ(γ) − Σ₋ μ^τ(γ) = 0,
ind(u) = (n − 3)(2 − 2h − p − q).                             (2)
~~~

In particular there is no deduction that each individual orbit has index zero in an arbitrary frame. A loop changing a frame can change an index by twice its winding. The cancellation uses a common extension across the surface.

## 4. One cylindrical J and the set swept out by the curves

Fix a J from W, Corollaries 8.4 and 8.5. These results are for globally translation-invariant adapted structures on symplectizations, in arbitrary contact dimension. The hypotheses here are a closed Y, contact λ, nondegenerate asymptotic orbits and somewhere-injective asymptotically cylindrical curves. The contact restriction ensures dλ is nondegenerate on ξ. In Theorem 8.1 of W the perturbation set can be all of Y. For nontrivial curves an injective point with πdu nonzero is available by Proposition 8.2 and openness of the injective locus for these proper maps. Trivial cylinders are addressed separately by Proposition 8.3.

One choice works simultaneously. Indeed the unparametrized orbits with periods bounded above are finite, counting iterates. Flow boxes and compactness give a positive lower period bound. If there were infinitely many distinct orbits below a period bound, there would be a subsequence with initial points and periods converging to a periodic pair. In a transverse disk the return branch near the limiting period has isolated fixed point by nondegeneracy at that period. Nearby starting points can be shifted into this disk, a contradiction. Thus lists of asymptotics are countable. For each such list the possible relative integral homology classes form a countable set, by the homology sequence for Y and the finite union of orbit circles. Genus and the numbers of ends and marks are countable choices as well. Taking a countable intersection of the regular sets is legitimate in the Baire space of smooth adapted structures.

For such J every simple curve except a trivial cylinder has ind(u) ≥ 1. Indeed a target translation gives a nonzero tangent direction in the regular unmarked moduli space (W, Corollary 8.5). At a point where πdu is nonzero it has real rank two, so ∂ₛ cannot be tangent to the curve there. Thus the translation cannot be absorbed by reparametrization. By (2), since n ≥ 3, the only remaining possibility is

~~~
n ≥ 4,   h = 0,   p = 1,   q = 0.                            (3)
~~~

This is a plane. Its positive orbit is contractible in Y by the extension over the disk F. In particular (3) is absent if there are no contractible orbits, and for n = 3 the index is zero even for a plane.

**Why planes cannot cover Y.** Here are details that avoid any point-constrained regularity assumption. For a fixed asymptotic orbit in (3), parametrize the punctured sphere by the complex plane with puncture at infinity. Keep all parametrizations. There is no Teichmüller parameter for the once-punctured sphere, so regularity in W, Definition 7.14, is surjectivity for the fixed-domain operator. By W, Corollary 7.11, the dimension of its local solution manifold is

~~~
2n − (n − 1) + 2 c₁^τ + μ^τ(γ) = n + 1.
~~~

Equivalently one adds the four real dimensions of the affine reparametrizations to the unmarked index n − 3. This count includes the asymptotic shift and phase as in W, §7.2. The orbit is nondegenerate and the weights are sufficiently small and positive, as required there.

Evaluate f at **zero**. This is smooth on each such manifold by the Sobolev evaluation at a fixed interior point (take Sobolev order times exponent greater than two). Its image in Y has measure zero since n + 1 < 2n − 1. There are countably many charts sufficient for this argument. The ambient weighted map spaces are separable and metrizable (W, §7.2, p. 127), hence second countable, so the implicit-function neighborhoods admit a countable subcover on the simple locus. If different small weights are needed one may take a countable sequence tending to zero. Precomposition by z ↦ z + z₀ moves any desired finite domain point z₀ to the evaluation at zero, still with an allowed parametrization and the same orbit. Consequently these evaluations cover the projections of the entire plane images. The countable union over orbits still has measure zero.

The trivial cylinders project to countably many embedded circles, also a null set. We have proved the assertion about the union of all connected images. Its complement in Y is independent of the action threshold, genus cutoff, number of constraints and band length.

## 5. The variational expression

Choose y outside this projected union. For every R > 0 use the same J and x₁ = (0,y), adding any other k − 1 distinct points of the band if needed. No finite collection can contain x₁ in its image, since then some connected member would contain x₁. The inner infimum is +∞. This single allowed choice already forces the **supremum** to be +∞. It works for each integer g ≥ 0. Taking first the limit in g at fixed R and then the limit in R yields +∞. This uses neither compactness across genera nor interchange of extrema or limits.

In the cylinder-only cases each periodic trajectory has a simple cylinder of genus zero, proper and somewhere injective. For minimal period T the map in coordinates (r,t) on ℝ × (ℝ/ℤ) is (Tr,γ(Tt)) with γ in Reeb time. Each cylinder covers precisely the points above that trajectory. One such cylinder per trajectory suffices, and every admissible collection must pay at least once for each distinct trajectory. This proves the exact formula in §1. A periodic orbit through an arbitrarily close point cannot replace the required incidence.

## 6. Examples

**Anosov Reeb flows.** By definition the tangent bundle splits continuously and invariantly into the flow direction, a uniformly contracting bundle and a uniformly expanding bundle. The flow preserves λ by the Reeb equations and Cartan's formula, hence preserves dλ. Contraction in positive time shows λ vanishes on stable vectors and dλ vanishes on pairs of them, by boundedness on the compact manifold. Negative time does the same for unstable vectors. Both bundles are therefore isotropic in ξ. Their dimensions sum to 2n − 2, forcing both to be Lagrangian. At a period the return on ξ has all stable multipliers of modulus less than one and all unstable multipliers of modulus greater than one, by iterating the exponential estimates. This includes every iterate. Thus the theorem applies even if neither bundle is orientable.

**Closed hyperbolic examples.** For each n ≥ 3 choose a connected closed real hyperbolic n-manifold M of curvature −1 (BT, Theorem 1.1 and the double in its proof). Use the metric to identify the unit cotangent bundle Y with the unit tangent bundle. It is closed of dimension 2n − 1. The contact form is the restriction of the canonical one-form p dq. Here is a direct check including the return map.

In Levi-Civita horizontal and vertical coordinates at (x,v), tangent vectors are (a,b) with b perpendicular to v. In normal coordinates at x the forms are

~~~
λ(a,b) = ⟨v,a⟩,
dλ((a,b),(c,d)) = ⟨b,c⟩ − ⟨d,a⟩.
~~~

Thus ξ is two copies of v⊥ with nondegenerate pairing, and X = (v,0) is the Reeb field. Its flow is unit speed geodesic flow. The linearization on ξ evolves a normal Jacobi field and its covariant derivative. Indeed, differentiating a variation through geodesics gives D²Z/dt² + Riem(Z,γ′)γ′ = 0 with initial data (a,b). Since the curvature is −1 and the data are normal, the equation in parallel coordinates is Z″ = Z. Thus the two invariant graphs (a,−a) and (a,a) evolve by e^(−t) and e^t times parallel transport, respectively. They are Lagrangian also by the displayed pairing. Along a closed geodesic of period T > 0 the corresponding return blocks are e^(−T)P and e^T P, with **orthogonal** normal holonomy P, which need not be the identity. No positive power has eigenvalue 1.

Finally, no closed geodesic or iterate is contractible in M. A contractible one would lift to a closed unit speed geodesic in hyperbolic space, where every geodesic segment minimizes distance. Projection therefore rules out contractibility in Y too. This proves the cylinder-only formula for the examples. They have periodic orbits, so the conclusion poses no obstruction to the Weinstein conjecture.

## 7. Boundary checks and limits of the argument

- For a sphere with three ends in contact dimension three, (2) gives +1, compatible with a nontrivial translation family. The argument does not predict infinity there.
- At n = 3 the genus term disappears, but the extra translation direction in W still rules out index zero **nontrivial** simple curves. A trivial cylinder is fixed modulo reparametrization and is rightly retained.
- A unit eigenvalue invalidates the nondegenerate Fredholm argument. Without L the path argument fails. For instance a rotation by angle πt in one symplectic plane has nondegenerate endpoint and index 1 by G, Proposition 8. Even index parity alone gives no upper bound.
- All claims concern the stated nondegenerate forms. No continuity, monotonicity among conformal forms, or assertion about arbitrary degenerate approximations is needed to disprove universal finiteness. The proof uses no homology differential or cancellation of counts of curves.

The accompanying [checks](verify.py) exercise finite-dimensional consequences and failure cases only. In particular they cannot establish the generic regularity theorem or verify a statement over all curves.

## References

Section and proposition numbers refer to the indicated arXiv versions.

- **H** — Michael Hutchings, [Elementary spectral invariants and three-dimensional Reeb dynamics](https://arxiv.org/abs/2605.12958v1), Remarks 2.4, 3.12 and §5.1.
- **I** — Kei Irie, [Strong closing lemmas in Hamiltonian dynamics](https://arxiv.org/abs/2512.05523v1), §7.1.
- **EGH** — Yakov Eliashberg, Alexander Givental and Helmut Hofer, [Introduction to Symplectic Field Theory](https://arxiv.org/abs/math/0010059v1), Proposition 1.7.3 and Corollary 1.7.4.
- **B** — Gabriel Beiner, [The ECH and alternative ECH capacities of closed symplectic 4-manifolds](https://arxiv.org/abs/2608.19042v2), Remark 3.15.
- **MP** — Leonardo Macarini and Gabriel P. Paternain, [Equivariant symplectic homology of Anosov contact structures](https://arxiv.org/abs/1111.5579v2), Proposition 3.1.
- **W** — Chris Wendl, [Lectures on Symplectic Field Theory](https://arxiv.org/abs/1612.01009v2), Proposition 1.23, Remark 3.32, Theorem 7.1, §§7.2–7.4 including Corollary 7.11 and Definition 7.14, and Lecture 8, especially Corollaries 8.4–8.5.
- **G** — Jean Gutt, [Generalized Conley-Zehnder index](https://arxiv.org/abs/1307.7239v1), Propositions 8–9 and 21 (crossing test).
- **BT** — Mikhail Belolipetsky and Scott A. Thomson, [Systoles of Hyperbolic Manifolds](https://arxiv.org/abs/1008.2646v4), Theorem 1.1.
