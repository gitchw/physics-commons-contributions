# Flexible fillings of subcritically Stein fillable contact manifolds

## Statement

Fix a closed connected cooriented contact manifold Y of dimension 2n−1, n ≥ 3. All boundary identifications preserve the contact coorientation. Write C(W) for the completion of an exact filling W, with primitive Λ<sub>W</sub> equal to λ on W and to eˢα on the attached positive cylinder, where α is the boundary form. Denote the inclusion via the boundary marking by j<sub>W</sub> from Y to C(W).

**Theorem.** Suppose Y admits a subcritical Stein filling. For any two flexible Weinstein fillings W₀ and W₁ of Y there are a diffeomorphism Φ from C(W₀) onto C(W₁) and a smooth real function H such that

> Φ<sup>∗</sup>Λ₁ − Λ₀ = dH.

In particular Φ is symplectic. It can be chosen to identify the two boundary-induced maps on the fundamental group up to change of basepoint and on integral homology in degrees at most n−1. There is no requirement on the fundamental group, its Whitehead group, or first Chern classes. Neither flexible filling needs to be presented by a subcritical handle decomposition.

**Additional conclusions for any exact filling W of this Y.**

1. For every local system L of abelian groups on W, both Hᵏ(W; L) and Hₖ(W; L) vanish for k ≥ n. Boundary inclusion induces homology isomorphisms through degree n−1 with these coefficients, restricted on Y.
2. The boundary map on fundamental groups is onto with perfect kernel. If this map is injective, C(W) is diffeomorphic to the completed split reference filling by a map identifying the symplectic forms up to a homotopy of nondegenerate forms. This holds, for instance, if π₁(Y) has no nontrivial perfect normal subgroup, or if W is Weinstein.
3. For the symplectic conclusion we use flexibility of W. The argument leaves open whether all exact fillings admit such a structure. The theorem places no cylindrical condition at infinity and does not prescribe a pointwise boundary map.

These are partial results for [Physics Commons PC-9467](https://openrsi.foundation/openrsi-physics/commons/p/PC-009467/). The question there allows arbitrary exact competitors and does not assume subcritical fillability.

## 1. The degree-one map with local coefficients

We use the following geometric input from [Barth, Geiges and Zehmisch (BGZ)](https://arxiv.org/abs/1607.03310), §§2.1–2.5, in particular Propositions 2.2–2.4 and the proof of Theorem 1.2(a). It applies because exactness implies symplectic asphericity. There is an oriented compact 2n-manifold P with boundary and a degree-one map of pairs

> f ∶ (P, ∂P) → (W, Y).

On **absolute spaces**, f is homotopic to a map factoring through a space V with the homotopy type of a CW complex of dimension at most n−1. Here are the details of this use of BGZ. They form Z by replacing the original split filling by W and retract Z onto W. The source P is a truncated moduli space of marked holomorphic spheres times a large closed disk, with corners allowed. Evaluation followed by retraction gives the map of pairs. Its degree is calculated over the interior of W. Forgetting the pair, contract the disk coordinate to 1 in the evaluation map. The marked-point condition (M2) puts that evaluation in V × {1}, where V is the Stein factor of complex dimension n−1. This gives the factorization after retraction. We never contract the disk as a map of pairs.

Let L be any local system on W. Use oriented Poincaré–Lefschetz duality with local coefficients, including the version for a partition of the boundary [Friedl, Nagel, Orson and Powell, Appendix A, Theorem A.15](https://nyjm.albany.edu/m/2025/6v.pdf). One can apply duality componentwise on P. For an absolute class a in Hᵏ(W; L), cap naturality gives

> f<sub>∗</sub>((f<sup>∗</sup>a) ∩ [P, ∂P]) = a ∩ [W, Y],

where the outer star denotes pushforward on relative homology and the inner one pullback to coefficients f<sup>∗</sup>L. In particular absolute pullback is injective. For 0 ≤ k ≤ 2n and a relative class b in H<sup>2n−k</sup>(W, Y; L) the same formula, now in absolute homology, gives

> f<sub>∗</sub>((f<sup>∗</sup>b) ∩ [P, ∂P]) = b ∩ [W, Y].

As b varies this proves that absolute pushforward Hₖ(P; f<sup>∗</sup>L) → Hₖ(W; L) is onto. Both **absolute** maps factor through the respective groups of V, using the system pulled back from W and the identification of pullbacks along a homotopy. In degrees k ≥ n those groups vanish by cellular dimension. Thus

> Hᵏ(W; L) = Hₖ(W; L) = 0     (k ≥ n).     (1)

Duality on W gives Hᵢ(W, Y; L) = 0 for i ≤ n. In the exact sequence of the pair both adjacent relative groups therefore vanish for k ≤ n−1, and

> Hₖ(Y; j<sub>W</sub><sup>∗</sup>L) → Hₖ(W; L) is an isomorphism for k ≤ n−1.     (2)

We identify W and C(W) for homotopy-invariant calculations via the collar retraction. The cohomology half of (1) in degree n is essential to (2) at k = n−1. Untwisted homology vanishing alone would not give the required result for the regular system.

## 2. The fundamental group and a comparison embedding

By BGZ Theorem 1.2(b), π₁(Y) → G = π₁(W) is onto. Take in (2) the regular system with fibre the integral group ring ℤ[G]. Homology with this system is ordinary homology of the universal cover of W, and on Y it is homology of the pulled-back cover. A local coefficient on a simplex below specifies a finite integral sum of lifts of that simplex. This identification respects the face maps. The boundary cover is connected by surjectivity and has fundamental group K, the kernel of π₁(Y) → G. In degree one (2) gives

> K / [K,K] = H₁(boundary cover; ℤ) = H₁(universal cover of W; ℤ) = 0.

Thus K is perfect. If W is Weinstein, its handles have index at most n. Turning them upside down builds W from Y using indices at least n ≥ 3, so the boundary map on π₁ is an isomorphism. This last argument is independent of flexibility.

Choose once and for all a split subcritical Stein filling B with a contact marking of its boundary. This choice is possible by [Cieliebak, Theorem 1.1](https://arxiv.org/abs/math/0204351) and contact stability along a compact Stein deformation, as used in BGZ §2.1. Concretely take a regular sublevel

> B = { (v,z) ∈ V₀ × ℂ | ψ(v) + |z|² ≤ c }

with the product Stein form ω<sub>B</sub> and boundary primitive α<sub>B</sub>. Here ψ is a strictly plurisubharmonic Morse exhaustion and V₀ has complex dimension n−1. We may take ψ to have no critical levels above c, as in BGZ §2.1. For example, restrict to a slightly larger regular sublevel on the factor and compose its exhaustion with an increasing convex function that is the identity through c and diverges at the new upper endpoint. Only the absence of critical points of the product potential outside B is needed below. The holomorphic-sphere construction in §1 can use its own radial potential. The model used for the comparison here has a translation-invariant plane form.

Translate in the plane by a sufficiently large constant to embed a copy of B entirely outside B. Denote this translation by T. Every point of the translated copy flows backwards along the product Liouville field to ∂B in finite time. Indeed, below any fixed finite level and above c the potential increases strictly along the field with a positive minimum rate on this compact region. Flow time and the point of intersection give coordinates (s,y) there, with primitive eˢα<sub>B</sub>. This only uses the part of the positive flow actually traversed. Let p from B to ∂B be projection of T(B) in these coordinates.

The composite of p with inclusion of ∂B in B is homotopic to the identity of B. In the ambient product one first uses the flow segment and then undoes the translation. The inclusion of B in that product is a homotopy equivalence by the same backwards flow. Thus p is a right inverse up to homotopy for the boundary inclusion. In particular it gives the inverse on π₁ and in the range (2) with coefficients coming from B. The boundary π₁ assertion for B follows from its subcritical handle indices.

Write h ∶ ∂B → ∂W for the composite contactomorphism given by the markings, with h<sup>∗</sup>α<sub>W</sub> = eᵍα<sub>B</sub>. On the translated compact copy use the cylinder map

> (s,y) ↦ (s + a − g(y), h(y))

for a constant a large enough that the first coordinate is positive. This defines an embedding e ∶ B → C(W). The cylinder map pulls the primitive back to e<sup>a+s</sup>α<sub>B</sub>. Since T preserves the product two-form, we have

> e<sup>∗</sup>dΛ<sub>W</sub> = eᵃω<sub>B</sub>.     (3)

Retraction of C(W) to W identifies e up to homotopy with boundary inclusion after h and p. Hence e induces the same map on fundamental groups as the marked boundary map after identifying π₁(B) with π₁(Y).

For clarity, e induces isomorphisms on homology in **all** degrees with every system L from W. In low degrees use (2) on W and on B. The system h<sup>∗</sup>(L|∂W) extends over B since ∂B → B is a π₁-isomorphism. Pull this extension back along the composite of p with inclusion. The homotopy to the identity identifies the result with the extension itself, so p induces an isomorphism there. In degrees ≥ n both sides vanish by (1). This argument never requires a system on Y to extend across W.

## 3. Passing to completions without a torsion hypothesis

Assume now that π₁(Y) → π₁(W) is injective. Then e is a homotopy equivalence by the preceding paragraph with regular coefficients and the homology version of Whitehead's theorem on the simply connected covers.

Truncate C(W) at a constant large level to obtain D with e(B) in its interior. Write A = e(∂B), N = ∂D and X = D ∖ int e(B). This complement is connected since A is connected and every component must meet A. We verify the two ends of X separately.

- The map π₁(A) → π₁(e(B)) is an isomorphism. Van Kampen for D = e(B) ∪ X therefore gives an isomorphism π₁(X) → π₁(D). Both A and N map isomorphically to π₁(D), by the equivalence e and the boundary hypothesis, respectively. Hence both map isomorphically to π₁(X).
- With the regular system on D, excision gives Hₖ(X, A; ℤ[G]) = Hₖ(D, e(B); ℤ[G]) = 0 for every k, using collars at A. Consequently A → X is a homology equivalence on universal covers and thus a homotopy equivalence.
- It follows that Hᵏ(X, A; L) vanishes for every local system on X. Duality for the boundary partition A ∪ N gives Hₖ(X, N; ℤ[G]) = 0 in all degrees. The same universal-cover argument proves that N → X is a homotopy equivalence.

Thus X is a smooth h-cobordism of dimension 2n ≥ 6. We do not infer that X is a product. By [Courte, Corollary 2.4](https://arxiv.org/abs/1212.5618), it has a smooth inverse X′ such that XX′ and X′X are products, with the letters written in order of traversal. Consider

> e(B) ∪ X ∪ X′ ∪ X ∪ X′ ∪ X ∪ ⋯ .

Pairing from the first X gives C(B) smoothly. Keeping the first X and pairing from the first X′ gives C(W) smoothly. Each product identification can be collared and chosen to agree with the already prescribed incoming boundary identification by changing the product coordinates. The concatenations are locally finite. Use compatible cut collars at A so the identification on the first piece is e in both descriptions. This yields a diffeomorphism F ∶ C(B) → C(W) restricting to e on B. No identification at the outgoing end was fixed.

Here it matters how F was built. On B the pullback F<sup>∗</sup>dΛ<sub>W</sub> equals eᵃdΛ<sub>B</sub> by (3). On the whole completion it is homotopic through nondegenerate two-forms to dΛ<sub>B</sub>. For an explicit extension, choose a connection preserving dΛ<sub>B</sub> and smoothly compress the positive end into an inner collar of B, leaving points deep in B fixed. Such a homotopy of maps is obtained by interpolating the collar coordinate s with a smooth function equal to s near the inner edge and taking strictly negative values everywhere in the collar. At each time transport the value of F<sup>∗</sup>dΛ<sub>W</sub> at the moved point back along the path to the original tangent space using the connection. This preserves nondegeneracy even if the compression map has singular derivative. The final form is eᵃdΛ<sub>B</sub> everywhere, which can be rescaled through positive multiples. This proves the stated formal conclusion.

## 4. Exactness and the marked maps

Suppose W is flexible Weinstein. Extend the Weinstein functions over the positive ends without new critical points. One can first straighten them near the boundary by an adjustment keeping the derivative along the Liouville field positive, then extend by increasing exhausting functions of flow time. The completions carry flexible Weinstein structures. Compare on C(B) its own structure and the one pulled back by F. Section 3 supplies the homotopy of the two nondegenerate forms.

Apply [Cieliebak and Eliashberg (CE)](https://arxiv.org/abs/1305.1635), Theorem 6.1 for exhausting Morse functions and then Theorem 5.6 for flexible Weinstein **manifolds**. The index bound is n for both functions and 2n > 4. These theorems give a Weinstein homotopy in the sense of CE §4.3, with the control by exhausting regular levels used there. By CE Proposition 4.4 there is a diffeotopy starting at the identity with endpoint u such that

> u<sup>∗</sup>F<sup>∗</sup>Λ<sub>W</sub> − Λ<sub>B</sub> = dK<sub>W</sub>

for a global smooth function K<sub>W</sub>. This use of the primitive conclusion avoids any assumption that H¹ vanishes. We have made no compact-support assertion.

Put S<sub>W</sub> = F ∘ u. Apply this construction to W₀ and W₁ with the same B. Set Φ = S₁ ∘ S₀<sup>−1</sup>. Direct substitution gives

> Φ<sup>∗</sup>Λ₁ − Λ₀ = d((K₁ − K₀) ∘ S₀<sup>−1</sup>).

Finally, on B the map S<sub>W</sub> is homotopic to e. On fundamental groups and integral homology through degree n−1, p is inverse to boundary inclusion for B. Consequently S<sub>W</sub> after the marked boundary inclusion for B has the same induced maps as j<sub>W</sub> in these degrees, up to the usual basepoint paths. Composing for the two fillings proves the assertion about Φ. This completes the proof.

## 5. Examples at the missing handle index

Both examples take a large regular sublevel of a strictly plurisubharmonic exhaustion on V₀ × ℂ of the form above. We can make the potential on V₀ Morse by a small smooth perturbation supported below the chosen level. Strict plurisubharmonicity is open in the second derivatives on compact sets. The unperturbed functions below have compact critical sets. Choose the perturbation first and use the resulting split potential to define B, taking the level above every critical value. The Stein factor has Morse indices ≤ n−1. The plane contributes a minimum, so B is subcritical and retracts up to homotopy to V₀.

**A five-dimensional boundary with nonabelian fundamental group.** Take V₀ = (ℂ ∖ {0,1}) × (ℂ ∖ {0}) with potential

> |v|² + |1/v|² + |1/(v−1)|² + |w|² + |1/w|².

This is proper and strictly plurisubharmonic. In each variable the respective pole term dominates the gradient near its pole and the quadratic term dominates near infinity. Thus all critical points lie in a compact set. The two factors retract to a wedge of two circles and a circle. It follows that π₁(Y) = F₂ × ℤ and H₂(Y; ℤ) = ℤ² by (2) and the handle bound for B. No 2-subcritical Stein filling (all indices ≤ n−2) is possible, since in dimension six that would give a filling of CW dimension at most one, contradicting (2). A perfect subgroup of F₂ × ℤ projects trivially to ℤ and also to F₂, since subgroups of a free group are free by the covering graph construction. Here the smooth and formal conclusion therefore holds even for arbitrary exact W. The exact symplectic conclusion compares all flexible W. In particular H¹(B; ℝ) has dimension three, so a closed one-form argument alone would leave a gap.

**A seven-dimensional boundary with nonzero Whitehead group.** Take V₀ = SL(2,ℂ)/C₅, where the generator acts on the right by the diagonal matrix with entries ζ and ζ⁻¹ for a primitive fifth root ζ. The action is free, holomorphic and unitary. The squared Frobenius norm descends to a proper strictly plurisubharmonic function. In polar coordinates U exp(D), with U in SU(2) and D traceless Hermitian with eigenvalues ±r, the norm squared is exp(2r) + exp(−2r). Scaling D detects a nonzero derivative unless D = 0. The polar retraction is equivariant and the quotient retracts to the closed oriented three-manifold SU(2)/C₅. Since SU(2) is a three-sphere, π₁(Y) = C₅ and H₃(Y; ℤ) = ℤ, again excluding a 2-subcritical filling.

In the commutative group ring R = ℤ[t]/(t⁵−1), the unit 1−t+t² has inverse t+t²−t⁴. Its class is nonzero in Wh(C₅) = K₁(R)/⟨±t⟩ because determinant sends the class to a unit outside the signed group elements. This verifies that the theorem includes a case with nonvanishing Whitehead group. It does not assert nonzero torsion for any actual filling cobordism.

## 6. Comparison with earlier work

- [BGZ, journal version](https://intlpress.com/site/pub/files/_fulltext/journals/jsg/2019/0017/0004/JSG-2019-0017-0004-a001.pdf), §§2 and 5–7, supply the evaluation geometry, ordinary homology, surjectivity on fundamental groups, the displaced copy idea and covering results. Theorem 7.2 requires ℓ₀ + max(ℓ₀, ℓ) ≤ 2n−2, with ℓ₀ the reference CW dimension bound and ℓ a handle index bound for the other filling. The pair n−1 and n sums to 2n−1. Theorem 10.1 obtains the stronger **compact Stein deformation** conclusion under 2-subcriticality and additional topological hypotheses. Here the absolute factorization of the compact degree-one map controls both homology and cohomology for local systems. This handles the missing index. The open-manifold argument retains the form comparison while avoiding the Whitehead and covering restrictions.
- [Lazarev, Corollary 1.4](https://arxiv.org/abs/1610.04837) gives symplectomorphic completions for flexible fillings under a displacement hypothesis and vanishing conditions including the fundamental group. Its hypotheses exclude both examples. [Zhou, Theorems 1.1–1.2](https://arxiv.org/abs/2006.11995) proves cohomological and smooth results for stabilized boundaries including the abelian fundamental group case. In that case the smooth conclusion above overlaps with his. We use the smooth infinite concatenation as in his proof of Theorem 1.2.
- [Zhou's formulation after Theorem E](https://arxiv.org/abs/1907.09510) motivates the question. [Zhou on intersection forms, Theorems 1.1 and 1.5](https://arxiv.org/abs/2208.07018) treats intersection pairings and smooth interiors under different hypotheses. [Shahul, Theorems 1.10–1.11](https://arxiv.org/abs/2610.10078) concerns homotopy groups under ADC and topological hypotheses. [Zhou, Proposition 5.6](https://arxiv.org/abs/2611.23833) treats rational first homology for strong fillings of stabilized boundaries. None of those conclusions by itself supplies the exact map of completions here.
- Two restrictions remain in the argument. The degree-one input uses a subcritical reference. The application of CE uses flexible structures on both completed manifolds. Whether PC-9467 holds beyond these restrictions remains open in this work.
