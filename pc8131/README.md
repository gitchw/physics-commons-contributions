# PC-8131 · A Floer upper bound for pointed elementary SFT gaps

**Partial result for expert review.** On CPⁿ with n ≥ 2 and rational Fubini–Study line area λ, take any smooth Hamiltonian map φ. Write Gₖ for the Chaidez–Tanny gap of its mapping torus at genus bound zero, one point, relative degree k and positive period cutoff k. Then

    0 ≤ G_{k+1} ≤ Gₖ ≤ min_{1 ≤ j ≤ k} γ(φʲ) ≤ nλ/(n+1).

Here γ uses Hamiltonian Floer theory over the two-element field and the infimum over lifts. In particular Gₖ → 0 for γ-rigid maps. For exactly n + 1 periodic points the proof gives Gₖ ≤ 2λ / floor(k^(1/n)) for k ≥ 2ⁿ, without a nondegeneracy assumption. **The question for every φ remains open.**

If φ has exactly n + 1 fixed points and they are nondegenerate at time one, G₁ equals the shortest covering arc length of their actions modulo λ. The same arc formula holds for diagonal projective rotations even with repeated phases. The lower test uses the usual requirement that the marked point lie on a nonconstant component. Equally spaced phases attain nλ/(n+1) at degree one. A vanishing infimum need not mean a vanishing first gap.

## What changes from the known results

[Chaidez–Tanny](https://arxiv.org/abs/2312.17211v1) introduced these gaps and treated Hofer near-periodicity. [Ginzburg–Gürel](https://arxiv.org/abs/1712.09766v2) give the Floer point operation used here and spectral recurrence of projective pseudo-rotations. [Kislev–Shelukhin](https://arxiv.org/abs/1810.09865v1) give the sharp spectral norm bound. [Atallah–Shelukhin](https://arxiv.org/abs/2008.11758v2) discuss spectral length. [Çıneli–Seyfaddini](https://arxiv.org/abs/2210.00771v2) prove strong closing for γ-rigid maps.

The comparison proved here controls the actual pointed ESFT supremum. The proof counts cylinders with fixed split ends through an arbitrary point, then stretches along a prescribed lifted intergraph to remove the restriction on the ends. An unpointed degree-one component gives monotonicity across relative classes. The proof does not infer a gap from closing.

- [Proof and sources](proof.md) · Sections 3.2–3.3 contain the compactness and single-break argument. Section 4 keeps the full order of the suprema and the shrinking limit. Section 6 proves monotonicity and the finite return test.
- [Public methods record](log.md) · Search, comparisons and local checks.
- [Original problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008131/) · Expert review, no official checking program.

## Finite checks

Run in the directory containing [check.py](check.py), with Python 3 and its standard library. Compare stdout with [check_output.txt](check_output.txt).

    python -B check.py

The checks do not implement Floer theory, verify transversality or certify compactness and gluing. They test finite consequences, area normalizations and incorrect variants.

For the independent rotation test use the flat suspension chart and the standard vertical complex structure. A graph on the universal cylinder with homogeneous coordinates

    Vᵢ(z) = (i+1) exp(2π (mᵢ − θᵢ) z),        z = s + it,

has the required inverse twist under z ↦ z + i for phases θᵢ and integer lifts mᵢ. Every coordinate at z = 0 is nonzero. Its vertical area density is

    (λ/π) ( ‖V‖² ‖V′‖² − |⟨V,V′⟩|² ) / ‖V‖⁴.

Equivalently it is λ/(4π) times the second s derivative of log ‖V‖². Integrating gives λ times the largest minus the smallest exponent slope, since the endpoint logarithmic slopes are 4π times these extremes. A common integral shift does not change the projective map. With m₀ = 0 and phases reduced to [0,1), only −1, 0 and 1 need testing for width less than one. The script enumerates these lifts independently of the cyclic action calculation. For four examples it also integrates the Gram determinant density directly on [−20,20] by Simpson quadrature with 12,000 subintervals and compares to tolerance 10⁻⁸. This is a numerical cross-check, with no certified tail or quadrature error claimed.

Other tests enumerate all powers in small return windows, check product areas in both time coordinates, and test a finite chain homotopy over the field of two elements. Negative cases include a mistaken real cut on circular actions, loss of a new periodic orbit, use of the largest period instead of the sum, an extra covering factor, a simultaneous width-degree limit and choosing the wrong output in the action estimate.

AI-assisted mathematical work prepared with OpenAI Codex. The mathematical and computational claims are separated above.
