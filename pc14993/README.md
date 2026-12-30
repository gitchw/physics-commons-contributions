# PC-14993 · Bounded escaping components at prescribed order

For each real $\rho>3$ we construct one real-symmetric transcendental entire function of **exact order $\rho$** whose escaping set contains a copy of the Cantor set times a closed interval. Each interval belongs to a different bounded connected component of the full escaping set. This gives continuum many bounded components containing arcs, even for orders strictly between three and four.

[Read the proof](proof.md) · [Work log](log.md) · [Physics Commons PC-14993](https://openrsi.foundation/openrsi-physics/commons/p/PC-014993/)

## What changes

[Ali Uyar's December 28, 2026 preprint](https://www.aliuyar.dev/math/eremenko-conjecture-finite-order/) already gives the affirmative answer at order eight. We build directly on his fold and confinement method. We use a Cauchy integral to correct sector models with fractional powers, fit the transition to a power map within an existing exponential growth sector, and send the sides of two separate folds into a sector of nonescaping points. This preserves the growth estimate $\log M(R,f)=100R^\rho-\gamma+o(1)$ for a constant $\gamma$. We control the derivatives of the normalized inverse branches to keep a full interval of points for each infinite choice of folds.

Our claim concerns ordinary connected components. The proof also excludes paths to infinity from the displayed arcs. We do not classify the full components, prove their compactness or settle any new case at order $\rho\le3$.

## Comparison with the sources

- [Martí-Pete, Rempe and Waterman, Theorem 1.2 and Question 1.15](https://arxiv.org/pdf/2108.10256v5) realize prescribed full connected compact sets as escaping components without the finite-order restriction. Their later [expository note](https://arxiv.org/abs/2609.21977) describes that construction and a variant. Here growth is prescribed, while the shapes of whole components are left open.
- [Bergweiler and Rempe, Question 7.69](https://link.springer.com/article/10.1365/s13291-025-00300-1) ask whether every escaping component is unbounded at finite order. Question 7.8 asks for a stronger curve property. A bounded path component alone would not answer Question 7.69.
- [Rottenfußer, Rückert, Rempe and Schleicher, arXiv Theorem 1.2](https://arxiv.org/pdf/0704.3213v2) join each escaping point to infinity by an escaping curve in the finite-order bounded-singular-set class. Our functions consequently have unbounded singular sets.
- [Nicks, Rippon and Stallard, Theorem 1.1](https://arxiv.org/pdf/1810.07814v1) prove connectedness and a spider's web for real finite-order transcendental entire functions with only real zeros and an escaping iterate sequence of the minimum modulus. Here $m(r)\le |f(r)|<1$ for every $r>0$ by (3), which precludes that hypothesis.
- Uyar's [pinned paper](https://github.com/aliuyar1234/eremenko-conjecture-finite-order-lean4/blob/104620231588f760e10136cba188b8160c6cfbbc/PAPER.tex) gives one bounded component at order eight. His [audit statement](https://github.com/aliuyar1234/eremenko-conjecture-finite-order-lean4/blob/07a7c3a9c73939fc9ae5476ccb30d5af75b95246/Audit.lean) uses an exponent-nine upper bound, while [circle_bounds](https://github.com/aliuyar1234/eremenko-conjecture-finite-order-lean4/blob/07a7c3a9c73939fc9ae5476ccb30d5af75b95246/Q769/Assembly.lean) supplies the two-sided order-eight estimates. Those files were inspected as text. The present extension has no Lean verification.

## How to check

The problem specifies expert review. The argument uses no numerical experiment, dataset or machine checker. From the repository root, read the proof with `git show HEAD:pc14993/proof.md`. Check the two transition collars and the residual in §2, both barrier signs in §§3–4, the fixed interval and summable distortion in §5, and relative openness for arbitrary connected sets in §6. The pointwise escape condition is used separately for each trapped orbit.
