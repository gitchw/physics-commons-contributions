# PC-4445 · A one-sided test for a simple elliptic Reeb orbit

**Partial result for the [standard tight three-sphere](https://openrsi.foundation/openrsi-physics/commons/p/PC-004445/).** Choose the sign of the given form so it equals α₀/h with h smooth and positive and α₀ the standard form with the factor ½. Use the round metric g on the unit sphere. On the contact planes put Q = Hess h + 4h g, restricting the round Hessian after taking it. Write c₁ and c₂ for the first two Gutt–Hutchings capacities of the radial domain of radius 1/√h.

| Pointwise condition on the contact planes | Conclusion |
| --- | --- |
| Q ≤ 5(min h) g | A simple elliptic orbit has least period c₂. Every orbit has least period at least 2π/(3 min h). |
| Q ≥ 3(max h) g | A simple elliptic orbit has least period c₁. |
| Both | At least two geometrically distinct simple elliptic orbits. |

The inequalities are inclusive. Ellipticity includes ±1 even for a Jordan block. Neither test assumes symmetry, finiteness of the simple orbits or dynamical convexity. The first covers a smooth family with an index-two hyperbolic orbit and unboundedly negative normalized horizontal Hessian. Both thresholds are sharp **for the indicated capacity**. The general case of PC-4445 remains unresolved.

## What the proof adds

[Proof, §§2–4](proof.md) computes the angular velocity in a global symplectic frame. A hyperbolic orbit realizing the index selection at cₖ must have angular change (2k+1)π. Its logarithmic expansion satisfies a quantitative bound in terms of the angular deficits on both sides. This excludes hyperbolicity even at equality. Horizontal great circles and the periodic Wirtinger inequality then exclude multiple covers at the specified capacities. Sections 5–6 give the example outside dynamical convexity and explicit resonances showing sharpness. In the slightly larger range Q < 6(min h) g, any counterexample would need two distinct prime negative hyperbolic orbits of indices three and five at c₁ and c₂, with an explicit upper bound on the expansion at c₂. No entropy implication is needed.

## Mathematical inputs

- [Gutt and Hutchings](https://arxiv.org/pdf/1707.06514), Theorem 1.1 and Lemma 2.1, for the nondegenerate index selection, monotonicity, scaling and ellipsoid values.
- [Irie](https://arxiv.org/pdf/1812.01869), Lemma 3.2 and Remark 3.3, for smooth nondegenerate approximation with the contact structure fixed.
- [Hutchings](https://arxiv.org/pdf/0805.1240), equation (2.2), for the hyperbolic index convention.
- [Gutt, Ramos and Tanny](https://arxiv.org/pdf/2511.18401), Theorem 3, for the Zoll conclusion only when c₁ = c₂ in the two-orbit assertion.

## Scope relative to prior work

[Abreu and Macarini](https://arxiv.org/pdf/2106.10245), §1.1, and [K3, Problem 3.47(a)](https://math.berkeley.edu/sites/default/files/surv-295-ruberman-watermarked-author-pdf.pdf#page=164) discuss the question. [Abreu and Macarini](https://arxiv.org/pdf/1411.2543), Corollary 2.7, Remark 2.8 and Corollary 2.11, treat dynamical convexity with finite scalar symmetry and a separate convex pinching regime. The example in §5 has infinitely many prime orbits by [Cristofaro-Gardiner, Hryniewicz, Hutchings and Liu, Corollary 1.3](https://arxiv.org/pdf/2310.07636) and [their exactly-two theorem, Theorem 1.2](https://arxiv.org/pdf/2102.04970).

The finite-orbit results in [Li, Liu and Wang](https://arxiv.org/pdf/2510.06597), [Abreu and Macarini](https://arxiv.org/pdf/2607.01219) and [Çineli, Ginzburg and Gürel](https://arxiv.org/pdf/2611.17542) have different hypotheses. See especially Theorem D and Remark 1.4 of the latter for the distinction between irrational and spectral ellipticity.

The December 2026 constructions by [Shibata](https://arxiv.org/pdf/2612.21436) and [Wang](https://arxiv.org/pdf/2612.27827) with only hyperbolic closed orbits have C² regularity. [Hu, Li and Wu](https://arxiv.org/pdf/2612.48586), Theorems A–C, explicitly distinguish the regularity of their realizations and count the two local index signs under nondegeneracy of all iterates. A positive local fixed point index also occurs for negative hyperbolic returns. Neither such counts nor positive entropy specifies an elliptic orbit.

## Reproduction

Read [proof.md](proof.md) for the argument and [log.md](log.md) for the dated checks. With a standard Python 3 installation run from this directory

    python -B -S check.py

Compare stdout with [check_output.txt](check_output.txt). The script uses exact rational arithmetic for sample identities and a fixed-step integration of two explicit linear systems for a separate check of the rotating-coordinate calculation. It includes negative controls. The inequalities and resonance limits are proved analytically. No official checker is provided for this expert-review problem.

Codex assisted with research, the argument, writing and checks. This is an unreviewed mathematical submission draft.
