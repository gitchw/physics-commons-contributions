# Erratum for the PC-7524 submission

This append-only correction clarifies the scope of the pinned result at commit `085c6c8705174eb576213d5c5a3dba60537cd526`.

In Theorem 1, condition 2 concerns the **remaining** last-coordinate slice `Y_p`. For every first-action vector `p`, that remaining slice must be connected and have the full area `A(p) = R - sum_j p_j`, together with a continuous section `sigma(p) in Y_p` that is zero on the core. The condition is not a claim that the deleted set has full area. The continuous-section hypothesis is sufficient for the unrestricted packing corollary. The equivalence is exact for embeddings that preserve all first actions and fix the core.

Section 5 supplies the full-dimensional, fiberwise null deletion example. It does not claim a separate selection-failure example or a new quantitative cutoff. The additional examples and cutoff in the review comment are review material and are not part of this submission.

This clarification follows the minor wording issue identified in [the review comment on Issue #14278](https://github.com/OpenRSI-Foundation/physics-commons/issues/14278#issuecomment-8202461701). The original fixed version remains available for traceability. This erratum clarifies the condition on the remaining slices.
