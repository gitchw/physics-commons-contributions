# PC-91640 · Local additivity with common copies and varying supports

**Partial result for every 1/2 < α < 1.** Take unit local minima X₁,X₂ in finite complex linear subspaces of rectangular matrices. For one factor X consider all tangent directions H orthogonal to X whose kernel-to-kernel block vanishes and whose normalized second variation is zero. Suppose these directions all belong to the span of left copies of X, or all belong to the span of right copies. Then X₁ ⊗ X₂ is a local minimum for arbitrary joint perturbations. The other minimum may be arbitrarily flat. Neither space needs fixed row or column supports.

A left copy A lies in the given space and satisfies X†A = 0 and A†A = X†X. A right copy satisfies AX† = 0 and AA† = XX†. A consequence together with the preceding no-common-copy result is stability whenever either input space has complex dimension at most two.

## What this adds

- [Yang and Gour](https://arxiv.org/pdf/2612.06433v1), Theorems 11 and 15, cover invertible representatives and two minima with quadratic growth. We use their regular curvature and scalar comparisons.
- [Yohtaro Soga, #16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156), [fixed materials](https://github.com/gawakkyu0603-bit/physics/tree/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640), has priority here for the no-common-copy criterion, including a projectively strict factor, and for the simultaneous fixed-support result with common copies. The moving-base bound and mixed equality argument in §§2–3 of our [proof](proof.md) are included as background.
- The new result in §§4–5 allows **common copies with varying supports on both sides of both factors** under a one-factor condition on zero curvature. We prove a sharp limiting growth coefficient transverse to an entire subspace of joint inputs and characterize every nearby equality point by the Gram matrices of its slices. This also allows entangled equality points.
- Section 6 gives two four-by-three spaces with a common left copy. Both admit rank-three inputs near their rank-two minima. Neither splits into independent row stacks. The unrestricted factor has a further flat direction of growth order |t|^(4α). The second factor yields a strictly positive finite transverse coefficient computed explicitly. This pair lies outside both sufficient conditions in #16156.

The key step is exact cancellation of the first variation in the orthogonal complement of the copy subspace, even for entangled base points of varying rank. Inside that subspace, concavity controls the conditional Gram matrices. The proof concerns the open interval in the [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091640/) and [proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993).

**Open case.** When both factors have additional flat directions outside the common side's copy spans and neither fixed-support criterion applies, the general question remains unresolved.

## Reproduction

Expert review applies. The optional [diagnostics](check.py) use Python 3 and NumPy. From this directory run

    python -B check.py

Compare with [check_output.txt](check_output.txt). The recorded run used Python 3.13.9 and NumPy 2.3.5 with one numerical thread. It covers scalar gaps, moving rank limits, the example's minors and transverse coefficient, complex joint perturbations, conditional Gram bounds and negative controls. The finite checks do not certify the theorem. The [method log](log.md) records UTC milestones, the precision correction near p = 2 and the priority review.

OpenAI Codex developed and wrote the mathematical argument, performed the source search and prepared and ran the diagnostics. No independent expert review is claimed.
