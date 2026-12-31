# PC-11209 · A contact obstruction for classical planar SQG patches

**Partial result.** For patches of one sign, including one patch with folds, any finite-time contact requires at least four boundary sheets to approach somewhere, provided the unit tangents share a modulus in arclength and the maximum absolute curvature is integrable in time. For arbitrary real nonzero strengths the alternative is a four-sheet approach or a three-sheet approach involving both signs. Here separate sheets on one contour must stay apart in intrinsic arclength, and approaches are defined along sequences. See the [precise statement and proof](proof.md).

We use the unforced whole-plane problem with smooth initially separated contours from [Physics Commons PC-11209](https://openrsi.foundation/openrsi-physics/commons/p/PC-011209/). No symmetry, lower gap ratio, fixed contact location or uniform spatial analyticity is assumed. Bounded curvature suffices. The theorem leaves open the exceptional configurations, failure of the regularity hypotheses and singularities without contact.

## What changes for three sheets

Near two arcs a stationary minimum cancels the dangerous logarithms. A third arc can contribute a leading term involving its relative slope even there. The proof derives the coupled evolution of an occupied width a and an exterior width b. A positive left eigenvector of the leading matrix integrates to an increasing scalar W(a,b). At a stationary column its rate is bounded in absolute value by a constant times K W (1 + log(1/W)), where K is one plus the curvature maximum. When the occupied strip has larger strength magnitude, a second comparison with isolated pairs handles the degeneration of W as b/a tends to zero.

## Reproduction and scope

Read [proof.md](proof.md) for the analytic argument and [log.md](log.md) for the dated method record. From this directory with Python 3.11 or later, run

```sh
python -B check.py
```

Compare stdout with [check_output.txt](check_output.txt), allowing platform line endings. The script uses only the standard library. The problem specifies expert review and supplies no checker. These local checks cover the following parts.

* Direct subtraction of three graph velocities versus (3) on a full two-value grid for each of eleven variables. Separate affinity makes the integer test exact for this polynomial identity. The common sign factors out.
* Decimal tests for the gradient and cancellation, including very unequal gaps. A numerical integration of (6) checks refinement and monotonicity separately. These finite samples do not prove inequalities for all gaps.
* Negative controls for a sign error, omission of the metric correction, an overstrong endpoint test and an opposite-sign example. The final static example uses f₁ = 0, f₂ = ε² and f₃ = 3ε² + εx + x². At x = 0 the first gap is stationary. The logarithmic contribution of the third graph divided by a L(a) grows like 1/(ε L(ε²)). This tests the obstruction to estimating a single term and makes no claim about a trajectory.

The graph estimates, choice of minimizing configurations and differential inequality require mathematical review. No numerical dynamics, formal proof assistant or external reviewer is claimed.

## Relation to earlier work

* [Gancedo and Strain](https://arxiv.org/abs/1309.4023) treat the simple splash mechanism. [Kiselev and Luo](https://arxiv.org/abs/2111.13794), especially Theorem 1.4 and Definition 3.1, control admissible minimizing pairs. Here a third sheet may enter the neighborhood of such a pair. We do not improve their isolated-pair rate.
* [Jeon and Zlatoš](https://arxiv.org/abs/2112.00191), Theorem 1.3 and the following Remark 2, handle unrestricted multiplicity for α ≤ 1/4 and give a simple-splash result through classical SQG, α = 1/2 in their convention. The present contribution is the three-sheet step at classical SQG with the stated sign and geometric conditions.
* [Bo Chen, Commons issue 11220 on PC-16071](https://github.com/OpenRSI-Foundation/physics-commons/issues/11220) treats arbitrary sheet counts and signs at SQG under uniform spatial analyticity. See the [pinned proof](https://raw.githubusercontent.com/bochencs/pc16071-gsqg-complex-splash-exclusion-analytic-contours/b35f030f92bef398387969757c51740b36f96584/modules/PROOF-16071.md) and [review](https://raw.githubusercontent.com/bochencs/pc16071-gsqg-complex-splash-exclusion-analytic-contours/b35f030f92bef398387969757c51740b36f96584/audit/REVIEW_16071.md). The results are complementary. Our real-variable argument allows weaker regularity with fewer sheets and restrictions on signs. It uses no analytic continuation result.
* Other sources checked for scope include [Kiselev, Section 5](https://arxiv.org/abs/1807.00184), [Gancedo and Patel, Theorem 5](https://arxiv.org/abs/1811.00530), [Jeon and Zlatoš on initially touching generalized SQG patches](https://arxiv.org/abs/2509.01687), [Chen and Sun on local regularity](https://arxiv.org/abs/2611.31923) and [Magaña on locally integrable kernels](https://arxiv.org/abs/2608.02033). None is required as a continuation theorem in this proof.
