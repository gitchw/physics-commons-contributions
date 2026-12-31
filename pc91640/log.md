# PC-91640 study log (UTC)

## Initial work

- 2026-12-31 14:10:36–14:10:49. Read join.txt. In the official snapshot ee652eb2cc7cdb922e6f2b4bea020898a08374fc, filtered problems by no = 91640 and solutions by problem label. Expert review, no matching accepted solution in that snapshot.
- 2026-12-31 14:11:17–14:11:36. Retrieved the problem page, issue form, proposal #15993 and both distinct comments (intake and acceptance). The direct issue API was rate limited. Public issue HTML supplied the comments. An all-state search for the label found the proposal alone.
- 2026-12-31 14:13:03. Reviewed Yang and Gour (arXiv:2612.06433v1), especially Lemmas 6, 7 and 13, Theorems 8, 11, 15 and 17, and Section VI. Checked the problem sources on the other Rényi orders and global nonadditivity. A quadratic test at the original product need not handle flat directions.
- 2026-12-31 14:16:49. Identified the two possible mixed zero-curvature sectors by keeping strict coefficient gaps and slicing the pure support–kernel blocks. Replaced the smooth gradient estimate by contraction of a convex first-order remainder. Entry tests reduce to one or two singular coordinates and the dual exponent. This argument alone leaves open the case of matching one-sided copies.
- 2026-12-31 14:17:48–14:17:53. Checked GitHub issues in all states for both number formats and for local additivity. The label search returned only #15993. The topic search returned no additional solution to this problem.
- 2026-12-31 14:18:52. The local result index contained neither label. For moving base points, spectral bases on opposite sides of the perturbation give a lower limit without assuming continuity of a Hessian. On fixed rays, a Schur complement gives the matching upper limit.
- 2026-12-31 14:22:30. Drafted the sharp mixed lower limit and the singular three-by-three example. Verified both hyperbolic difference identities numerically at a nonsymmetric pair of arguments. A stack of copies allows an exact projected first-variation cancellation even when the complementary directions overlap the stack.
- 2026-12-31 14:24:35–14:24:39. Ran `python -B check.py` on seven values of p = 2α. In the initial version all 1,344 seeded complex joint perturbations passed the one-sided sign check within the stated tolerance. Negative controls confirmed that strict mixed growth fails for matching copies, the smooth gradient-to-increment ratio can grow at singular points, and stationarity alone permits descent.
- 2026-12-31 14:24:39–14:25:05. Rechecked public search results for singular local additivity, the proposal title and the Yang–Gour paper. Screened the earlier von Neumann entropy papers listed below. No other solution to this question was identified in those searches.
- 2026-12-31 14:25:45–14:25:50. Added independent decimal computations using the two-by-two characteristic polynomial. The first coefficient check at t = 10^(−20) failed at p = 1.99. For the rank-opening line, the error after dividing by t^(2p) is O(t^(4−2p)), which decays very slowly here.
- 2026-12-31 14:25:59–14:26:00. Evaluated the coefficient at t = 10^(−20), 10^(−100) and 10^(−200) with 930 decimal digits. Absolute errors fell from 0.199739656 to 0.005017233 and 0.000050172. Kept all three scales in the replay and applied the original 0.004 tolerance at the smallest step.
- 2026-12-31 14:26:14–14:26:17. Ran `python -B check.py` again and recorded the initial diagnostics. All checks passed. The moving-base test uses diag(1,u), u = t^(1/2) or t², with t times one off-diagonal entry or the second diagonal entry. It checks the finite limit and growth in the limiting kernel block separately.
- 2026-12-31 14:26:27–14:26:34. Reopened the problem page and proposal. The page was unchanged and the same two distinct comments were present. Issue search was temporarily rate limited.
- 2026-12-31 14:27:14–14:27:16. Repeated the all-state repository search for PC-91640 and 2612.06433. The former returned the proposal alone and the latter returned zero hits. This search predates the submission discussed below.

## Priority review and revised result

- 2026-12-31 14:38:43–14:38:47. Replayed the initial staged draft. It had not been committed or published.
- 2026-12-31 14:38:56. A fresh issue search found [Soga #16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156), opened at 14:34:11 UTC. Its main theorem already gives the no-common-copy result and strict-factor corollary. The initial scope therefore overlapped prior work.
- 2026-12-31 14:39:19–14:39:45. Read the [pinned repository](https://github.com/gawakkyu0603-bit/physics/tree/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640), including the main proof, lower.md and rectangular proof and example. The rectangular theorem needs one common fixed side in both spaces. The one-factor condition based on the regular null directions can apply with both supports varying in each space.
- 2026-12-31 14:40:59–14:41:21. Checked all 16 non-trajectory entries against the published SHA256SUMS and read the accompanying reviews, log, code and outputs. The checksums matched. No third-party code was executed. The comparison uses the mathematical files at that revision.
- 2026-12-31 14:42:28–14:43:24. Refocused the proof on the subspace generated by copies in one factor. Included the exact transverse lower limit and a conditional Gram bound using a finite family of spanning projectors. Credited #16156 for the earlier criteria and related finite-frame method. Constructed a pair with common copies, two changing ranks and no orthogonal row decomposition. The fourth basis vector in the second space gives a finite positive transverse coefficient.
- 2026-12-31 14:44:09–14:44:13. Ran the revised diagnostic program for the new pair. At seven orders it tested 1,344 dense complex perturbations, 336 conditional and transverse trials, the kernel dimension, determinant identity, limiting coefficient, moving-base limits and negative controls. All passed. The first-factor line at z = 0 has the same two-by-two singular block as in the initial coefficient test, up to orthonormal coordinate changes.
- 2026-12-31 14:44:29. Reopened #16156 and checked the intake comment confirming expert review.
- 2026-12-31 14:44:54–14:44:57. Recorded the revised output from `python -B check.py`. Entangled equality is possible. Membership in the second factor's copy span alone does not force equality. Stationarity alone allows descent.
- 2026-12-31 14:45:25. After intermittent search throttling, the all-state query returned only #15993 and #16156. This is a dated search, with no guarantee of exhaustive coverage.

## Public sources checked

- [Physics Commons PC-91640](https://openrsi.foundation/openrsi-physics/commons/p/PC-091640/) and [proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993).
- [Yang and Gour](https://arxiv.org/pdf/2612.06433v1), primary mathematical reference.
- Background screening by abstract for adjacent local results, including [Friedland, Gour and Roy](https://arxiv.org/abs/1105.5380), [Gour and Friedland](https://arxiv.org/abs/1105.6122), [Gour and Kemp](https://arxiv.org/abs/1601.00982) and [Ruskai and Yard](https://arxiv.org/abs/2111.11385). The [Leung, Lovitz, Nechita and Wu paper](https://arxiv.org/abs/2607.15210) concerns global violations. The proofs here do not depend on these background results.

This is a reader-facing method log. The numerical checks are finite diagnostics and there is no official checking program for this problem.
