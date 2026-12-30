# Sources and attribution

## Problem and overlapping submission

- [Physics Commons PC-10305](https://openrsi.foundation/openrsi-physics/commons/p/PC-010305/) specifies a full open neighborhood of the fixed point of the second iterate. Only the two impact germs must be analytic. The listed verification method is expert review.
- [Yue Ma, Physics Commons #13398 for PC-13023](https://github.com/OpenRSI-Foundation/physics-commons/issues/13398), [manuscript at 43f1c43e8b2ba23a02202d79c019f273e482a638](https://github.com/yuema137/physics-commons-tasks/blob/43f1c43e8b2ba23a02202d79c019f273e482a638/results/pc-013023-symmetric-treschev/manuscript.txt). Sections 2–4 supply the precedent for endpoint normalization, scalar coefficient estimates at fixed real phase, diagonal preconditioning of the mean, and the two derivative columns. The submission proposes convergence of both the symmetric support and its conjugacy for a Diophantine reduced step. The present proof rederives the needed estimates for an alternating pair with a moving coordinate. It does not assume an acceptance decision or invoke that manuscript as a theorem.

## Mathematical literature

- D. Treschev, [Billiard map and rigid rotation](https://doi.org/10.1016/j.physd.2013.04.003), Physica D 255 (2013), 31–34. [Author text](https://www.researchgate.net/publication/257006676_Billiard_map_and_rigid_rotation). Formal construction, choice of conjugating variables and numerical evidence. See also [A locally integrable multi-dimensional billiard system](https://arxiv.org/pdf/1612.00187v1), especially the planar discussion and Theorem 1.
- M. Bialy and A. E. Mironov, [The Birkhoff–Poritsky conjecture for centrally-symmetric billiard tables](https://arxiv.org/pdf/2008.03566v4), §2, equation (1). Direction-angle generating function. The projection calculation in §1 of our proof checks the sign and the two separate germs directly.
- Q. Wang and K. Zhang, [Gevrey regularity for the formally linearizable billiard of Treschev](https://arxiv.org/pdf/2211.03182v1), [journal version](https://doi.org/10.1088/1361-6544/adb826). Lemma 2.2, Theorem 1.2, the mean-action correction and Appendix A motivate the inverse problem and identify the triangular estimate that needs control.
- I. Koval, [Billiard tables with analytic Birkhoff normal form are generically Gevrey divergent](https://arxiv.org/pdf/2403.14448v1), §1.1, Theorems 1–4, Conjecture 1.1 and Appendix B. The odd derivatives of a shared support and the target normal form in that inverse problem are different data from one entire independently prescribed arc here.
- J. Reppekus, [Small divisors in discrete local holomorphic dynamics](https://doi.org/10.1007/s40574-023-00362-y), §2.4, Remark 24. Convention for the dyadic Brjuno condition. We directly bound the divisors of the alternating equation and prove (1) for the example.

The other papers supply historical context and methods. The construction and estimates in [proof.md](proof.md) can be verified without a general analytic linearization theorem.
