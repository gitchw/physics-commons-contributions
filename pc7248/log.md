# PC-7248 | Public methods and checks

All timestamps are UTC on 2026-12-31. Intervals bracket the work described.
This is a reader's reproducibility record. No session export is included.

- 14:52:52–14:53:45. Read the project instructions and selected entry 7248 by numeric
  `no` from the [Founding Collection](https://openrsi.foundation/openrsi-physics/commons/p/PC-007248/).
  The supplied snapshot was 38153a27249ce8e70b85b95fdbeb911bac08c906. Filtered
  `solutions` by `problem` in the matching contributions data. Retrieved the official problem
  page and [submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml).
  Expert review. No task checker. An unauthenticated issue search was rate limited.
- 14:54:03–14:54:23. Repeated read-only issue searches with the GitHub CLI across all
  states, including comments. Queries for PC-7248, PC-007248 and 2612.39613 returned
  zero matches, as did the title search for periodic directions.
- 14:54:23–14:56:45. Checked the six historical references in the problem listing,
  the records index and neighboring closing problems. Issue number 7248 is about
  PC-13371. [Issue 4658](https://github.com/OpenRSI-Foundation/physics-commons/issues/4658)
  and its three comments concern another problem's formal checker. No solution thread
  or separate proposal for this Founding entry was identified. Rechecked the dated
  arXiv abstract after correcting a local query typo.
- By 14:56:45. Checked Liu–Ures v1 (23 December) against the problem last checked
  on 2 December. Theorem B already gives the requested density. Read Sections 2–4,
  including the role of both orientations in the base-equidistribution argument,
  the open complement of the support and the bumpy-metric deduction. Cross-checked
  Li–Staffa, Theorem 1.1, and Bohr–Lefeuvre–Paternain, Corollary 4.3.
  Dropped qualitative density as a novelty claim.
- 14:56:45–15:08:45. Examined the generic homoclinic theorem and the twist case,
  contact quadrilateral formulas and prior results on short period intervals. The
  quantitative question tested here asks for many different prime orbits near the
  same phase point in **every** sufficiently late short interval. Qualitative
  density or cumulative counts alone do not imply that statement. The proof uses
  a true first return and independent, separated pairs of excursions. The reference
  list in [README.md](README.md) identifies the mathematical inputs and comparisons.
- 15:08:45–15:12:15. Wrote the first-return, mixed-area and period-window
  arguments. Checked the least-period issue separately from symbolic growth.
  A long unique zero run prevents powers and identifies the free word up to
  cyclic rotation. The final estimate uses the accumulated discrepancy of
  return times to compare states at the same physical time.
- 15:13:19–15:13:21. Ran `python -B -I check.py` on the exact affine model
  with both signs of the contraction. All six window tests passed.
  Constant roof, insufficient copies, missing marker and omitted separation
  gave the expected failures. In particular a symbolic horseshoe alone
  would allow all periods to be in a lattice.
- 15:13:21–15:14:08. Checked the stable and unstable halves of the signed
  area identity and corrected the backward zero count to k−1. Index −k
  can carry a 1. Both zero runs still tend to infinity. Also quantified
  the buffer for the two-sided shadowing interval.
- 15:14:15–15:14:23. Repeated the GitHub CLI issue searches. No matches
  for either problem label, the title phrase or the LU identifier.
  Searches for the generic surface conclusion and for shrinking intervals
  found LU and PS respectively. No identical joint conclusion was located.
  This is a bounded literature check, not a certification of priority.
- 15:15:22–15:15:40. All 19 distinct public URLs in this log and the
  README (ignoring fragments) returned HTTP 200 with HTML or PDF headers.
  Checked the relative file links locally.
- 15:15:56–15:16:01. Added an exhaustive comparison to a direct finite
  sum for each of the 256 binary words of length eight and for each sign.
  Ran `python -B -I check.py` again on Python 3.13.9. Both signs yielded
  240 primitive words before cyclic identification. Each of the six
  window cases yielded 16 different primitive cyclic classes. All four
  negative controls behaved as expected. Full output is in
  [check_output.txt](check_output.txt). The proof and its external inputs
  remain subject to expert review.

## Revision of 2026-12-31

- 16:27:22–16:29:45 UTC. Read the [review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/16272#issuecomment-8259530059)
  and checked [S](https://arxiv.org/abs/0810.1126), Corollaries 1.2,
  1.4, 1.5 and 6.2, [PS](https://arxiv.org/abs/1008.4308), §6 and
  Theorem 5, and [CG](https://arxiv.org/pdf/2009.09260#page=3),
  equation (1.5). The initial comparison failed to credit an earlier
  stronger count on this basic set. PS §6 assumes an ambient Axiom A
  flow. S, Corollary 1.4 suffices directly. Searches on shrinking
  periods, shadowing and matching block counts did not identify the
  full constrained construction. This does not establish priority.
- 16:29:45–16:32:52 UTC. Verified isolation and hyperbolicity for the
  return model. Added a deduction of uniform synchronized shadowing
  using S, Corollary 1.5, including a count of possible proper powers.
  Withdrew novelty claims for counting and synchronization by themselves.
  Modified the constructive proof by starting the spacings at logarithmic
  length and increasing only the initial number of copies. This permits
  varying a target over an interval with fixed return and block counts.
  Added the two order bounds and clarified the ambient hypothesis.
- 16:33:21–16:33:24 UTC. Repeated `python -B -I check.py` after extending
  the exact affine tests to 17 offsets including both endpoints for each
  sign, all with one fixed set of sites per sign. Enumerated 65,024
  reference/bridge pairs and checked five negative controls. All tests
  passed. These checks cover finite combinatorics and model periods.
  The geometric and spectral arguments require expert review.
