# PC-3972 | Research and verification log

All times are UTC on 2026-12-31. This is a public method record. Searches are discovery aids and cannot certify priority.

- 15:58:35 Read the project instructions. At 15:58:50 queried the project snapshot 38153a27249ce8e70b85b95fdbeb911bac08c906 with Python (standard library, -B -I), selecting no = 3972 and matching solutions by problem. Expert review. No corresponding accepted entry.
- 15:59:17 Compared the live statement to the snapshot. Checked the solution template at 15:59:24. Searches of the public GitHub issue index (repository OpenRSI-Foundation/physics-commons, all states) at 15:59:22–15:59:54 found zero matches for the two number spellings combined. Broader searches including Kiselev and vorticity relaxation returned other problems. No PC-3972 proposal, comments or linked solution materials located.

- 2026-12-31 16:02:12Z Reviewed Kiselev–Šverák §4, Zlatoš Theorem 1.1, Dolce–Drivas Theorem 1, the disk remark of the Bahouri–Chemin steady-state paper and Burton Theorem 4.1. Level-set proximity does not give a positive-area trace. An energy-matched steady rearrangement alone overlaps Burton. The target here is to prescribe the boundary value while holding the distribution AND energy fixed. Searched Euler relaxation, rearrangement extrema and Grad–Mercier rank equations.

- 2026-12-31 16:03:19Z Checked Burton (Acta Math. 163, Theorem 4.1) against its smooth-domain hypotheses, Caffarelli–Farah–Restrepo (2504.12548, Eq. 1.1, Theorem 1.1) for plateaus in rank-dependent forcing, and Chen–Zhang (2611.11705, abstract) for recent growth results on the plane. The argument here uses odd reflection on the disk, a distributional rank identity including ties, and a measure-preserving path with prescribed starting rank. The instantaneous streamline estimate uses the torsion potential and the actual conserved energy deficit.

- 2026-12-31 16:10:00Z Checked Kiselev–Šverák Lemma 3.1 and (4.1)–(4.14), and Zlatoš §§3–4, especially (3.1)–(3.9), (4.1). The fixed wedge supplies a continuous moving side. Testing the full limit on fixed truncated quadrants gives eventual expansion at any prescribed rate if the corner integral diverges. Transport a horizontal strip backwards through a fixed time interval, then use a first exit and area preservation. Forward Hölder distortion of exponentially small distances alone would lose control of the exponent.

- 2026-12-31 16:13:38Z Drafted a localization estimate in terms of d = E(1) − E₀, the corner test with a backward first-exit argument, and an energy-continuous rank construction. For a plateau the rank integral must vanish by testing against functions of ψ and applying the Sobolev level-set property. Checking just the conditional mean of the source is insufficient. The additional difference-quotient identity recovers the pointwise rank relation. A convex primitive gives the sharp maximal-mixing endpoint.

- 2026-12-31 16:14:12Z Extended the backward argument using the uniform axis-speed bound and time integration of the truncated quadrant functional. Failure along the same unbounded time sequence bounds its empirical means for each fixed cutoff, before taking the cutoff to zero. The unconditional case uses a fixed sector lower bound.

- 2026-12-31 16:15:38Z The auxiliary check stopped because the first intended negative test for the rank CDF passed.

- 2026-12-31 16:15:46Z The original negative CDF test shifted the turning time between two traversals of the same interval. It preserved the law exactly, so the checker correctly declined to reject it. Retained it as a positive control. The invalid path now changes the time allocation across distinct target intervals.

- 2026-12-31 16:15:47Z Ran python -B -I check.py with 3.13.9. All auxiliary checks passed, including four rejected negative controls at this stage. Extended the checks with the direct disk Green function and a linear stretch example.

- 2026-12-31 16:17:03Z Ran python -B -I check.py with 3.13.9. All auxiliary checks passed, including five rejected negative controls. Output is saved verbatim with LF line endings in check_output.txt.

- 2026-12-31 16:17:48Z At 16:16:13–16:16:14 the all-state public issue searches in titles, bodies and comments returned zero for PC-3972/PC-003972 and for the three primary arXiv identifiers. Compared the plain official statement directly with the no = 3972 entry. Inspected the April 2026 correction note in Dolce–Drivas v2. The half-domain criterion uses its own convex-order argument. At 16:17:13–16:17:17 the six paper PDFs and the recent whole-plane abstract linked in the README returned HTTP 200. Reviewed the boundary ranks for discontinuous cluster laws using reflected paths and L² approximation.

- 2026-12-31 16:18:56Z Replayed the final checker and compared its entire normalized standard output. Matched check_output.txt. Reviewed signs in the odd Green function, the sector orientation, the area estimate at the first exit, the fixed-law inversion and the order of the maximal-mixing inequalities. Only the auxiliary examples were computed.

- 16:19:06 The live page was unchanged. At 16:19:20 a fresh replay matched the complete stored output. Checked the five intended files, local links, equation labels, UTF-8, whitespace and private-path patterns.
- 16:19:33 Retried the public all-state GitHub search after an anonymous search rate limit. Both PC identifiers together returned zero matches across titles, bodies and comments, with complete results. At 16:19:41 a separate search for Kiselev, disk and vorticity together returned only a torus problem (PC-732).

See [sources and locators](README.md#sources) and [proof.md](proof.md). The checks are local, with no official verdict or independent expert assessment.
