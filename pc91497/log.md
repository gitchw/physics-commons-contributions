# PC-91497 · Public research and verification record

All times below are UTC on 2026-12-31. This is a method log. The mathematical argument is in [proof.md](proof.md).

## Public inputs

* 15:20:32–15:21:22. Checked project instructions and the founding collection by problem number 91497, then the accepted solutions by problem label at snapshot 38153a27249ce8e70b85b95fdbeb911bac08c906. The [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091497/) specified expert review and listed one accepted result. GitHub REST requests were rate limited, so the issue pages and public raw files were used.
* 15:21:36–15:22:09. Read [#14433](https://github.com/OpenRSI-Foundation/physics-commons/issues/14433), [#15296](https://github.com/OpenRSI-Foundation/physics-commons/issues/15296), two comments each, the proposal's [fixed text](https://github.com/DelicateNorman/long-run-echo-spread/blob/22d26e850bad68a74b16c15dc87d0a2b7254f310/proof.md) including its appendix, and [Xie's fixed materials](https://github.com/zqxie77/physics-commons/tree/0872291187b2cbcd11d75574accb3410dde6b58e/solutions/zqxie77/PC-91497). The proof, README, log, two scripts and replay output matched the six corresponding SHA-256 entries. The previous scripts were read, not executed.
* 15:22:29–15:23:49. GitHub all-state searches for the short number, padded number and “long-run echo” returned 2, 0 and 2 issues. Checked [PCR-15296](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15296/), the two-flight comparison records #9686, #12474 and #14422 for PC-90951, and their pinned documents. In particular [#9686's proof](https://github.com/DelicateNorman/pc-90951/blob/1ccfa6c8dd842327b0f11cff06c761eedda149ea/submission/proof.md) treats a different statistic. Searches by topic and the background abstracts [Comets et al.](https://arxiv.org/abs/math/0612799) and [Hanyu](https://arxiv.org/abs/2610.21826) did not identify a finite-cut long-run bound. These searches are not exhaustive.

## Geometry and correction

* 15:24:08–15:25:33. Exploratory Python quadrature used 50-point Gauss rules in squared disk radius, squared cosine and azimuth. A direct loss bound was poor for deep cuts. Averaging the term odd in direction against cosine weight gave the integral J of Section 3. Compared secants and tangents and simplified rational expressions symbolically.
* 15:25:51–15:30:21. Used projection onto reversal-invariant functions for several cuts. Tested subdivisions in the angular integrals and estimated a radial surface pairing off the rims. These calculations led to a preliminary bound that failed the direct ray test below.
* 15:34:33–15:34:52. A first replay passed the algebra checks but failed the ray comparison at t = 1/2. The finer midpoint grid gave N about 0.238916, above the preliminary bound of 0.172. At the central disk the difference of the square roots vanishes, yet the two forward lengths differ by −2v. The preliminary estimate omitted that linear term. A separate reading also flagged it. The dependent numerical constants and the claim for arbitrary directions at depth 1/5 were withdrawn.
* 15:35:13–15:37:11. Replaced that step with the full signed difference and the Lipschitz estimate in (6). Combined the optimized length trial from the proposal with a quadratic improvement to the secant in (9). Symbolic expansion gave a degree-ten numerator after removing the factor (1−t)². Its smallest Bernstein coefficient was 4722. A common plane cutoff handles opposite normals. Eight angular panels give a separate certificate for unrestricted orientations at depths up to 1/50.
* 15:39:00–15:40:19. Revised the transfer to control the cross term for smooth approximations. Rescaled arbitrary approaching bodies into the unit ball before using J. The new exact checks and direct Cartesian tests at negative, zero and positive offsets passed.

## Final checks

* 15:40:40–15:41:41. Reopened the official page, both issue threads, the solution form and three pinned proof links. Repeated number and topic searches. No change to the visible result list, comments or form was observed.
* 15:42:19–15:42:24. Ran the final author tests with single-threaded Python 3.13.9 using the command below. This included 120 signed mirror comparisons by bisection, 49 two-ended chords between perpendicular disks, a finite-chain covariance check, negative controls and six axisymmetric ray diagnostics at 24 and 48 nodes per variable. All checks passed. Output is in [check_output.txt](check_output.txt).

      python -B verify.py

Only the final verifier is needed. It uses the Python standard library and regenerates the rational checks independently of exploratory quadrature and symbolic algebra. The finite chain is a test of the normalization. The ray diagnostics concern the geometric moments of reference shapes. Neither supplies an official verdict or proves the continuity argument.
