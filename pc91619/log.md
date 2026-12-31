# Methods and verification for PC-91619

Times are UTC on 2026-12-31. The proof is analytic. The computations are local cross-checks and do not constitute a Commons verdict.

## 12:44:16 to 12:45:11 UTC

Read the project instructions and used PowerShell and Python 3.13.9 with bytecode disabled to filter the shared public data at revision `6e635fd50671827c504162feebabf6f8db7d0d5e`. Select the founding problem by integer `no == 91619` and the values in the contributions `solutions` dictionary by `problem == "PC-91619"`. No accepted entry matched. The other problem collection had no such entry.

Read the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091619/) by HTTP GET at 12:45:01 UTC. It specifies expert review. Checked the [submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml) at 12:45:02 UTC. GitHub issue searches for the two number formats, 2612.48792, and unitary transposition in titles yielded only the proposal across those searches. Direct unauthenticated issue and comments API calls hit a rate limit. Used the public issue page instead.

Opened both cited preprints via web.run and retrieved their versioned HTML with Python urllib.request. The HTML responses for [Zhang, Tang and Wang](https://arxiv.org/html/2612.48792v1) at 12:45:10 and [Chen](https://arxiv.org/html/2612.48615v1) at 12:45:11 had SHA-256 values `ff12461f0dfb2198780ec0e452902840f17f307da7a6ca82e2c3b7b0df08cab0` and `e1ba723b1179ac4301781dbc7bb8f83248daae81ce3ab966cc2335d5594bcc71`, respectively. These are retrieval fingerprints. The sources are linked, not redistributed.

## 12:45:12 to 12:46:55 UTC

Checked the statement and both comments on [proposal 15874](https://github.com/OpenRSI-Foundation/physics-commons/issues/15874) with web.run and a second read of the public page at 12:46:54 UTC. They acknowledge receipt and acceptance. Searches for 2612.48615 and the problem wording also returned only the proposal. The live [record index](https://openrsi.foundation/openrsi-physics/data/records/index.json) and [graph](https://openrsi.foundation/openrsi-physics/data/records/graph.json) gave no corresponding thread.

Read the equation text in Appendices A, B, D and E of the first paper, especially Theorem 2, Proposition 7, Lemmas 8 and 10, the end of B.11 and Propositions 21 and 23. Compared the fixed-budget flow formulation in Chen, Theorems 1 and 3, Corollary 4 and Lemma 6. The first paper gives the relevant unconditional U(d) model and the exact width cost. A single atomic short sweep has a limiting cut obstruction at scale ratio four. The question is whether coherent combinations can move faster while retaining exact compensation.

## 2026-12-31T12:47:35Z

Used web.run keyword and arXiv literature searches for unitary transposition, early delivery, workspace reset and 2612.48792. No additional simultaneous solution was identified in the returned results. Search coverage can lag.

Derived a possible replacement for the single-atom stages of Proposition 23. For a finite positive superposition the two edge laws can be summed exactly by reciprocal telescoping. With log height as coordinate, the limiting edge amplitudes are opposing one-sided exponential integrals. Their squared-density difference is the derivative of the square of their sum. This reduces the desired join to bounding the energy in an interval of length below four. The finite construction must also check every small cut, the last nonzero exit and the hand-off to the fixed terminal stages.

## 2026-12-31T12:48:47Z

Checked the schedule-to-circuit alignment and endpoint in Appendix A.8, the log-coordinate identity in B.3, the two-join connectors in B.4 and the exact costs in D.2. The log-coordinate identity and the full-column pulse method are prior work. For the short stages the odds coordinates at entrance cut i and exit cut i are different (i+1 versus i). Direct reciprocal summation gives bounded kernels in log odds, which also allows a uniform perturbation estimate. A log slope with derivative proportional to minus its square minus an inverse-square parameter gives a window gap of the same order. This permits a quantitative construction instead of a diagonal limit.

## 2026-12-31T12:52:19Z

Derived the finite cut kernels and proved the window bound in Sections 2–4 of the proof. The scalar constant is e^(-4)/16. Within the active interval the log slope has derivative $-10^{-8}(\alpha^2+n^{-2})$. Rounding errors are bounded in unnormalized units. The smallest cuts use the positive contribution from the last knot, including at the final occupied exit height.

Checked the transition to the dyadic tail separately. Taking the next parameter only just above the maximum exit height does not suffice for the stated error estimates with a nonempty frozen list. Starting the dyadic tail at the next power of two above or equal to exp(6T) times the last scale pays for the correction and retains the required separation. Counted the full-prefix extension, the variable stages, the tail and the determinant complement on the same clock.

## 2026-12-31T12:53:01Z

A small floating-point screening compared sums of unit-weight limiting atoms at geometric height knots. For knots 1, 4 and 16 the sampled unnormalized minimum of G(x) minus F(x + ln r) on the overlap was about 0.0104 at r = 12 and -0.375 at r = 16. To reproduce this diagnostic use the kernels (3), log knots (0, ln 4, ln 16), and x = i/80 from integer truncation of -80 ln r through integer truncation of 80 ln 16. Only the subsequent rational checks are used as finite examples. This screening does not test the asymptotic dimension threshold.

## 2026-12-31T13:14:11Z

At 13:13:48 UTC the first standard-library rational run passed 273 triangular inversions. With M set to 4096 times scale, a three-atom ratio-12 test did not pass the physical sufficient inequality at cut 11983. This is a failure of that certificate, not an impossibility result. At 13:14:01 UTC reran with M set to 2^20 times scale as a finite test of the large-size regime. All 24575 nontrivial cuts passed. Single-atom ratio 12 and three-atom ratio 16 failed even the ideal inequality at cuts 140 and 171. A missing entrance offset and an omitted phase were both detected. The test uses exact rational arithmetic and a two-dimensional Gaussian integer example.

## 2026-12-31T13:15:39Z

Rechecked the public problem, proposal, live accepted-results list and submission template between 13:14:42 and 13:15:28 UTC. The problem and form were unchanged, the proposal still had two comments, and the [accepted-results index](https://openrsi.foundation/openrsi-physics/data/commons/results.json) had no matching problem among 6751 problem rows and 10278 results. API rate limits and unsuccessful gh 2.96.0 searches led to checking the public GitHub issue search pages by HTTP. The quoted unpadded problem number and title phrase returned only 15874, while the padded number and 2612.48792 returned no issues. These are time-limited searches.

## 2026-12-31T13:17:10Z

Ran `python -B check.py` at 13:16:27–13:16:34 UTC and saved the complete passing output in [check_output.txt](check_output.txt). In the rational finite cases, write M = m+1. An atom at z with entrance numerator A has exit numerator A(M-z)/z. For the three-atom test, take z = scale times (1, 4, 16), A = (1, 2, 4), and M = 2^20 times scale, with new scale 128 and old scale 12 times larger. This is an illustrative finite combination distinct from the asymptotic mesh. The code checks the entrance correction and the factor 1-24/m on all nontrivial cuts, and retains the earlier failed 4096 case as a negative test.

Reviewed the construction again from the endpoint back to the input, checking the adjoint-free complement on the second index, the sole occupied width, final zero-height exit, tail separation, smallest positive cuts, all clock overlaps and the two-join prefix extension. Independent calculations in the verifier use backward cell rotations for 273 arrays, 101 rational integral bounds from a Taylor series, and Weyl row-dimension ratios for four frozen-mark updates. The complement test checks one exact two-dimensional phase example. No finite sample replaces the uniform estimates in the proof.

Software used was OpenAI Codex (GPT-6.3 Astra, xhigh), web.run, PowerShell, Python 3.13.9, GitHub CLI 2.96.0 for an unsuccessful search attempt and Git 2.56.1 for local packaging. No official checker is supplied.

## 2026-12-31T13:23:38Z

At 13:21:55 UTC rechecked the local revision and opened [Denis Titov's issue 16103](https://github.com/OpenRSI-Foundation/physics-commons/issues/16103) using web.run. It had appeared at 13:19:31 UTC, after the preceding search. At 13:22:17–13:22:18 UTC retrieved his [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/b3df9b53770cca7a20291c2c52059a2a028ff195/pc-91619/proof.md) and [README](https://github.com/DTitovAI/physics-commons-research/blob/b3df9b53770cca7a20291c2c52059a2a028ff195/pc-91619/README.md) with Python urllib.request. The raw proof SHA-256 was `69bf3aeedd3d41b05e7419ab68c77311ce47e2c91aa488c622c8361249b6638a`. The public page at 13:22:51 UTC showed no comments. A new GitHub search for the problem number returned 15874 and 16103. Additional web.run searches concerned additive errors and simultaneous reset.

This supersedes the earlier priority check. Credit 16103 for the public affirmative answer and leading coefficients. Its Sections 1 and 5 already give the cube-root delivery estimate with ZTW's lower bound. Its choice of a fixed shift followed by a diagonal argument gives no corresponding cube-root total estimate. The two methods share a log-height window condition. To check whether varying the published parameters also yields the finer total bound, compare the midpoint of its linear slope ramp and the growth of the last occupied height with its chosen array size. Section 7 gives the comparison and a general finite-span inequality for this profile class.

## 2026-12-31T13:25:52Z

Added the finite-span bound by extending the two exponential tails by linear segments of length four, then applying the Dirichlet inequality. Compared the pinned linear slope at its midpoint with the new variable slope and used the support constraint to bound the log span under the earlier size law. The restricted comparison does not assert a lower bound on general circuits.

Ran `python -B check.py` again from 13:25:21 to 13:25:26 UTC. Five exact rational midpoint tests reject a linear ramp with shift 4-8/B for B equal to 256, 512, 2048, 8192 and 32768. The integral bound uses a quadratic Taylor majorant and an explicit exponential tail bound. All 89 admissible cutoff examples and the previous checks passed.

## 2026-12-31T13:26:28Z

At 13:26:06–13:26:11 UTC public issue searches for the two problem numbers returned the proposal and Titov's submission. The pinned proof was unchanged. The single [intake comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/16103#issuecomment-8255225388) confirmed expert review and contained no additional claim. The submission form was unchanged. This comparison cites a prior public submission and does not attribute an acceptance decision to the project.
