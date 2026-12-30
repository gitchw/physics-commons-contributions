# Work log

All times are UTC.

- 2026-12-29T17:14:13Z. Verified the workspace path and created the permitted PC-10091 research and control directories with process-local cache paths.
- 2026-12-29T17:15:34Z. Read the official founding snapshot and exact statement for PC-10091. The problem is open, expert-reviewed, and has no official checker.
- 2026-12-29T17:19:03Z. Searched the local contribution snapshot and current public issue index for PC-10091, PC-010091, and the 2611.05315 title. No earlier PC-10091 solution was found. Read the adjacent PC-10092 issue #10671 because it directly concerns the same distance width. It is a separate result and is not used in the proof below.
- 2026-12-29T17:21:04Z. Downloaded and read arXiv:2611.05315v1. Checked the definition of \(W_d\), the no-stable-geodesic sweepout lemma, and Theorem C. The original paper leaves the rotationally symmetric case without its own sharp theorem.
- 2026-12-29T17:24:13Z. Read arXiv:2503.12477v2, arXiv:1808.06995v1, and arXiv:2607.12979v2. The first supplies the critical-pair framework, the second supplies the sharp systolic bound for embedded spheres of revolution, and the third supplies Zoll rigidity for equality \(w_B=2W_d\).
- 2026-12-29T17:36:16Z. Established the partial theorem by applying the distance-width sweepout lemma to a shortest closed geodesic and then applying the rotational systolic inequality. Equality forces Zoll and then constant curvature through Theorem E.
- 2026-12-29T17:43:10Z. Recorded the stability-convention limitation. No numerical computation or checker is needed.
- 2026-12-29T18:21:23Z. Strengthened the equality paragraph so the equality assumption explicitly yields W_d = ell_min/2 before invoking Zoll rigidity. Added the direct antipodal-pair lower bound for the round sphere, rather than identifying width with diameter.
- 2026-12-30T00:10:18Z. Checked [u9lyfish's review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14126#issuecomment-8199685383) against the pinned proof and source texts. Corrected the ABHS title and the source of the antipodal estimate (MR26, p. 13). The revised proof uses the orbit from ABHS §5 instead of invoking MR26 on an arbitrary shortest geodesic. Checked both signs in Lemma 4.1 and the zero-parameter meridian separately. Multiple turns or a longitude reversal would invalidate the simplicity test. The winding identity and the nonzero Clairaut constant exclude both for the selected nonmeridional return orbit. Checked the Zoll case against ABHS Lemmas 2.2 and 4.7 and AMM pp. 5–6.
