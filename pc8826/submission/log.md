# Work log

- 2026-12-29T17:20:50Z — The workspace was checked and a PC-8826 handoff record was started.
- 2026-12-29T17:21:21Z — The founding snapshot and the campaign snapshot gave the same no=8826 statement. The problem fixes half-widths 0.1 in normalized boundary arclength and 0.2 in p, and has expert verification.
- 2026-12-29T17:22:39Z — Searches of the supplied contributions snapshot found no solution for problem PC-8826. Four GitHub API searches for the exact problem labels and cardioid-leak wording returned no matches. A recent-issues sweep after the snapshot was also checked.
- 2026-12-29T17:24:03Z — The official solution form was read. The source PDFs for arXiv:1208.0254v3, arXiv:1308.3081v2, and arXiv:chao-dyn/9511004 were downloaded and text-extracted for source checking.
- 2026-12-29T17:25:49Z — The published cardioid example was checked. Its Figure 13 uses \(\Delta s=0.1\), \(\Delta p=0.2\). The discussion explicitly distinguishes the physical-time true-time map from collision-count survival and warns that the cardioid collision survival is asymptotically power-law because of sliding trajectories.
- 2026-12-29T17:26:30Z — The current website record for issue 8826 was checked and found to concern PC-90798, an unrelated NLS problem.
- 2026-12-29T17:27:25Z — The cardioid symbolic-dynamics paper and its orbit table were checked. The shortest regular hyperbolic period-2 code is AB.
- 2026-12-29T17:47:34Z — The period-2 orbit was derived directly at \(\phi=\pm\pi/3\). Finite-difference differentiation of the explicit reflection map agreed with the exact one-leg matrix and gave \(DT^2\) multipliers \(4\) and \(1/4\). This numerical check was used only as a negative test of sign and coordinate errors.
- 2026-12-29T17:52:01Z — A local stable-strip argument was formulated. It keeps collision count and physical roof time separate and applies uniformly for every center \(|s_0|<0.4\).
- 2026-12-29T17:53:00Z — The included algebraic verification script was run with Python -B. It checks the exact matrix identities and the final constant. No finite-time simulation is used as evidence for the theorem.

The proof's falsifiable steps are the exact period-2 geometry, the derivative
matrix, and the local hyperbolic-strip estimate. The result deliberately does
not claim escape-rate existence or continuity.

- 2026-12-29T23:57:51Z — Review correction checked against issue #14218 and comment [u9lyfish](https://github.com/OpenRSI-Foundation/physics-commons/issues/14218#issuecomment-8200638332). The factor-of-two error is acknowledged and corrected; the multiplier 4 is assigned to the two-flight return.
- 2026-12-29T23:57:51Z — Re-derived the one-step derivative from the generating-function Hessian in physical arclength \(r\), then conjugated by \(r=4s\). The exact normalized off-diagonal entries are \(-3\sqrt3/8\) and \(-\sqrt3/2\).
- 2026-12-29T23:57:51Z — Replaced the linearized strip explanation by a nonlinear local-coordinate bootstrap. The strip has mass \(C_{\rm strip}4^{-m}\) with a constant independent of \(m\), and the two-flight roof is \(3\sqrt3+O(\delta)\).
- 2026-12-29T23:57:51Z — Replaced the floating-point check by exact arithmetic in \(\mathbb Q(\sqrt3)\), an independent two-flight time check, and a negative test for the old factor-two value.
- 2026-12-30T00:05:38Z — Corrected the finite-step induction to use the synchronized bounds |u_i| <= q^i a0 and |v_i| <= b0 4^(i-m) for 0 <= i <= j, with the finite sum through i < j+1 bounded by a0/(1-q)+4b0/3. README now links the proof, verifier, output, and replay command.
