# Work log for PC-10308

Times are UTC. This log records public methods, dependencies and checks.

## Original calculation, 29 December 2026

- 21:18:27 — Started from the integer field `no = 10308` in the founding catalogue. The record specified expert review. The earlier snapshot contained no accepted entry for this number.
- 21:25:04–21:25:15 — Retrieved the 26 December v2 of Tan, Wang and Wu, the earlier papers of Lamy and coauthors and Marconi, the Oberwolfach report and Kohn's survey. Used the primary arXiv identifier after a secondary search result gave a mismatched number. Theorem A of v2 supplies the concentration input.
- 21:29:56–21:32:11 — Retrieved the ADLM, Conti–De Lellis, Ignat–Merlet and De Lellis–Otto texts. Compared the factor $1/2$ in ADLM with the energy used in the question. The Kohn–Müller twinning model has a different constraint.
- 21:37:42–21:45:30 — Wrote the original lower-bound argument. A trigonometric simplification was inconclusive, so the jump calculation was checked by polynomial expansion modulo the two circle relations. The original verifier checks the divergence, Hessian and jump identities. It does not check that the chord criterion follows from the sequence definition.

## Normalization review, 29–30 December 2026

- 29 December, 23:52:14 — Compared the original proof with the problem and issue. The original proof took the chord restriction as a definition and used the same symbol for a set and its measure.
- 30 December, 00:03:17 — First correction added the straight-wall calculation. Its limit has BV gradient. Testing only this profile leaves a quantifier gap if the test limits must have infinite variation.
- 00:08:40 — Checked Conti–De Lellis Theorem 1, Remark 1 and the trace-preserving conclusion, De Lellis–Otto Theorem 1 and TWW Theorem A, (1.5)–(1.6).
- 00:09:32 — Read the issue and comments through public GET requests. The public tracker lists expert review.
- 00:10:50 — Separated the local energy lower bound from the concentration input. A separate weak limit for each rotation would not by itself justify the measure supremum. Equation (6) uses the same energy measure for every angle.
- 00:11:46 — Completed the disk test. A finite-site construction alone would have BV gradient. The block sizes give divergent linear variation and summable cubic cost. To check the passage to infinitely many sites, account for the gap to zero introduced by truncation and the arclength of the switching graph, then use sharp recovery only for finite truncations.
- 00:12:45 — Derived the complementary-chord bound and the separate covering estimates for positive and negative responses. Mixing the signs fails for a rotated calibration at normals a right angle apart. The circular wall is tested before sending the inner radius parameter to zero. This keeps the upper bound uniform even when the list depends on the field.
- 00:14:47 — Ran `python -B ERRATA_VERIFY.py` with Python 3.13.9 and SymPy 1.14.0. Four groups passed. The negative controls reject half the wall cost, forward rotation in the flux argument, half the bisector integral, and a bound incorrectly combining opposite extrema. Symbolic checks alone cannot establish concentration, total variation divergence, or the minimax quantifiers.
- 00:15:34 — Extracted the Markdown equations for an AMS-LaTeX syntax check and compiled them with pdfLaTeX after correcting an output argument. The revised notation defines the measure on Borel sets directly. The hosted page was outside this syntax check.
- 00:17:13 — Compared the public original proof at commit `28040b93cd5b6f1cf383929a6c1b6ba27673ce98` byte for byte with its Git blob. Rechecked the ten source copies against the retrieval hashes. The [README](README.md) links each source with its role.

The work used OpenAI GPT-6.3 Astra (xhigh) in Codex, public web and GitHub reads, PowerShell, Git, Python, PyMuPDF for source text, SymPy for algebra and pdfLaTeX for equation checks. No numerical grid or simulation is used.
