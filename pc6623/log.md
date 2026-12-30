# Work log for PC-6623

All timestamps are UTC. The original version is [594be450](https://github.com/gitchw/physics-commons-contributions/tree/594be450e39366a301146c8c41158a354b8fb766/pc6623).

## Original work

- 2026-12-29 21:52:21 — Checked the problem statement, expert verification designation and earlier submissions. The problem uses the one-point compactification.
- 2026-12-29 21:55:42 — Examined short sign patterns at $b=-q$, $a=1+q$. A period-three collision gives the polynomial $q^2+3q-1$. The known two-cycle family alone does not classify recurrence.
- 2026-12-29 22:00:00 — Combined a negative-run bound with quadratic dissipation for nonnegative $a$. Examined the response of the stable linear recurrence for negative $a$.
- 2026-12-29 22:02:53 — Compared the period-three calculation with the parameter domain of Theorem 3.14 of [Boroński et al.](https://arxiv.org/abs/2612.30494v1).
- 2026-12-29 22:27:39 — Withdrew an attempted converse during drafting. The original theorem display nevertheless retained a two-way implication in error.
- 2026-12-29 23:52:31 — The original algebra check passed, but it skipped singular return equations and tested the negative control in scalar form only. It could not detect the erroneous planar lag in the README.

## Correction and checks

- 2026-12-30 02:15:22 — Compared the five original file identifiers with the public tree linked from [#14393](https://github.com/OpenRSI-Foundation/physics-commons/issues/14393). The issue's Result stated the forward implication. The proof overstated it.
- 2026-12-30 02:17:53 — Checked versioned arXiv metadata against the relevant theorem statements and parameter conventions. Checked Corollary 7 of Liz, Ivanov and Ferreiro against the original article. The [references](README.md#relation-to-earlier-work) identify which earlier results overlap.
- 2026-12-30 02:20:06 — Restricted the theorem to the proved sufficient condition. Expanded the induction, classified the equality cases and supplied a direct compact-space entropy argument.
- 2026-12-30 02:22:17 — Ran `python -B verify.py`. The algebra checks and all signed return systems passed, including 13 singular systems. The negative control rejects the original initial state and verifies the corrected cycle in both coordinates.
- 2026-12-30 02:23:35 — Cross-checked the length 1 to 9 sample by rational elimination of the cyclic equations $x_{i+1}+a s_i x_i+q x_{i-1}=1$ with indices modulo the word length and $s_i x_i\ge0$. For $q=3/10$ and $a=13/10$, the 1,009 nonsingular systems split into 952 inadmissible words, 52 endpoint words and 5 midpoint words. There were 9 inconsistent systems and 4 segment families.

## What could fail

A recurrent point outside the table would refute the classification. Failure of the run-entry estimates or of the geometric coefficient bound would invalidate the induction, while an error in the sign of the quadratic correction could allow additional equality cases. A tail bound reaching one would invalidate the negative-part contraction argument. The checks in [verify.py](verify.py) target these algebraic steps. Finite enumeration cannot rule out arbitrarily long or nonperiodic recurrence. The proof supplies that step.

The original submission recorded OpenAI GPT-6.3 Astra (xhigh) in Codex. The checks use Python with SymPy and rational arithmetic. Source and revision checks used read-only GitHub requests, web search, arXiv, PDF text extraction, PowerShell and Git.
