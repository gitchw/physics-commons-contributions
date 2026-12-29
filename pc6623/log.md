# Work log

All times are UTC.

- 2026-12-29 21:50:47 — Confirmed the task record for PC-6623 in both supplied snapshots. The statement uses the Lozi map on the one-point compactification and has expert verification. No task-specific checker or source restriction is present.
- 2026-12-29 21:51:59 — Queried the current public GitHub repository with GET requests for all-state issues and recent updates. No same-problem Lozi solution issue was found.
- 2026-12-29 21:52:21 — Read the fixed versions of Yildiz, Misiurewicz–Štimac, Kvaternik, Arai–Ishii, and related Lozi sources. The existing literature provides zero-entropy regions and algebraic homoclinic boundaries but leaves the full zero-entropy locus open.
- 2026-12-29 21:55:42 — Derived the negative-b recurrence x_(n+1)=1-a|x_n|-q x_(n-1). Symbolic algebra identified the endpoint q_0^2+3q_0=1 from the sharp excursion margin and the extra endpoint period-three orbit.
- 2026-12-29 22:04:17 — Wrote the analytic proof. The negative-excursion estimate gives a compact recurrent set, and the quadratic identity forces recurrence to the fixed point, the period-two segment, and the stated endpoint orbit.
- 2026-12-29 22:27:39 — Removed an initially explored positive-entropy argument after an independent check found that its local cut-count bound was not justified. The public result makes no positive-entropy or full-boundary claim.
- 2026-12-29 23:52:31 — Rebuilt the exact verifier. It checks the dissipation identity, endpoint orbit, inverse conjugacy, finite sign-word returns at q=3/10, and the q=1/3 negative control. All checks passed.
- 2026-12-29 23:53:12 — Ran Python bytecode compilation and diff whitespace checks successfully.

## Falsification targets

The main theorem would fail if a recurrent orbit existed in the claimed zero-side ranges outside the classified sets, if the negative-run bound did not close at q_0, or if the inverse-conjugacy parameter transformation changed entropy. The verifier targets these algebraic steps and the first finite sign-word cases. It is not a proof of the infinite recurrence induction.
