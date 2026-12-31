# Methods and checks

All times are UTC on 2026-12-31. The public catalogue, primary sources and finite tests below concern [Physics Commons PC-15846](https://openrsi.foundation/openrsi-physics/commons/p/PC-015846/). This is an expert-review problem.

## Sources and scope

| Time | Operation and finding |
| --- | --- |
| 11:45:03–11:45:18 | Read the project instructions with PowerShell. Python 3.13.9 with `-B` selected number 15846 in `commons_founding.json`, checked `commons.json` and filtered the values of `commons_contributions.json` under `solutions` by problem. Snapshot `1742b8c182375362b1a45852ab004a17b734c633` contained no accepted match. |
| 11:45:46–11:45:48 | Python `urllib.request` read the public statement, GitHub issue search and [solution form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml). The live statement agreed with the snapshot. |
| 11:45–11:48 | Web search and PDF text inspection with `web.run` located [Question 17](https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf#page=6), the [dimension-six result](https://webusers.imj-prg.fr/~bassam.fayad/FMS_Yoccoz.pdf) and the [Wang–Yu–Zhou preprint](https://arxiv.org/abs/2612.39671v2). Checked Theorems A–C, Table 1 and the conjugacy setup in Sections 2–5. Mixing is prior work. Neither visits along a subsequence nor area mixing guarantees a convergent orbit. |
| 11:48:10–11:48:47 | The [records index](https://openrsi.foundation/openrsi-physics/data/records/index.json) and GitHub searches for PC-015846 and 2612.39671 gave no matching thread. A broader search led to [issue 14055](https://github.com/OpenRSI-Foundation/physics-commons/issues/14055). After an API rate limit, its public HTML supplied the proposal and three distinct comments. It concerns PC-15847. |
| 12:04:30–12:04:44 | Read the adjacent submission's pinned [README](https://github.com/hmyuuu/OP/blob/cc5d8b3/problems/pc-015847-real-analytic-hamiltonian-flows-nonresonant-orbit/README.md) and [proof](https://github.com/hmyuuu/OP/blob/cc5d8b3/problems/pc-015847-real-analytic-hamiltonian-flows-nonresonant-orbit/proof.md), focusing on the individual time estimate, recurrence and the return-map statement. |
| 12:04–12:07 | Checked [analytic rigidity](https://webusers.imj-prg.fr/~bassam.fayad/AFLXZ_revised.pdf#page=5), [analytic transitivity](https://arxiv.org/pdf/2402.15303) and [fixed-angle smooth approximation](https://arxiv.org/pdf/math/0502067) using `web.run`. Analytic local rigidity for disk pseudo-rotations has a narrower scope than the smooth surface question. |
| 12:10:00–12:10:02 | Rechecked the problem page and both PC-15846 and PC-015846 in public GitHub issue search across states. Neither query found an issue. No same-problem proposal, comments or pinned solution were identified. |
| 12:11:42 | A further literature search combined irrational elliptic points, convergence, Banach proximity, Hausdorff dimension and pseudo-rotations. No match for the combined theorem was identified. These searches cannot guarantee priority. |

## Mathematical checks

- At 12:09 the first proof used a cap nested inside the preceding identity region. A large height forces entry into a narrow angular sector. Summing the two conjugacy tails gives an error at most $4\eta_j/(3q_j)$ independent of elapsed time. Recurrence prevents upgrading the estimate to convergence in ordinary time.
- At 12:11–12:13 a second derivation used the uniform limit of the inverse angular coordinates off the poles. Subtracting the endpoint phases gives the bound $10\eta_j/3$ for two high endpoints and recovers $3\eta_j$ for the marked family. This extends the conclusion to compact subsets away from the pole. For the size estimate, checking only the construction scales would leave gaps. Section 4 bounds arbitrary intermediate intervals as well.
- At 12:22 the support condition also identified the full statistical basin. Outside a nested disk the map stabilizes at that finite stage, leaving invariant circles and the opposite pole. The angular factor directly excludes extra periodic points.
- This is a mathematical self-check using two derivations. There has been no external referee assessment or formal proof verification.

## Reproduction

PowerShell ran `python -B verify.py` with single-thread settings, using Python 3.13.9. The initial arithmetic run at 12:11:18 covered 630 scale tests, 5,292 phase tests, 31,290 qualifying signed windows and ten negative controls. At 12:11:57 an independent enumeration used the actual child counts for 41,040 comparisons and a rational grid of 4,036 phases. Both methods are included in the final script. At 12:13:24–12:13:32 the combined run passed and rejected all ten deliberately broken cases. Its stdout is in [check_output.txt](check_output.txt).

All test grids are finite rational fixtures. They check local formulae, endpoint constants and counting estimates. They do not simulate the limiting map, certify irrationality or replace the proof. Git 2.56.1.windows.2 was used for local packaging.

Codex assisted with source retrieval, construction, writing and checking. The requested model setting was GPT-6.3 Astra with xhigh reasoning. The precise runtime setting and cost were not independently verified.
