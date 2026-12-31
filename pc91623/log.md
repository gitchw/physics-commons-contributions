# PC-91623 | Methods and checks

All dates below are UTC on 2026-12-31. The result is analytical. The computations are local consistency checks. OpenAI Codex assisted with the literature review, proof and reproducibility materials. Tools included web.run (search, open and find), exec_command, PowerShell 7.7.0, curl 8.16.0, Python 3.13.9 with -B and one thread, and Git 2.56.1.windows.2.

## 12:44–12:46 | Statement and prior submissions

* At 12:44:28, read the Physics Commons instructions and checked snapshot 6e635fd50671827c504162feebabf6f8db7d0d5e. In commons_founding.json, select no = 91623. In commons_contributions.json, filter solutions.values() by problem label PC-91623. No accepted solution was listed. There was no corresponding numbered benchmark in commons.json. PC-91614 concerns finite deformations of planar regions in spacetime dimension three.
* At 12:45:04–12:45:19, curl retrieved the [official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091623/), the solution form, an all-state GitHub issue search for the quoted label and the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15882). The problem was open and marked for expert review. The only hit was the proposal. The direct comments API was rate limited. The two distinct comments in the public issue HTML matched its reported count, an intake acknowledgement and acceptance as PC-91623.
* At 12:45:54–12:46:19, inspected [Bueno et al.](https://arxiv.org/html/2604.01436v1), especially sections 2 and 3.3.2 and appendix B.1. The journal record was also checked via web.run. The records index had no match for 91623. A search of the solution snapshot for the paper identifier and related terms returned no pertinent solution.

## 12:46–12:52 | Scope and background checks

* Searched by the paper identifier, free scalar bounds, five-dimensional sphere entropy, higher-spin symmetry, Haag duality, local generators, subnets and relative entropy. The scalar bound in the source is conjectural. A strip computation would address a different question. Fixing a finite symmetry can remove correlations across two components, so a ratio obtained from such a restriction requires a separate test of duality.
* Checked [Casini et al.](https://arxiv.org/pdf/1905.10487), especially equations (3.15)–(3.17). Their recovery of full mutual information for a symmetry fixed point is prior work. Checked the scope of the [subsystem classification of Carpi and Conti](https://arxiv.org/pdf/math/0002204). The proof here avoids assuming a gauge group, finite index or a classification of superselection sectors.
* The checks distinguish the vacuum state from the product of its marginals. Equality on the additive subnet alone does not evaluate the full mutual information. The comparison uses the commutant of the shell and compatibility as the outer radius varies.

## 12:52–13:19 | Analytical checks

* Checked the precise hypotheses for geometric modular flow, restriction of modular conjugations and data processing in [3–5 of the proof](proof.md). The corresponding locators are Brunetti–Guido–Longo Theorem 2.3(ii), Hiai Theorem 6.6 with its proof and Jenčová Corollary 3.15. A web query timed out. Retrying in smaller groups retrieved the Reeh–Schlieder discussion and the Weyl commutant result at 13:12–13:13.
* At 13:13:18, the scalar stress and sphere coefficients were checked against the HTML appendix B.1, formulas (136) and (139) in that rendering. The comparison proof uses the MI itself. Its numerical specialization uses the scalar calibration supplied by PC-91623.
* At 13:14–13:17, checked the direction of each channel, the representation used for the product state, the scaling of the smeared Ward charge and the need for the vacuum term in the pair creation estimate. The proof uses no local exponentiation assumption for a cutoff translation generator.
* At 13:17–13:19, inspected Bakalov et al. on bilocal determinants and Alba–Diab on integer normalization, in particular the argument following (5.11). The determinant principle is established prior work. The finite-order test in the proof starts with the five-dimensional stress component and uses the difference of timelike Wightman boundary values. It counts stresses in the norm as well as in the vector.

## 13:19–13:21 | Reproducibility and scope

* An initial file formatting error left a literal newline escape after the Python source. The line endings were corrected. At 13:20:01, running `python -B check.py` gave the scalar ratio interval [0.31422077443081, 0.31422077443082]. The permutation tests covered orders 1 through 8. The negative controls detected the stated normalization changes, the negative norms for half-integral multiplicities through 13/2 and the distinction between two sign actions. The [saved output](check_output.txt) lists all checks.
* At 13:20:17–13:20:19, repeated the GitHub searches across all issue states for 91623, PC-091623 and ball entropy in the title. No competing solution was returned. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15882) still had the two recorded comments. This is a dated search, with no claim of exhaustive priority.
* Rechecked that the positivity witness only constrains multiplicity at finite order. The entropy comparison uses the entire stress law or equivalent vacuum subnets. The exact arithmetic and finite-dimensional examples do not certify the operator-algebra proof. No official checking program is listed.
