# Public method and verification log

All entries use UTC on 2026-12-31. This is a methods record. The AI session has not been exported.

| Time | Operation and outcome |
| --- | --- |
| 15:36–15:38 | Read the project instructions, founding entry by numeric problem number 8522, accepted solutions by problem label, the live [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-008522/), and the [solution form](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/.github/ISSUE_TEMPLATE/submit-solution.yml). Expert review applies. The supplied data snapshot was 38153a27249ce8e70b85b95fdbeb911bac08c906. No matching accepted solution was found. The solution record keyed by issue 8522 is for a different problem. |
| 15:38–15:41 | Opened the papers on triangular percolation, FK crossing lengths, continuum approximations, continuum uniqueness and planar FK crossing estimates. Reviewed the distinction between graph distance and minimum path diameter. The [README](README.md) lists versions and links. Some GitHub searches initially returned rate errors. Successful searches by the PC label, padded label and exact title found no matching proposal or submission thread, hence no comments or pinned solution documents for this problem to review. |
| 15:41–15:48 | Checked the crossing and mixing inputs, the AB roughness estimate, the FK-Ising interface result and the free-boundary formulation. Located the FK rough-boundary estimate in DMT Proposition 1.3 and the dual defect estimate in the proof of Lemma 7.8. |
| 15:49–15:54 | Wrote the scale comparison, lower-tail and normalization arguments. Localized the trial polygons to disjoint boxes to apply free comparisons under conditioning. Distinguished the measured reference space, a closed distance graph and the collection of paths with their time coordinates. |
| 15:53:59–15:54:13 | Rechecked GitHub issues in OpenRSI-Foundation/physics-commons for the quoted PC-8522, PC-008522 and Chemical-distance scaling limits queries. All three returned zero with complete search flags. The problem page matched the earlier copy. |
| 15:54–15:55 | Inspected the printed AB statements on pp. 9 and 33 and DMT p. 7. Used the existential exponent from AB (6.8). Implemented deterministic checks with no random sampling. |
| 15:55:40–15:55:42 | Ran the verifier with Python 3.13.9, single process. All tests passed. The complete output is in [check_output.txt](check_output.txt). |
| 15:56–15:57 | Checked source versions, the free-domain formulation and the marked-space compactness argument. Repeated literature searches on FK chemical distance, shortest crossings, quantile tails and CLE metric tightness. No matching earlier result was located. Priority remains subject to independent review. |
| 15:57:37–15:57:40 | Replayed the verifier and compared the entire output after line-ending normalization. It matched. |

## Scope of the checks

The finite test uses face parity to compute the region to the left of each crossing. It exhausts the 13 relevant edges in a rectangle of width two and height three, ignoring horizontal boundary edges because crossings are trimmed. It checks every compatible completion to the right of a selected prefix. Separate tests recompute distances by breadth-first search in a three-by-three vertex box and check the deterministic record-count inequality. Negative controls distinguish projected, minimum-diameter and graph distances, paths leaving a patch, attachment costs, quantile atoms and the insufficiency of a one-step comparison.

No official program is provided for this problem. No simulation, numerical exponent estimate, external expert review or proof-assistant certification was performed. The mathematical claims rest on [the proof](proof.md). Codex generated the analysis, prose and checks with AI assistance.
