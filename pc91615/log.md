# Method log for PC-91615

All times are UTC on 2026-12-31. This log records public sources, reproducible operations and results. Codex assisted with literature review, mathematical work, code and writing. The requested model configuration was GPT-6.3 Astra with xhigh reasoning effort. The exact serving configuration and cost were not independently verified.

## Source checks

**12:11–12:13.** PowerShell 7.7.0 read the project instructions. Python 3.13.9 with json checked snapshot `45c30d8a337466a2f23994fb78c3929219b220d4`. The founding record numbered 91615 specifies expert review. No solution entry matched that number. The task is the full signed-sum maximization over five vectors of possibly different lengths. There is no official verifier.

Python urllib.request and Beautiful Soup 4.13.5 retrieved the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091615/). The public GitHub issue-detail API was rate-limited. Web search and page reading with web.run covered the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15869) and both comments, [intake](https://github.com/OpenRSI-Foundation/physics-commons/issues/15869#issuecomment-8250084581) and [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/15869#issuecomment-8250911510). GitHub issue search found only the proposal for the short label. The [submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml) was read via its raw file.

**12:12–12:15.** Checked [Nechita and Laurent, arXiv:2612.36545v1](https://arxiv.org/abs/2612.36545v1), particularly Proposition 2.3, Corollary 2.8 and Section 6. The paper gives bounds and a numerical five-setting candidate. The background search included [Bavaresco et al.](https://arxiv.org/abs/1704.02994) and the [Nechita–Laurent conjectures](https://github.com/inechita/maximally-incompatible-dichotomic-qubit-measurements#conjectures).

A public review of the adjacent [seven-setting result](https://github.com/OpenRSI-Foundation/physics-commons/issues/11449) pointed to [Maley's paper](https://doi.org/10.5281/zenodo.25576216). The Zenodo metadata and file were read via urllib.request. The PDF matched the record checksum, with SHA-256 `9fa4d5ac6898637b5dbca718bfd3996b712084286c26fea80db7200859a0437b`. Text extraction used pypdf 6.21.4. Checked Theorem 1.1, the active-cut argument in Section 3 and the five-setting analysis in Section 5. The value, orbit and a symmetric parent predate this work. The [Lean companion](https://github.com/somamaley-ux/qubit-five-setting-threshold-lean) documents the vector optimum and orbit. Its README and audit statements were inspected. No Lean build was run.

## Derivation and checks

**12:21–12:23.** NumPy 2.3.5, SciPy 1.16.3 and SymPy 1.14.0 were used for exploratory calculations. Form the contact-gradient matrix A at the algebraic point and take a null-space basis. The constrained inverse on this space suggested seven positive spherical curvatures. Enumeration of triples of saturated coordinates in the sign kernel gave 18 vertices with 12 positive labels at the minimizing tuple. An exploratory perturbation of masses gave 20 vertices with 13 labels. Such a perturbation alone does not establish realizability by spin axes. Section 6 proves local realizability by the differential rank test. The background search included [Skrzypczyk et al.](https://arxiv.org/abs/1908.10085) on deterministic and probabilistic parents.

**12:23–12:26.** The local count at each tuple's critical visibility did not settle the common-visibility question. To test that stronger statement, normalize perturbations of columns 1 and 5 in the third and negative second coordinate directions. Solving the linearized equations with each of the three prescribed shifts in Section 5 gave margins near 0.388, 0.116 and 0.188. Section 5 bounds the remainders and the effect of stochastic responses. A separate exploration with a three-column orthogonal dual showed that extra directions can be attained strictly inside the response set. This led to the dimension argument of Section 3.

**12:27–12:32.** Python integer interval checks validated the sign gaps, rank inequalities, three margins and curvature intervals. The support enumeration found 56 minimal positive dependencies. The proof separates the global contact count for a given linear functional from the extremizer classification. It also distinguishes the count before and after classical splitting. All three invalid controls failed as required.

**12:33–12:35.** A separate numerical implementation with mpmath 1.3.0 at 70 decimal digits used column-major coordinates and solved the 23-dimensional bordered system directly. An initial QR solve for the pair masses encountered a zero division. Solving the normal equations and checking the original residual below $10^{-60}$ recovered the masses. The three margins were approximately 0.3882509914, 0.1162474083 and 0.1875816677. Vertex enumeration again found 18 vertices, all with 12 labels. SymPy expanded the transformed polynomial. For the vector deficit, projecting onto a QR basis of the active tangent gave four positive eigenvalues near 0.48311073, 0.61287713, 0.68131808 and 1.59128837. The interval verifier instead uses bordered inertia to certify these bins. Only the interval enclosures are used in the proof.

**12:34–12:36.** Checked the [public records index](https://openrsi.foundation/openrsi-physics/data/records/index.json), proposal comments, current form and issue searches again. The supplied snapshot had 10,278 solution records and none for this problem. Searches for PC-91615 and PC-091615 returned only the proposal and no matches respectively. These are dated checks, not an exhaustive priority guarantee.

**12:36.** Ran the following foreground commands, with numerical thread counts set to one.

```sh
python -B -I verify.py
python -B -I -O verify.py
```

Both succeeded with identical output in [check_output.txt](check_output.txt). The [verifier](verify.py) uses only the standard library. The [proof](proof.md) states which identities are analytical, which checks are finite and which prior result is assumed.

**12:37–12:38.** Checked the Markdown files for paired display and inline math delimiters, balanced braces and local link targets. Corrected single dollar signs surrounding five display equations in Section 6.1 and repeated the checks. The checks did not render TeX.
