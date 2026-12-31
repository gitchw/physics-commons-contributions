# Method log

All times are UTC on 2026-12-31. Links to the papers and problem are in the [README](README.md).

## Scope and prior work

**11:18–11:21.** Used PowerShell, Python 3.13.9 with `-B`, urllib and web.run. Checked the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091589/) via urllib, [proposal #15775](https://github.com/OpenRSI-Foundation/physics-commons/issues/15775), both comments, the [solution form](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/.github/ISSUE_TEMPLATE/submit-solution.yml) and the [records index](https://openrsi.foundation/openrsi-physics/data/records/index.json). The proposal was accepted as PC-91589, with expert review. No same-problem solution appeared in the issue search or records index.

For snapshot `1742b8c182375362b1a45852ab004a17b734c633`, checked the two problem lists by number 91589 and the `solutions` dictionary of `commons_contributions.json` by problem label, including the zero-padded form. Only the Founding Collection problem matched. PC-90444 concerns distillation and PC-90454 concerns two-qubit Bell-diagonal states. Reviewed arXiv:2611.12993v3, 2611.41528, 2609.20698 and 2405.09613. The additional positive input of Song et al., Eq. (25), would require a norm cap which the upper dual can violate.

## Finding certificates

**11:21–11:25.** Searched for a uniform dual conversion in dimension nine. Used single-thread numerical exploration with NumPy 2.3.5, SciPy 1.16.3, Clarabel 0.11.1 and CVXOPT 1.3.3. A control SDP minimized an off-diagonal entry times the square root of two over real positive matrices of trace one. A rank-one matrix on the difference of the first two basis vectors attains the elementary minimum of minus one over the square root of two. Clarabel returned InsufficientProgress in local tests with sizes 12 through 16, so we discarded those results. With CVXOPT a restricted search combining H and E failed near three equal Schmidt coefficients of 0.82. Keeping H and E separate and using B as well as Q gave a positive candidate margin there. A failed map search is inconclusive about the original SDPs.

**11:25–11:29.** Used diagonal-unitary symmetry and swap averaging to reduce the map search. For each map from an input to the output, group elementary matrices by output phase minus input phase. The phase indices for H and E are differences of local indices in the standard torus basis. For Q, B, S and the output they are sums. Split the 15-coordinate blocks using swap parity and restrict 12-coordinate blocks to the sum of two subblocks of size 11. Fixing the weight of E at one half gave some unsuccessful boxes. Varying both weights improved coverage.

**11:29:54–11:31:41.** Used the resulting layout and a quadratic certificate on each box. To reproduce the search formulation, treat the Gram matrices and nonnegative polynomial weights in [Section 3](proof.md) as variables. Impose exact matching on the variable part and maximize a common constant remainder on the nine diagonal polynomials, subject to the spectral cap and weight order. The box endpoints and layout are supplied in [certificate.json](certificate.json). Solved the dual moment formulation with Clarabel using QDLDL and one thread. The four exploratory batches used `python -B gen.py 0` through `python -B gen.py 3`, followed by `python -B pack.py`. Rounded Gram factors on a grid of spacing $10^{-10}$ and weights on a grid of spacing $10^{-20}$. Kept the resulting 18 witnesses, each with 92 map blocks. The development scripts and numerical solvers are unnecessary for verification. All claims use the supplied rational data.

## Verification

**11:32:45–11:32:46.** Ran `python -B -I check.py`. All 18 boxes passed. After accounting for coefficient errors the lower bound was at least $118271/10^9$ throughout the finite region. All five corrupted inputs were rejected.

**11:33–11:34:12.** Rechecked the exact hypotheses of Song et al., Lemma 3 and the cost bounds of Lami et al., Eq. (24), using web.run. A separately written local Python implementation evaluated the maps on partially transposed matrix units, recovered the scalar quadratic coefficients by polarization and checked the rectangle area with pairwise disjoint interiors. It reproduced every reported margin rounded down to nine decimal places. Both implementations were developed within the same Codex session.

**11:34–11:37.** Revisited the official listing, repeated the literature search and checked the issue search using [the unpadded label](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-91589%22), [the padded label](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-091589%22) and title terms. Used public GitHub HTML after the API returned a rate limit. Only the proposal matched this question. This is a dated search result. Replayed the packaged checker and captured [check_output.txt](check_output.txt).
