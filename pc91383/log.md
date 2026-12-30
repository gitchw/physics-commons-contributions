# Research log for PC-91383

Times are UTC. This is a record of public methods and checks, not an agent transcript.

### 2026-12-30T02:22:17Z

The workspace instructions were read at 2026-12-30T02:18:23Z. Used PowerShell and Python (`python -B -`, JSON from the official snapshot c8363062a32ff7132e354b8bd31f252edeb681d0) to match the integer 91383 and filter solution records by the literal problem label. One Founding entry, no matching solution or separate benchmark problem. Read the public single-problem page, the GitHub issue form and proposal #13558. REST search across title, body and comments returned just #13558 for "PC-91383". Direct issue API reads were rate limited. Both comments were visible in the public HTML and concerned intake and acceptance of the problem. No checker or special source restriction appeared.

Checked Miura's 2023 article and Problem 4.2 in both versions of his survey. Searched for odd multiplicity, clamped elasticae, closed loops and the Li–Yau inequality. The sharp free-arc bound by itself loses the lifted turn. The approach under study uses a weighted variation bound on the whole range of tangent angles, then a separate comparison of signed turns. The circle test from #13558 must also be beaten.

### 2026-12-30T02:23:35Z

For half-range a of a lifted tangent angle, used the weight sqrt(1 + lambda cos(theta)) in coordinates centered on the range. Cauchy–Schwarz uses the positional closure constraint. A path visiting both extrema pays twice the range integral minus at most the centered endpoint interval. For small turns the equality path includes two reversals. For large turns the weight instead has to be optimized on a monotone path. The sign of the closure moment separates the two cases.

Checked the free-turn bracket by rational partial sums with Python fractions. Eight nonconstant terms gave a lower bound above 0.16 at m = 3/4 and an upper bound below -0.02 at 17/20. Examined the inverse slope numerically using scipy.integrate.quad and scipy.optimize.brentq after a square-root substitution. For three visits the all-positive and mixed patterns gave estimated excesses over three free-arc costs of 0.164 and 0.377 in square-root energy. These are exploratory only. The comparison can instead use monotone rectangles and integer arithmetic.

### 2026-12-30T02:24:41Z

The sharper literature check located Miura's 2023 Lemmas 3.10 and 3.11 for the same angle bracket and the proof of Proposition 3.9 for irrationality. These established facts suffice for the general proof. Miura–Yoshizawa and Gruen–Miura treat equality for varying exponents and the latter also prove strict gaps in nonattainment cases. No formula for the odd planar quadratic minimum was located. Derived a finite list by sorting the signs of lifted turns and varying the total winding. A curvature-derivative jump at like signs identifies the multiple point. An inverse-function expansion also yields an asymptotic for the gap.

### 2026-12-30T02:25:29Z

Ran `python -B verify.py` with 1,024 monotone rectangles per integral, rational arithmetic and integer square roots. All nine inverse-slope brackets passed. Three turns of the same sign have total excess below 237/1000, whereas the mixed three-turn branch has excess above 53/200. The outer slopes of magnitude 1/2 give single-arc excesses above 29/250 and 27/250 respectively. Three deliberately incorrect input rows were rejected. The general classification can be proved without these finite tests.

### 2026-12-30T02:27:51Z

Recorded the analytic proof through the cycle comparison. Checked the case when a monotone-arc weight would be imaginary on part of a competitor's angular range. Using the weight vanishing at the actual extrema there gives a strict bound. Constant weight covers ranges at least a full turn. The proof also tests waiting at zero curvature, non-monotone competitors, the signed curvature at joins and possible second cutting points.

### 2026-12-30T02:44:14Z

Completed the mismatch expansion and the rational comparison section. The expansion uses uniform errors for the winning entry and for a least-mismatch trial, without a nearest-mismatch assumption for the exact answer. Rechecked the sign of each supporting line in the mixed branch.

### 2026-12-30T02:45:12Z

Repeated public GitHub searches for the exact and padded problem identifiers and the Miura/elastica combination. Only the original proposal was found for this problem, with the same two comments. Ran `python -B examples.py` with Python 3.13.9 and SciPy 1.16.3. Direct ODE integration, separate from quadrature inversion, checked position return, outgoing angle and curvature, energy, total length and signed closure. All ten sample odd multiplicities from 3 through 101 passed at the stated tolerance. The first energy estimate was 258.233868. The sample table is not a certificate of the printed digits or of branch winners beyond the separate exact three-visit comparison.

### 2026-12-30T02:46:41Z

Replayed both scripts and the selected-input example `python -B examples.py 3 5 11`. Saved the full default outputs in check_output.txt. Compared the stated scope with the official problem and checked the references and limitations. No official machine-checking verdict is claimed.

### 2026-12-30T02:47:15Z

A packaging check flagged missing final line feeds in four text files. Normalized the file endings and repeated both default commands. Their combined output matched check_output.txt exactly.
