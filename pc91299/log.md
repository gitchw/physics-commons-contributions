# Work record for PC-91299

Times are UTC. This is a technical summary of the six-ion work. The [source list](README.md#prior-work-and-sources) identifies the earlier contributions.

## 2026-12-29

- **16:51:27** Checked the problem number and expert-review designation against the public catalogue. The question fixes a degenerate transverse Hessian while allowing the axial coordinates to vary.
- **16:56:21** Compared the proposal and the three related solution threads with their pinned notes. The six-site support in #13938 is a window in a long-chain argument. Its allocated quadratic form and unit gaps differ from those of the six-ion trap. Read the public materials without executing third-party code.
- **16:56:21** Newton iteration for the axial equilibrium at stiffness 0.4 gave a top eigenvalue near 3.45314186 and a gap near 0.950365. A numerical projection away from the squared differences of the top mode retained about 0.373 of the axial quadratic form in the least favorable direction. This suggested a local support that preserves the eigenvalue constraint to first order.
- **16:58:18** A single-mode proposal gave poor bounds for several short gaps at once. A trial using projected updates of a transverse Gram matrix and a point inside the axial box visited 40,625 nodes. Its stopping tests used floating point, so it supplied no proof.
- **17:16:30** The exploratory comparisons were left uncertified. Neither a mode calculation nor a numerical cover could exclude every competing configuration.

## 2026-12-30

- **00:08:40** Rechecked the catalogue and prior results. A separate attempt that minimized a scalar support independently on every edge used twice the desired stiffness. Returned to matrix supports for the true threshold.
- **00:10:22** Computed high-precision proposals for the equilibrium, eigenvector and a solution of the projection normal equations. The displayed rational vectors are verified by residuals. A failure of the rank-one shifted spectral test would invalidate the mode enclosure. The local argument reserves quadratic spectral slack to cover off-diagonal mixing.
- **00:11:33** Ran `python -B build.py` with projected proposals at every level. The new tree passed exact arithmetic with 6,531 nodes, 3,259 supported leaves and 7 local leaves. This replaces the exploratory tree. The smallest supported excess over the rational upper bound exceeded $8.65\cdot10^{-12}$.
- **00:12:45** Ran `python -B negative.py` and `python -I -B audit.py`. Omitting the final leaf tests coverage. A spurious local tag tests neighborhood inclusion. Excess curvature tests transverse stability, while very small tangents pass the spectral condition but fail the scalar energy comparison. A second implementation using centered determinants and all 104,288 corner values would detect mistakes in the elimination or in grouping the gap coefficients.
- **00:15:04** Retained the exact support remainder to obtain a uniform quantitative bound. If axial strain is small relative to the transverse second moment, some pair must stretch. Checked the scalar constants and enforced the $8\cdot10^{-12}$ margin in both traversals.
- **00:15:56** Regenerated the tree in a separate directory. Its compressed bytes matched the supplied file. Ran the three commands in the README on the rebuilt certificate. The proof uses only integer and rational tests plus the analytic reductions.
- **00:17:15** Repeated the all-state GitHub search for PC-91299, including comments, and checked recent updates. The four threads were #11850, #13049, #13678 and #13938. The review on #13938 also describes a large-chain extension. Checked the official problem page and the solution form.

## Tools and limits

OpenAI GPT-6.3 Astra (xhigh) in OpenAI Codex assisted with mathematical development, programming, verification and writing. PowerShell, CPython 3.13.9, NumPy 2.3.5, SciPy, mpmath, SymPy, public web search, read-only HTTP requests, HTML parsing and Git were used during investigation or packaging. Only the optional tree generator requires NumPy. Both verification paths were written in the same project and do not constitute external review. The proof concerns six ions only.
