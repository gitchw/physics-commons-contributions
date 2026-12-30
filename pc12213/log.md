# Work log

- 2026-12-29 UTC. Read the official PC-12213 record from the supplied snapshot and the current problem page. The authoritative model is two-dimensional finite-depth irrotational Euler flow with gravity and zero surface tension. It is marked expert review and has no official checker.
- 2026-12-29 UTC. Opened arXiv:2109.09208 v1, especially sections 5.2, 5.6 and 5.7. The survey states that large solitary waves can be constructed as broadening limits of periodic waves and lists the prescribed-wave question as open.
- 2026-12-29 UTC. Opened Kozlov–Kuznetsov, DOI 10.1007/s00205-009-0279-9, including Theorem 2.2 and Corollary 2.3. This gives a near-critical approximation result, which is a settled special regime.
- 2026-12-29 UTC. Opened Haziot–Wheeler, arXiv:2110.04901 v1, including the irrotational specialization of sections 2, 5 and 7. Theorem 7.1(iii) gives invertibility on the small-amplitude branch, while Theorem 7.8 gives global continuation without asserting invertibility at every point.
- 2026-12-29 UTC. Opened Kozlov–Lokharu–Wheeler, arXiv:2001.10447 v1, for the finite-depth supercritical and monotonicity conditions. Opened Chen–Walsh–Wheeler, arXiv:1907.04370 v1, for the linearization/reduction mechanism used by Haziot–Wheeler.
- 2026-12-29 UTC. Formulated and checked the regular-target theorem. Periodization of an exponentially decaying conformal profile has exponentially small nonlinear residual. A contradiction argument using tail barriers and local Schauder estimates yields a uniform inverse for the periodic linearization when the even line linearization is invertible. The periodic implicit-function theorem then gives the convergent periodic waves.
- 2026-12-29 UTC. Added the physical normalization argument for mean depth and bed-current convention. Included a scalar perturbation example. The correction below narrows its interpretation to a fixed-parameter illustration.

No KdV, deep-water, shallow-water, or unverified numerical approximation was used. No official checker exists for this expert-review problem.

## Correction review, UTC

- 2026-12-29 23:50–2026-12-30 00:04. Compared the [pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/9277e463b022ee0104e4c1ce3673cead5e798dab/pc12213/proof.md) with [u9lyfish's review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14252#issuecomment-8201815726) and the conformal equations of Haziot and Wheeler. Checked the separate reference to Ramadan and Walsh, (3.22) and Lemma 3.6. The correction retains the regular-target scope.
- 2026-12-30 00:07–00:09. Rechecked physical units. In the flat strip the relative horizontal velocity must be minus the solitary speed for every depth. An extra depth factor in the gradient fails this check. On a slope the relative velocity must have zero dot product with the surface normal. The inverse Jacobian gives both tests. Verified the published volume, year and article number of Haziot and Wheeler against the publisher.
- 00:09–00:11. Checked the two-ended inequality (C) with its forcing terms. The flat test function $v=y$ has top datum $1-a$, so a decay conclusion for arbitrary bounded data would be false. At $a=1$ the same function becomes a nonzero bounded flat kernel vector. This checks the strict threshold. In the periodic contradiction only an escaping sequence is recentered. Translating near the core by an arbitrary offset would lose evenness.
- 00:11–00:12. Checked the finite-codimension argument after (F). A lower bound on a complement alone does not prove surjectivity. The index proof permits nontrivial kernels at intermediate parameters, then (4) removes the kernel for large periods. Checked the uniform nonlinear contraction, the bed integral with physical length measure and the least-period argument using the concentration of all maxima. The scalar two-parameter example in §6 tests the earlier overstatement about singular waves.

## Reproduction

The [README](README.md) gives the source links, the file comparison commands and a guide to reviewing the corrected proof. All checks of the mathematics above are analytical. There is no numerical certificate or official checker.
