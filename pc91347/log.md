# Work log for PC-91347

All times are UTC. This is a mathematical work log. The claims depend on the proof, with no computational or empirical premise.

## Checks and development

- 2026-12-29 23:54:51 — Began the single-obstacle investigation.
- 23:56:04 — Looked up integer problem number 91347 and filtered the solution catalogue. The official snapshot at b80a001d5a8be03ce4899fba0a23084671bffb9c specifies expert review. Read the proposal and its acceptance in issue 13164.
- 23:59:44 — Checked Wu–Yang v1 §§1, 2, 6–7, Yin v1 introduction and §8.1, and Diao–Liu–Tao v2 §§1.2 and 5.5 for the closest results. The disjoint components and cavity corners are material. Studied the local contact argument and spectral counting proof.
- 2026-12-30 00:02:13 — Compared the nonanalyticity definition in Honda–Nakamura–Sini §2.1. Checked arXiv subject listings from 22 through 29 December. A marked supporting point gives a one-sided constraint on competing support heights. This alone cannot exclude a larger strictly enclosing obstacle.
- 00:03:23 — Formulated the exterior zero-arc exclusion as a sufficient step towards a generic result. Tested the phase relation arising from displacements of a Dirichlet wall.
- 00:05:40 — Compared the first trace variation to 2011.10344v1 §4.4 and the outer condition to 2101.02116v3 §1.1. Derived the disjoint-support mixed trace and used distinct Green poles to test proportionality of Cauchy data.
- 00:07:29 — Used distinct real roots on lines to reduce an arc to finitely many real equations. Checked finite-rank terms from moving evaluation points.
- 00:09:36 — Checked the fixed-pair quantifiers in Liu, 2408.10132v1, Theorem 2.1. Checked Hankel recurrences and the Wronskian in DLMF. Set up three curve coordinates against two illumination parameters. First tested a perturbation with a jump in its third derivative.
- 00:11:50 — Checked the arclength factors in the Fourier series of the circle. The inverse-square singularity cancels against a second-order zero. The logarithmic term survives. Taking disjoint row and column test bumps avoids any diagonal distribution.
- 00:13:05 — Checked insertion of an osculating circle while preserving finitely many constraints. Rechecked the nested contact expansion using a reflected scalar divergence equation and the exterior path argument for crossing boundaries.
- 00:16:48 — Compared the single-problem page and shard 4567 at 60fb7cda64fff044f309af792031c461e667b67c. Added the single-candidate deletion argument for the spectral count.
- 00:21:33 — Tested the case of a nonanalytic parametrization of an analytic image. The independent vertical sine coefficient resolves this ambiguity. Replaced the third-derivative jump by a smooth flat germ. Checked the 29 December math.AP new and replacement listings, including the different model in 2612.43882v1.
- 00:23:26 — Compared rendered pages of Wu–Yang p. 54 and Yin p. 17 to the text extraction. Rechecked the smooth topology separately. The singular set was projected using compact parameter boxes and three Fourier coordinates.
- 00:23:33 — Rechecked both catalogue paths, all-state issue search including comments, and the two proposal comments. The catalogue revision was still 60fb7cda. The issue search for 91347 returned the proposal only. These checks identify the sources compared and cannot certify absence of other work.

## How to challenge the proof

1. **Kernel test.** Change the principal calculation to the Laplace limit. The logarithm used in §4 then loses its coefficient. The present proof requires $k>0$. Using just the principal symbol would leave the infinite-rank step unsupported.
2. **Phase test.** Set either factor in $-\rho'|q|^2\varphi'$ identically zero on an interval. Constant phase contradicts the incident wave. Constant ratio contradicts at least one unmatched Green pole. Repeated sample points could cancel poles, so disjoint sample boxes are essential.
3. **Constraint test.** Correcting an already inserted circular patch by arbitrary global perturbations might remove it. In §5 the osculating circle is inserted in each member of the correcting family before solving the finite system.
4. **Quantifier test.** Pairwise genericity or the union of null sets over uncountably many illuminations would not prove (1). Section 7 covers a two-dimensional parameter image in three real coordinates. Two coordinates would not suffice for this argument.
5. **Geometry test.** Excluding exterior arcs for the true field still permits an interior competitor. Section 8 uses contact rigidity or analyticity of the whole outer curve to treat this case. For several boundary components, one shared exposed component would not force equality, so the deletion proof in the supplement would fail.

## Repeating the checks

The [README](README.md) gives text and PDF inspection commands. Catalogue checks used Python's standard JSON reader and read-only GitHub requests equivalent to

~~~sh
gh api --method GET repos/OpenRSI-Foundation/physics-commons/issues/13164
gh api --method GET repos/OpenRSI-Foundation/physics-commons/issues/13164/comments
gh api --method GET search/issues -f 'q=repo:OpenRSI-Foundation/physics-commons is:issue 91347 in:title,body,comments'
~~~

The catalogue and issue lists change over time. See [references.md](references.md) for the fixed sources.

- 2026-12-30 01:04:30 — Independent review found and repaired two presentation gaps. The infinite-rank step now explicitly uses real analyticity of the boundary traces on the inserted circular patch, which justifies choosing an interval with $\rho'\varphi'\ne0$. The C² contact expansion is now explicitly attributed to Wu–Yang Lemma 7.1 rather than presented as a new regularity proof. The mixed-variation formula records that the $hg$ term vanishes because the test supports are disjoint.
