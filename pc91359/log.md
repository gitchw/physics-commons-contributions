# Research log

All times are UTC on 2026-12-30. This log records public methods and checks.

- 03:16:06 — Began the PC-91359 review. Checked the Founding Collection record by number and searched accepted solutions by their problem field.
- 03:19:41 — Compared the public problem data and issue 13201 with Wu v2, the isotropic result, the facet results and both Maley papers listed in the problem record. The single sign threshold approach alone exceeded the probability budget.
- 03:22:42 — Investigated interlaced triples of sign changes in coordinates adapted to optimizing CHSH directions. Positivity of the distribution of spacings remained open at this stage.
- 03:31:01 — Derived the mismatch between peak and integral in the three-jump profile. With a quarter of the projective period as unit, its integrated excess is 4 and its peak is at most 3 per unit mass. The nine-jump profile allows an integrated excess of −8 at zero center excess.
- 03:32:57 — Checked Wang and Wang's decreasing-density theorem. Applied it to six spacings after removing a uniform simplex component and the nine-jump profile. Used the remaining uniform component to vary Bob's conditional mean.
- 03:39:42 — Rechecked the orthogonal factor in the edge derivative and the sum of branch weights. Obtained a first sufficient relative anisotropy of 1/100000.
- 03:43:27 — Combined the linear terms of the mixed derivative and used the center value at the same Alice coordinate. This gave a transport bound of 25/2 and extended the proven relative anisotropy to 1/10000.
- 03:44:36 — Ran `python -B -I -X utf8 verify.py` with Python 3.13.9. The rational budgets, switch counts and finite diagnostic examples passed. The tests rejected deleting the nine-jump mass, increasing the uniform simplex mass to 1/500, increasing the relative anisotropy to 1/5000 in the same estimates, and reversing the switch sign. These failures concern this certificate. They are not Bell witnesses.
- The scope remains a sector of the disk. Neither the full anisotropic perimeter nor a theorem for all measurement dimensions follows from this calculation.
