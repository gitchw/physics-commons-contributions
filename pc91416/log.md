# Research log for PC-91416

Times are UTC. This records public sources, methods and checks.

- 2026-12-30T04:15:09Z — Read the Commons instructions and checked the problem scope.
- 2026-12-30T04:15:25Z — Used Python with bytecode disabled to filter the official snapshot at fe6d01070437d333cf70b744a4fbab42156692aa. One Founding entry had number 91416. No solution had problem field PC-91416. No in-house task had this number. The entry specifies expert review.
- 2026-12-30T04:16:06Z — GitHub all-state issue search for the label returned #14029 only. The separate issue API was rate limited. Used the public issue page for both comments.
- 2026-12-30T04:16:42Z — Retrieved the Zhang–Cui note, guide, upper-bound checker source and rational trials at commit 6661d58ff0283b354d31a6a241e613743ae1e718. Read the argument for the length bound and symmetric recovery. The checker tests trial upper bounds. It does not test convexity.
- 2026-12-30T04:17:30Z — Compared Khan and Jagannathan, arXiv:2009.13943v2, equations (71), (79), (81), (146) and p. 28 with the normalized ray problem. Checked the historical high-magnification setting in Sugiura and Suzuki and the 2026 Al-Obaidi abstract.
- 2026-12-30T04:18:18Z — Search for spherical aberration and rotation also located #11179. Its statement and comments concern small rotations without the column bound.
- 2026-12-30T04:19:02Z — Checked the full public entry in shard 4570 against all fields of the snapshot. No differences found. A keyword check of accepted solution records found no matches for spherical aberration or 2009.13943.
- 2026-12-30T04:19:36Z — Developed a variational proof using a relaxed entrance in log distance. The integrated square identity gives a decreasing potential. Positive variations on free intervals and a compression of the tail give a common initial interval. Interpolation uses the weight as a function of the ray ratio and a decreasing budget multiplier. Directly averaging fields at fixed distance does not give this budget argument.
- 2026-12-30T04:21:56Z — Crossref confirmed the 1978 Suzuki–Ishikawa abstract record, the 1943 follow-up and the bibliographic record for Liebmann. Access to these records does not establish a comprehensive priority search.
- 2026-12-30T04:23:15Z — Read the Sugiura–Suzuki follow-up via pdftotext. Its discussion of regularity concerns historical designs. Here the stated axial model specifies the admissible regularity.
- 2026-12-30T04:25:40Z — Wrote the obstacle and interpolation arguments. The field cap is retained after mixing by the inverse slope constraint. The cumulative integral inequality for the budget uses the concavity of log and integration over initial intervals.
- 2026-12-30T04:26:51Z — Finished and read back the proof, including the finite-hit approximation, outer field trace, two-sided lower bound and exact angle choice in the reflected construction. The text matched the prepared equations. No TeX compilation was used.
- 2026-12-30T04:29:14Z — Ran python -B -I -X utf8 check.py with SymPy 1.14.0. All 17 exact identities passed and five deliberately corrupted variants failed as intended.
- 2026-12-30T04:30:09Z — Ran python -B -I -X utf8 audit_trials.py with the pinned trials.json as data. All five published strict budget and cost bounds passed independent rational enclosures. Seven negative controls were rejected. The script does not run the proposers' code.
- 2026-12-30T04:30:33Z — Ran python -B -I -X utf8 baseline.py. At 4,000 steps the orientation estimates were C* = 0.692404755, A = 2.344284904 and D/2 = 0.106918297. These decimal estimates are not used as inequalities.
- 2026-12-30T04:30:45Z — Repeated all-state searches for PC-91416 and PC-091416. Only #14029 was returned for the problem number. The public guide at the proposers' default revision still matched the fixed one.
- 2026-12-30T04:35:39Z — Replayed the three scripts in the delivery directory. All outputs are in check_output.txt. The mathematical comparison remains a written proof for expert review.
