# Work log for the planar problem

UTC dates and times below refer to research checkpoints. This is a methods log. It does not contain a full session export.

## 2026-12-29

- 23:57:37. Started the planar investigation with the requirement of a full open set for the second iterate. Identified the two impact germs as the local data.

## 2026-12-30

- 00:07:40. Compared the official statement and the Wang–Zhang and Koval v1 texts. The former estimates a triangular inversion via truncation and shrinking radii. The latter's generic divergence allows odd terms in a common support with symmetry relating the impacts. Neither argument gives an obstruction for two independent arcs.
- 00:08:16. Examined normalization at the angular extrema of the mean argument and the derivative columns of the conjugacy. The paper search included the 2013 formal construction, Treschev's later planar numerical discussion, and analytic linearization and convergence keywords.
- 00:10:11. A cross-label GitHub search for Treschev located [#13398](https://github.com/OpenRSI-Foundation/physics-commons/issues/13398). Read the two comments and [pinned manuscript](https://github.com/yuema137/physics-commons-tasks/blob/43f1c43e8b2ba23a02202d79c019f273e482a638/results/pc-013023-symmetric-treschev/manuscript.txt). Credited its endpoint normalization, preconditioned average and Jacobi frame. The symmetric Diophantine conclusion was already proposed. Focused the extension on two independent arcs and the arithmetic of the return.
- 00:11:16. Used time reversal to link the directions at consecutive impacts. Without odd parity of the direction functions, dividing the midpoint by the amplitude alone need not put both extrema at the unit endpoints. Stored the unknown support in the coordinate given by one symmetric phase, with a transport correction when this coordinate changes.
- 00:11:50. Checked the sign convention against Bialy–Mironov and derived the two reflection equations from the physical impact points. Split the shifted equation into a sum and a difference, taking a single divisor maximum through degree $2m+1$. The determinant estimate needs only its order of vanishing in such a block.
- 00:14:00. Tested three formal inputs by exact arithmetic. The planar collinearity equations after each correction provide an independent residual test. A missing rotation factor in the frame, omission of the difference sector, and omission of support transport each failed this test.
- 00:17:44. Completed the order-doubling and radius product estimates. Checked the half-circle closing conditions with two positive moments and the arithmetic with decimal truncations. The proof would fail if the endpoint bound needed a fixed loss of radius in each block, or if the nonradial determinant remainder occurred below degree $m$.
- 00:19:48. Recomputing the two-step trace exposed an overly restrictive preliminary absolute-value condition. The negative branch of the prescribed curvature ratio admits every negative value. Added the case $b=4/5$ where the magnitude of that ratio is below $c^2$. The return trace and both reflection equations passed.
- 00:21:20. Checked the circular quartic by stationarity of the quadratic action. Its value agrees with the independent calculation in the code. The three asymmetric inputs all give a nonzero quintic term at the completed arc.
- 00:23:31. Rechecked the live PC-10305 page, both spellings of the problem number, the recent issue list and overlapping submissions by title, author keyword and arithmetic. The cross-label antecedent above is included in the comparison. Searches cannot eliminate the possibility of unindexed overlap.

## Replay and limitations

Run `python -I -B check.py` in the materials directory. The four exact tests and three required rejections are recorded in [check_output.txt](check_output.txt). Computations test the formulas through finite order. In particular they cannot certify the uniform column bound (13), convergence of (26), or strict convexity of the global extension. Those points are proved in the text. The review performed here is a self-check, with no claim of external validation.
