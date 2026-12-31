# Public method and verification record

All times are UTC on 2026-12-31. This is a methods log. It contains no session export.

## Prior work and statement

* 14:52–14:53. Read the project instructions. Selected the founding record by integer no = 8374 and checked the solutions table by problem label, including the padded spelling. The official problem page agreed verbatim. Expert review, no checking program. The record had no linked community proposal or accepted solution. Retrieved the English submission form. A public API search returned a rate-limit error. The read-only GitHub CLI searches at 14:53 succeeded for both spellings in titles, bodies and comments, with zero hits.
* 14:54–14:57. Read Berger §3.5 and the dissipativity assumptions and conclusions in Berger–Biebler. Checked the standard-map contribution and its two issue comments. Searched for conservative Hénon metric emergence, the area of bounded quadratic orbits near the saddle-center, analytic interpolation, quantitative KAM and quantization of rectifiable measures. Compared the results of Meiss, Berger–Bochi, Berger–Turaev, Gelfreich–Vieiro, Figueras–Haro–Luque and Aydin. Links and the specific uses are in [proof.md §10](proof.md).
* 15:12–15:15. Checked pinned proof documents for PC-8371, PC-8373 and PC-8375. The standard-map proof agreed with its fixed published copy. The three settings differ in map or dimension from this one. Rechecked the GitHub searches and the current form blob, and repeated a literature search for conservative Hénon emergence and bounded orbits near the saddle-center. No matching theorem was located. The search cannot establish priority conclusively. At 15:17 the official page again matched the statement and listed the question as open. Its issue link offered a new review form.

## Derivation and checks

* 15:07–15:10. Derived the box from the second-difference bound, the symmetric step and the order-two modified Hamiltonian. Integrated the first variation of separatrix area and used the escape time to upper-bound the whole bounded set. Finite-time interpolation alone cannot give an estimate on limiting laws. Added the invariant circles and controlled loss of analyticity by powers of the cutoff. A supremum bound on the action-angle derivative deteriorates at the saddle. Integrating the derivative of normalized time on each half-orbit gives (14).
* 15:10–15:13. Derived the lower bound against arbitrary centers, the uniform limit including missing labels, and the exactness identity for the circle iteration. Checked the separate fixed-measure corollary against Aydin, Definition 1.2 and Theorem 1.8. A local text-length check initially used an incompatible default encoding. Text checks were repeated with explicit UTF-8.
* 15:14. Ran the first standard-library checks with Python 3.13.9 and bytecode disabled. Thirty rational coordinate tests and 99 fourth-order flow comparisons passed. Direct integration of the two polynomial terms gave 24/5 and −2/7 after division by √2. A polynomial graph verified the moving-frame mean correction 5/672. Period samples agreed with complete elliptic integrals evaluated via the arithmetic-geometric mean.
* 15:16–15:17. Supplemented the quantile and cumulative-distribution checks of a diagonal transport distance with a finite-difference comparison of the conditional speed. The midpoint grids with 96, 192 and 384 radial nodes gave about 0.48105, 0.48092 and 0.48086 for (15). The angular grid has four times as many nodes. These are diagnostic values without rigorous quadrature error bounds. The exact definition is the integral.
* 15:19. Replayed the final script from the isolated materials folder and saved its standard output. All finite checks passed.

The negative controls drop the coordinate half kick, reverse the squared-force sign, add nonzero flux, use uniform potential angle as time, and discard the second Euclidean coordinate. Each differs from its correct counterpart. The angular speed check integrates the absolute value of q_r J_θ − q_θ J_r over θ, which follows by implicit differentiation of the conditional time label.

The reproducible command from the materials directory is

    python -B -I check.py

See [the complete output](check_output.txt). These calculations do not bound the smallness threshold, measure a chaotic region, or prove convergence of empirical probabilities numerically. The remaining uncertainty at each fixed h concerns the emergence on the exceptional set.
