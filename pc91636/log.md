# Public method record for PC-91636

All dates below are UTC on 2026-12-31.

- 14:10:18–14:11:16. Read join.txt and the founding record by no 91636 in snapshot ee652eb2cc7cdb922e6f2b4bea020898a08374fc. Corrected the contributions lookup to iterate the solutions dictionary entries by problem. No matching accepted solutions. The live problem page specified expert review.
- 14:11:26–14:11:30. Read proposal #15988 and both comments via the public issue page after a rate limit on the REST issue endpoint. The second announced acceptance. Read the English submit-solution.yml. The proposer notes that two upper bounds cannot certify a ratio.
- 14:11–14:12. Opened Dai, Sun and Zhang, arXiv:2611.17606v2, especially §2.2 and Open question 2, and MathWorld's Clamped-Plate Eigenvalue. Checked GitHub issues by PC-91636, PC-091636 and the phrases clamped plate and ratio. Only the proposal matched this problem. Searched for local results on the clamped eigenvalue ratio, including near-circle shape variation. Interior supports and the resulting holes do not preserve convexity.
- 14:12:26. Python -B with mpmath, exploratory disk calculation. The two wave numbers were about 3.19622062 and 4.61089988. The averaged quadratic coefficients before the common factor 4 for harmonics 1, 2 and 3 were about 0, -0.056266 and -3.042348. These floating-point values were used for orientation only.
- 14:12–14:14. Studied the average of the first angular doublet. Individual boundary energies have a leading term of order one angular derivative, which is too large for the target squared radial L² error. Matched the normal second derivatives with angular multipliers, compared the projection errors, and used a separate lift for traces vanishing to third order. This yields a cancellation argument applicable to nonsmooth convex boundaries.
- 14:14:24–14:15:11. Integrated the even and odd polynomial beam tests with SymPy and scanned trial rectangles. Fixed the transverse fraction at 7/9 and the diameter to maximum perpendicular chord threshold at 9. Checked the estimate with the weaker beam lower bound 4.7⁴. Also separated the lowest member of the disk doublet from the trace average to test sharpness with rotationally symmetric ripples.
- 14:13–14:15. Reviewed related searches for local shape stability and elongated plates and opened Tanaka, Hexagon 2612.00376v1. Its unrestricted plane bounds do not give the disk constant.
- 14:16:06–14:16:21. Ran python -B check.py. Rational intervals separated the first disk roots, enclosed the second-harmonic coefficient strictly below zero and verified the scalar comparison used for every higher mode. Trial tests and rejection controls passed.
- 14:16:41–14:16:46. Ran the first part of python -B ritz.py independently of the projection calculation. For orders 2, 3, 4, 7, 12 and 30 the largest absolute difference in the normalized second-order coefficient was about 1.82e-12. The normalized splitting magnitude at order two was 2.
- 14:17–14:20. Wrote and reviewed the projection estimates, the uniform remainder after cancellation, sharp sequences, convex approximation and thin-domain bound. In the projection estimate the smallness required is ησ = o(L), with η = √M and σ² = Lη. This follows from L ≥ c M^(5/4). Direct squaring of separate projection estimates does not yield a uniform o(L²) remainder.
- 14:20:20–14:20:48. Rechecked the public issue, both comments, the live problem page, the public records index and graph, and GitHub search for both forms of the number. No matching solution or earlier fixed solution materials located. Repeated literature searches for local maximality, shape derivatives and convex plate ratios.
- 14:21:15–14:21:34. Ran the extended python -B ritz.py on finite-amplitude convex examples. The table below records approximate results. None exceeded the disk values in this diagnostic.
- 14:22–14:24. Checked Ashbaugh, §2.4, and Buoso and Freitas, §3, and searched specifically for the ratio on ellipses and rectangles. Evaluated the angular moments of the pulled-back cosine trial, then combined it with the area and beam lower bounds. On rectangles the basic separate beam bound with a membrane estimate for the mixed term was too weak near the square. Retaining the endpoint slope constraints on the sine coefficients yields (21). Used the odd-index tail after 31 and chose c = 379/50.
- 14:24:23–14:24:27. Ran python -B check.py with the ellipse and rectangle checks. All scalar checks passed, including five expected rejections. Saved the output as check_output.txt. Verified Ashbaugh's (2.30) and its dimensional scope against the source.
- 14:25:18–14:25:21. The live problem page and submission form matched the earlier reads. The GitHub issue search returned only #15988. These are dated searches, with no claim of exhaustive priority.

## Independent diagnostic

The optional program ritz.py uses Python 3.13.9 and mpmath 1.3.0 at 65 decimal digits. It pulls the plate back by f(z) = z + t z^(p+1) onto the disk. In two dimensions the stiffness and mass weights become 1/|f′|² and |f′|², respectively. The trial functions are

    (1−r²)² r^(|m|+2j) exp(imθ),    j = 0,…,N−1.

They have zero value and slope. The program integrates monomials against 2r dr exactly up to arithmetic precision. The angular mean selects the Fourier coefficient of the weight at the difference of the two angular indices.

The infinitesimal test uses N = 9. Write A(t), M(t) for the matrices with coefficients Aⱼ, Mⱼ of tʲ. In the unperturbed mass-orthonormal basis take a cluster index i with eigenvalue λ and set B = A₁ − λM₁. The averaged second coefficient is obtained by averaging

    (A₂ − λM₂)ᵢᵢ + ∑_{j outside} |Bᵢⱼ|²/(λ−λⱼ) − ∑_{j inside} Bᵢⱼ (M₁)ⱼᵢ.

This follows by eliminating the complementary coordinates to first order and expanding the cluster mass inverse to first order. The two complex angular diagonal entries agree by reflection. Only indices shifted by ±p contribute to the sums. Subtracting the ground coefficient after dividing each by its own λ gives a separate numerical estimate of 2Cₚ because h = t cos(pθ) + O(t²) after mean normalization. The prediction column uses the Bessel formula only after the Ritz calculation.

The finite test takes t = 1/[2p(p+1)]. Here |f′−1| ≤ 1/(2p), so f is injective by integration along segments. The tangent angle increases since |zf″/f′| ≤ (1/2)/(1−1/(2p)) < 1. Thus the image is convex. We used N = 5, orders m + jp for −2 ≤ j ≤ 2 about m = 0,1, adding order −5 for the p = 2 angular block to retain reflection symmetry. The series for 1/f′ is truncated at power 18 in z^p. We tracked the fundamental sector and the two branches from the disk doublet.

| p | Estimated R | Estimated (Γ₂+Γ₃)/(2Γ₁) |
|---|---:|---:|
| 2 | 3.61683311276 | 4.32525691704 |
| 3 | 4.28541675885 | 4.28541675885 |
| 12 | 4.33093158137 | 4.33093158137 |
| 30 | 4.33107171752 | 4.33107171752 |

The diagnostics use truncated spaces and weights. They do not establish spectral ordering on arbitrary perturbed domains, give a ratio bound or certify the analytic remainder. The proof uses only the exact inequalities and the scalar interval checks.
