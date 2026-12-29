# Sources and comparison

All URLs below were opened during this run.

1. Physics Commons, PC-4402 page
   https://openrsi.foundation/openrsi-physics/commons/p/PC-004402/
   The statement asks about consecutive Dirichlet or Lipschitz-Neumann gaps for every bounded connected planar region. It records the arithmetic rectangle cases as settled and marks the full problem partly solved with expert review.

2. S. V. Zelik, Attractors. Then and now, arXiv:2208.12101v1, p. 71
   https://arxiv.org/abs/2208.12101
   The survey states that arbitrarily large gaps for the 2-D Laplacian on a bounded planar domain were then unknown in general, while the periodic square has logarithmic gaps. The periodic example is not used as a bounded-domain proof here.

3. R. Dietmann, C. Elsholtz, A. Kalmynin, S. Konyagin and J. Maynard, Longer gaps between values of binary quadratic forms, arXiv:1810.03203v2
   https://arxiv.org/abs/1810.03203
   The paper proves logarithmic lower bounds for values of a fixed positive-definite binary quadratic form, including m^2+mn+n^2.

4. B. Żmija, Large gaps between values of several binary quadratic forms, arXiv:2509.15365v1, Theorem 1.1
   https://arxiv.org/abs/2509.15365
   This generalizes logarithmic lower bounds to finitely many negative discriminants. It is used only as a literature comparison, not as a black-box spectral theorem.

5. Z. Rudnick and I. Wigman, On the Robin spectrum for the equilateral triangle, arXiv:2201.01117v2
   https://arxiv.org/abs/2201.01117
   Section 2 gives the equilateral-triangle Neumann quadratic-form spectrum, and Section 5 gives a direct CRT proof of arbitrarily large Neumann gaps. The paper also notes that Dirichlet and Neumann equilateral spectra have arithmetic multiplicities. The explicit Dirichlet formula used in the README is independently recorded in the survey below.

6. Denis S. Grebenkov and Binh-Thanh Nguyen, Geometrical structure of Laplacian eigenfunctions, arXiv:1206.1278v2, Section 3.5
   https://arxiv.org/abs/1206.1278
   Section 3.5 records Lame's equilateral-triangle Dirichlet formula
   lambda_mn = 16 pi^2 (m^2+n^2-mn)/27 with the usual congruence and nondegeneracy restrictions. The CRT argument in the README uses only the displayed quadratic form and therefore gives a lower-bound sequence even after the restrictions are imposed.

7. A. Khrabustovskyi and O. Post, Operator estimates for the crushed ice problem, arXiv:1710.03080v2
   https://arxiv.org/abs/1710.03080
   This supplies background on capacity-scaled perforations and spectral convergence. No homogenization theorem is needed in the proof.

8. E. M. Harrell II, L. Provenzano and J. Stubbe, Complementary asymptotically sharp estimates for eigenvalue means of Laplacians, arXiv:1806.10366v2
   https://arxiv.org/abs/1806.10366
   The averaged variational principle is recorded for comparison. The proof here instead uses a finite-dimensional logarithmic cutoff estimate.

9. L. Abatangelo, V. Bonnaillie-Noel, C. Lena and P. Musolino, Asymptotic behavior of u-capacities and singular perturbations for the Dirichlet-Laplacian, arXiv:1911.06686v1
   https://arxiv.org/abs/1911.06686
   This gives planar small-hole eigenvalue asymptotics. It is background only.

10. V. Boulard, Generic failure of uniform separation in planar Dirichlet spectra, arXiv:2607.26224v1
    https://arxiv.org/abs/2607.26224
    This is a recent generic small-gap result in a rough-domain topology. It concerns the opposite end of the spacing question and is not used to infer large gaps.

## Difference from prior results

The preceding arithmetic results concern unperforated integrable spectra or values of quadratic forms. The present theorem is a transfer statement. Given any bounded connected Dirichlet parent domain with a selected sequence of unbounded gaps, it constructs a residual family of positive-capacity, Hausdorff-dimension-zero compact obstacles. The punctured domains remain connected, every ordered eigenvalue moves strictly upward, and a subsequence of the selected gaps loses only a relative o(1) amount. This does not settle the universal PC-4402 question, does not provide a bounded-gap example, and does not cover Neumann boundary conditions.

11. Richard Laugesen and Bartlomiej Siudeja, Dirichlet eigenvalue sums on triangles are minimal for equilaterals, arXiv:1008.1316v1
    https://arxiv.org/abs/1008.1316
    Appendix A and the proof of Lemma 5.1 record the positive-index equilateral-triangle quadratic-form spectrum used in thin-sets.md.
