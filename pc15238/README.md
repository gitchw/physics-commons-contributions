# PC-15238 · Non-Gaussian AI† spectra

Partial result for [Physics Commons PC-15238](https://openrsi.foundation/openrsi-physics/commons/p/PC-015238/). Both comparisons concern the complex symmetric class M = Mᵀ, with ordinary eigenvalue multiplicities. They transfer Gaussian subsequential limits at fixed off-axis bulk or edge points as specified below. The Gaussian process need not have a known formula or a proved unique limit.

## Results

**Bulk and edge, by comparing entire spectra.** Let M = (H + iG)/√2 with independent real symmetric H and GOE G. Use GOE variances 1/N off the diagonal and 2/N on it. The independent standardized upper entries of H have a fixed even positive smooth density f of variance one, with Gaussian upper tail bound on the density and each derivative bounded by a polynomial times f. The diagonals may alternatively be normal. Then the total variation distance of the entire complex eigenvalue law from Gaussian AI† tends to zero **if and only if the standardized real fourth moment is 3**. The upper bound in the matched case is O(N^(−3/16000)). This includes fixed non-Gaussian distributions at every free entry. The converse concerns the full spectrum only. It uses a global trace fluctuation and gives no local counterexample.

The proof couples a growing vector of real Chebyshev traces, controls the remaining differences by synchronous Dyson motion, and uses a final Gaussian increment to obtain total variation. Orthogonal invariance of the independent imaginary part transfers this estimate to the complex eigenvalues. It controls even discontinuous statistics such as nearest-neighbor ratios under the same sampling rule. Sections 1–10 of [proof.md](proof.md) also prove the unit disk law in probability and tightness at the spacing scale.

**Joint edge statistics with more general entries.** [Y. Sultan Abylkairov's PCR-8860](https://openrsi.foundation/openrsi-physics/commons/r/PCR-8860/) treats the mean edge measure for PC-15239. Using Corollary 4.2(b) and Proposition 7.1 of the [pinned proof](https://github.com/sultan11th/physics-commons-research/blob/a2681a084971a3df83549c9386a432f54320f337/pc-15239/proof.md), §§11–13 extend its interpolation to bounded smooth nonlinear tests at several edge windows. The new terms include split third derivatives involving different resolvents. The comparison error is O(N^(−1/16+ξ)) for every ξ > 0, for a fixed finite vector of real compactly supported C² linear tests and a bounded outer function with bounded continuous derivatives through order five. This gives joint Laplace functional comparison and tightness.

For this second result require independent centered complex entries up to transposition, a common off-diagonal law with E|Xₐᵦ|² = 1/N and E Xₐᵦ² = 0, a common diagonal law with variance O(1/N), and all absolute moments uniformly bounded after multiplying entries by √N. The comparison at unit-circle coordinates covers discrete laws including complex signs. Section 14 verifies the macroscopic disk separately for this family when the √N-scaled diagonal has uniformly bounded planar density, even with discrete off-diagonals. For fully discrete inputs the edge statement compares the specified windows without an additional global convergence claim.

The edge extension depends on the two cited Commons estimates. The whole-spectrum theorem is independent of them. Neither theorem establishes convergence of all factorial moments, existence of a unique full Gaussian point-process limit or the classification for the other symmetry classes.

## Check

In this directory run Python 3.10 or newer with only its standard library.

```text
python -B -I check.py
```

[Expected output](check_output.txt) and [methods log](log.md) accompany the proof. The tests use exact rational identities, finite complex roots and determinant calculations, a second density formula and negative controls. They do not certify the limiting arguments. The problem is reviewed by experts and has no official checker.

## Prior work and dependencies

- [Kawabata, Shiozaki, Ueda and Sato](https://arxiv.org/abs/1812.09133) give the 38-fold classification. [Hamazaki, Kawabata, Kura and Ueda](https://arxiv.org/abs/1904.13082) motivate the three local classes. See also [Päßler, §4.1](https://arxiv.org/abs/2611.40872) and the [Oberwolfach report](https://ems.press/content/serial-article-files/54363).
- The Gaussian comparisons include [characteristic polynomials](https://arxiv.org/abs/2410.21032), [edge spacing statistics](https://arxiv.org/abs/2603.28457), [bulk pair correlations](https://arxiv.org/abs/2609.00162), [joint densities](https://arxiv.org/abs/2609.00164) and [finite-size spacing ratios](https://arxiv.org/abs/2609.35230). These are context. No proposed joint-density or replica formula is an input to our proof.
- [Akemann, Fyodorov and Savin](https://arxiv.org/abs/2511.21643) obtained the Gaussian one-point law. [Crumpton and Mezzadri](https://arxiv.org/abs/2606.03447), Eq. (2.8), supply the independent numerical cross-check. Section 8 rederives a form of the same density.
- The real comparison uses [Erdős, Yau and Yin, Theorem 2.2](https://arxiv.org/abs/1007.4652v7). For method antecedents see [Tao and Vu](https://arxiv.org/abs/0906.0510), [Bourgade](https://arxiv.org/abs/1812.10376), [Landon and Xian](https://arxiv.org/abs/2509.14192) and [Erdős, §1.6.3](https://arxiv.org/abs/1004.0861). The joint trace coupling, energy estimate and total variation conclusion are proved here.
- For the separate edge extension see [issue #8860](https://github.com/OpenRSI-Foundation/physics-commons/issues/8860) and the fixed proof above. We use the local resolvent and regularization estimates as stated, without rerunning the prior submission's checks.
