# PC-10769 · Hyperbolic approximation with prescribed critical orbits

**Partial result for expert review.** Fix a degree d ≥ 2. Prescribe the exact itinerary from every simple critical point to the next critical point, including the positions where paths merge. In every open set meeting the support of the bifurcation measure modulo conjugacy, the number of realizing labelled Möbius classes is

    d^(E + o(E))

as all path lengths leaving critical points tend to infinity. Here E is the total number of distinct steps. A shared tail contributes only once and its length can be arbitrary. The graph must have at most d incoming arrows per vertex, with a critical point on every cycle. See [Theorem A](proof.md#1-statement) for the precise conventions. All these maps are hyperbolic.

For two critical paths of lengths a and b that merge and then travel h more steps to the first critical point, the exponent in degree two is a+b+h up to lower order terms. The construction works even when the shared part is much longer than both separate paths.

[Theorem B](proof.md#1-statement) gives the leading constant in shrinking neighborhoods of a specified class of strictly postcritically finite maps. It counts solutions in coordinates given by the actual critical images. Distinct immediate predecessors at a junction of incoming degree b contribute a factor d(d−1)…(d−b+1)/d^b. The endpoint distribution is a product of maximal entropy measures. The residual depths must satisfy (2) of the proof.

## Why these are additional results

The official page still lists partial progress. In December 2026, **Ye, Chen and Zhao already claimed the full open-density statement** in Theorem 1.2 of Part II. Rempe also states rational-map density in Theorem 1.7 of his finite-type draft. The first authors report Lean verification and ongoing human review. We did not repeat the Lean build or verify either manuscript in full. Neither general density claim is used in the proofs here.

The coefficient topology in the problem agrees with uniform spherical convergence at fixed degree. One direction follows by evaluating normalized homogeneous lifts on the compact unit sphere away from a common zero. For the reverse direction take a convergent subsequence of projective coefficient pairs. Away from the common zeros of the limit pair the induced map must be the given uniform limit. A common factor would lower its degree. Thus every subsequential limit represents the same degree d pair, which gives coefficient convergence.

The proposed advance is the count for **exact prescribed mergers**, its sharp exponential rate locally throughout the bifurcation measure support, and the asymptotic with a branching factor in the smaller neighborhoods. Buff and Epstein supply the transverse base maps. Gauthier obtains scaling of bifurcation measures. Gauthier, Okuyama and Vigny give finer results for the disjoint-cycle counting problem, and Kiwi and Rees count components in degree two. We make no priority claim for the existence or count of disjoint cycles alone. The [earlier Speiser-space construction](https://github.com/gitchw/physics-commons-contributions/tree/91a57b41c6a06119c461ce31d6b17257fcf80efd/pc11408) prescribes first singular returns for entire maps. Here finite-degree inverse trees account for every fork and shared step. The proof of the lower bound adapts the idea of repeating inverse branches, using almost d^B choices on the exponential scale per block of length B.

## Distinctions about density

- Openness controls small perturbations of an already hyperbolic map. The classical open dense structural stability locus does not by itself show that all its maps are hyperbolic.
- Topological density asks for a hyperbolic map in every open set. Our count requires the open set to meet a specified support. It implies no result for an arbitrary prescribed parameter slice.
- A Lebesgue density point concerns proportions in shrinking balls at that point. Aspenberg, Bylund and Cui prove this for slowly recurrent Collet–Eckmann maps with nonempty Fatou set in the fixed critical multiplicity family, and in the full family for simple critical points. Astorg et al. exhibit positive-volume sets of Collet–Eckmann maps with all critical points in the Julia set. Hyperbolicity therefore does not have full measure.
- Hyperbolicity also fails at explicit individual parameters. The map in §7 of the proof has both critical orbits landing on a repelling fixed point.

## Review and reproduction

Read the [proof](proof.md) and [public method log](log.md). Run the following from this directory with Python 3.10 or newer, using only its standard library.

```text
python -B -I -S check.py
```

Compare stdout with [check_output.txt](check_output.txt). The [checker](check.py) exhaustively compares small trees, tests lengths and negative cases, and certifies five concrete quadratic portraits by interval contraction. One certificate places both coefficients within 1/100000 of the example in §7, with two 22-step paths merging one step before the critical return. The numerical certificates use a fixed coefficient normalization. The general arguments, including the limiting counts, require expert review. No official checking program is provided.

## References and scope

- [Physics Commons PC-10769](https://openrsi.foundation/openrsi-physics/commons/p/PC-010769/) gives the full coefficient-space question and expert review rules.
- **BE** · X. Buff and A. L. Epstein, [Bifurcation measure and postcritically finite rational maps](https://www.math.univ-toulouse.fr/~buff/Preprints/BifurcationMeasure/BifurcationMeasure.pdf), Main Theorem and Theorem 1. Density of the admissible base classes in the support and transversality modulo conjugacy.
- **BG** · X. Buff and T. Gauthier, [Perturbations of flexible Lattès maps](https://www.math.univ-toulouse.fr/~buff/Preprints/Lattes/Lattes.pdf), Corollaries 1 and 3. Inclusion in the support and ordinary approximation by maps with disjoint attracting cycles.
- **LSV** · G. Levin, W. Shen and S. van Strien, [Transversality for critical relations of families of rational maps](https://arxiv.org/pdf/1702.02582), Theorem 3.2. Isolation used in the upper bound.
- **DS** · T.-C. Dinh and N. Sibony, [Equidistribution speed for endomorphisms of projective spaces](https://arxiv.org/pdf/0901.3000), Theorem 1.3 in dimension one. Uniformity over the Julia set is used for moving backward targets. I. Binder et al., [Computability of Brolin-Lyubich measure](https://arxiv.org/pdf/1009.3464), abstract and §2, for support and background.
- **YCZ** · Z. Ye, Z. Chen and X. Zhao, [No Invariant Line Fields, Part II, Rational Maps](https://hexagonmath.org/pdf/2612.05773v2), Theorems 1.1–1.2 and §18, [author statement](https://hexagonmath.org/2612.05773) and [MathGenome v0.50.1](https://github.com/Xuanxuan-Zhao/MathGenome/releases/tag/v0.50.1). L. Rempe, [Absence of invariant line fields and density of hyperbolicity for finite-type maps](https://hexagonmath.org/pdf/2612.07518v1), Theorem 1.7. Priority and scope only.
- C. T. McMullen, [Frontiers in complex dynamics](https://arxiv.org/pdf/math/9410221), Conjecture HD and Theorem 2.3. G. Levin, [On invariant line fields of rational functions](https://arxiv.org/pdf/2408.14936), Conjectures 1.1–1.2. M. Aspenberg, M. Bylund and W. Cui, [Slowly recurrent Collet–Eckmann maps with non-empty Fatou set](https://arxiv.org/pdf/2207.14046), Theorem 1.3 and Corollary 1.4.
- M. Astorg, T. Gauthier, N. Mihalache and G. Vigny, [Collet, Eckmann and the bifurcation measure](https://perso.pages.math.cnrs.fr/users/thomas.gauthier/Lebesgue.pdf), Theorem A, Corollary 1 and §4. T. Gauthier, [Strong bifurcation loci of full Hausdorff dimension](https://perso.pages.math.cnrs.fr/users/thomas.gauthier/Misiurewicz.pdf), Theorems 1.2 and 1.4, and [Dynamical pairs with an absolutely continuous bifurcation measure](https://numdam.org/item/10.5802/afst.1735.pdf), Proposition 3.2.
- T. Gauthier, Y. Okuyama and G. Vigny, [Hyperbolic components of rational maps](https://arxiv.org/pdf/1705.05276), Definition 1.1 and Theorems C and E. J. Kiwi and M. Rees, [Counting hyperbolic components](https://arxiv.org/pdf/1003.6104), introduction. M. Hao and Z. Ji, [Equidistribution speed of iterated preimages for rational maps on the Riemann sphere](https://arxiv.org/pdf/2602.13950v3), introduction.
- Further scope comparisons from the abstracts of [DeMarco, Koch and McMullen](https://arxiv.org/abs/1709.06866) and [Saenz and Samji](https://arxiv.org/abs/2608.13850), and the related [PC-11408 issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/16093) with [fixed materials](https://github.com/gitchw/physics-commons-contributions/tree/91a57b41c6a06119c461ce31d6b17257fcf80efd/pc11408).
