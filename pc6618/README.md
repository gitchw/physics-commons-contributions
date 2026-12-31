# PC-6618 · Unbranching from one side of a saddle orbit

**Partial result for [Physics Commons PC-6618](https://openrsi.foundation/openrsi-physics/commons/p/PC-006618/).** Keep the substantial, weakly J∗-stable holomorphic disk of polynomial automorphisms of ℂ² of fixed dynamical degree d ≥ 2. If even one member is quasi-expanding **or** quasi-contracting in the Bedford–Smillie sense, the closure of the continued saddle graphs gives a holomorphic motion of all J∗ over the entire disk. Without either uniform condition, every ergodic weak limit of mixtures of saddle-cycle measures gives full measure to points whose graphs are disjoint from every other graph throughout the disk.

The [proof](proof.md) starts from a pointwise test. In either time direction take a sequence of saddles tending to x. Normalize the unstable parametrizations by unit maximum forward escape on the unit disk. If the maximum stays bounded below along the sequence on **each** fixed smaller disk centered at zero, x has a unique continuation that cannot meet another graph anywhere. The lower bound may depend on the radius. A product over the parameter roots counts multiplicities, so the test needs no lower bound for the first derivative of the charts. A compact space of sequences of logarithmic expansion factors gives the measure statement.

[BD] proves unbranching at one-sided regular exposed points and propagation of quasi-expansion. The additional step here handles the collision test without a uniform graph radius and applies it to the whole quasi-expanding or quasi-contracting case and to periodic measure limits. The measure conclusion overlaps [BD] for hyperbolic ergodic measures. In particular a conservative base forces hyperbolicity of these ergodic limits by the two applications of Harnack in [Section 7](proof.md#7-relation-to-prior-results). The extra scope is the possible zero-exponent case in a dissipative disk without the sufficiently small Jacobian hypothesis of [BD, published Example 4.9], and its time reverse. No example outside all earlier regularity criteria is asserted.

For a general collision both directions would have to degenerate as specified in Section 5. We do not rule this out, exhibit such a collision or deduce J = J∗.

## Reader checks

Read Sections 1–2 for the result and the scalar root-product argument. Section 3 checks transport of escape, including exceptional parameters in simultaneous Hénon coordinates. Sections 4–6 prove the applications. Section 7 compares the claims with prior work.

From this directory run `python -B -I verify.py` using Python 3.13 with the standard library. The reference run used Python 3.13.9. Compare with [check_output.txt](check_output.txt) after normalizing line endings. No network or packages are required. See [log.md](log.md) for the dated checks and an initial grid failure.

- The root test compares exact multiplication determinants with direct complex root products, including a sixfold root. Local examples drop each avoidance condition. Synthetic weights test why a positive average alone is insufficient for a full-measure assertion without ergodicity.
- Exact rational iterates of the shear conjugates of H(x,y) = (x² − 3y/5,x) test an exceptional change of degree. With Aₜ(x,y) = (x + t y⁵,y), the original-coordinate escape rate at Aₜ(4,0) has factor 5/2 for t ≠ 0 and 1 at 0 by (4). The printed finite-iterate logarithms need not give the limiting factor.
- The second example uses (x² − 9.76 − 0.6y,x) and the two phases (2,−3.6), (−3.6,2). Forward and inverse tests build charts by nonlinear iteration from tangent vectors. They estimate the normalization by angular search, recover the one-step scales from tangent maps, and recompute escape on independently shifted angular grids for (8) with n from 1 to 4. Normalization uses an escape threshold of 10²⁴ and the check uses 10⁶⁰. In the inverse escape sector the dominant coordinate follows y ↦ y²/0.6 + O(y). Summing the leading logarithmic correction adds −log(0.6)/2ⁿ at a cutoff after n iterates. An independent test compares this estimate and the uncorrected one against nine exact rational inverse iterates from (0,10³⁰). Swapping the first scale with that of the other phase is a negative control.

The samples are cross-checks of ingredients. The angular searches and logarithms are floating point, with no certified global optimization. The analytic assertions require expert review. Physics Commons provides no checker here.

## References

- **DL** · R. Dujardin and M. Lyubich, [Stability and bifurcations for dissipative polynomial automorphisms of ℂ²](https://arxiv.org/pdf/1305.2898), arXiv v2, §§1, 3–4. The numbering here follows the preprint.
- **BD** · P. Berger and R. Dujardin, [On stability and hyperbolicity for polynomial automorphisms of ℂ²](https://arxiv.org/pdf/1409.4449), §§2–5. Compare [the published version](https://www.numdam.org/item/10.24033/asens.2324.pdf), especially Proposition 4.4, Example 4.9, Theorem 4.10, Corollary 4.11 and Proposition 5.4.
- **BS** · E. Bedford and J. Smillie, [Polynomial diffeomorphisms of ℂ² VIII, Quasi-expansion](https://arxiv.org/pdf/math/0103037), §1, Theorems 1.2 and 4.6, §5.
- **S** · Z. Słodkowski, [Extensions of holomorphic motions](https://www.numdam.org/article/ASNSP_1995_4_22_2_185_0.pdf), introduction and Theorem 1, pp. 185–186.
- **BGS** · E. Bedford, L. Guerini and J. Smillie, [Hyperbolicity and quasi-hyperbolicity in polynomial diffeomorphisms of ℂ²](https://arxiv.org/pdf/1601.06268), §1, especially Definition 1.2 and the discussion before it.
- **ICM** · R. Dujardin, [Geometric methods in holomorphic dynamics](https://ems.press/content/book-chapter-files/33257), §2.2.1.
- **CL** · R. Dujardin, [A closing lemma for polynomial automorphisms of ℂ²](https://arxiv.org/pdf/1709.01378), Theorem 1.1.
- **H** · R. Dujardin, [Saddle hyperbolicity implies hyperbolicity for polynomial automorphisms of ℂ²](https://intlpress.com/site/pub/files/_fulltext/journals/mrl/2020/0027/0003/MRL-2020-0027-0003-a005.pdf), Main Theorem.
- **CD** · S. Cantat and R. Dujardin, [Multiplier rigidity for complex Hénon maps](https://arxiv.org/pdf/2603.09445), Theorem D.
- **EQ** · R. Dujardin, [Polynomial automorphisms of ℂ² with the same equilibrium measure](https://arxiv.org/pdf/2610.37600), §1.1.
- **BS6** · E. Bedford and J. Smillie, [Polynomial diffeomorphisms of ℂ² VI, Connectivity of J](https://arxiv.org/pdf/math/9612203), Theorem 0.1, inspected for comparison with [DL, §4.5].
