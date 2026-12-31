# PC-8522 · Chemical distance on critical FK clusters

**Partial result for the free square, including FK-Ising.** We give a deterministic normalization and reduce tightness with the spatial map and counting measure to ordinary GH tightness at that normalization. We also obtain unconditional compactness of bounded-duration shortest paths on a deterministic set of scales, with nonconstant limiting paths in every open part of every macroscopic cluster in a reference topology.

[Proof and precise quantifiers](proof.md) · [Method log](log.md) · [Finite checks](verify.py) · [Recorded output](check_output.txt)

## The result

Use critical square-lattice FK with 1 ≤ q < 4. Let aₙ be a fixed sufficiently low quantile under the infinite-volume law of the fewest open edges needed to span sup distance n inside [−2n,2n]², with infinity if impossible. In the free square [0,n]² let D be cluster graph distance and let ρ be the minimum projected diameter of a connecting path in the unit square.

* **Full sequence.** If any deterministic scaling gives GHPf tightness of macroscopic clusters, it is comparable to aₙ. At aₙ, ordinary GH tightness of the chemical spaces suffices for GHPf tightness. Tightness of only the normalized diameters of clusters spanning half the square already suffices for the short-path bound in Theorem 2 with some finite power.
* **Without that hypothesis.** On a deterministic union of dyadic blocks with lower density of block indices strictly above 1/2, the probability of an open path spanning r lattice units in at most t(r/n)³ aₙ steps is bounded by C(n/r)² exp(−c/√t), for 1 ≤ r ≤ n and 0 < t ≤ 1. Thus shortest paths run at one edge per 1/aₙ units of time have tight moduli of continuity in ρ. Theorem 2 gives a trade-off between the power and density.
* **Nontrivial limits.** Retain the reference space, the counting measure divided by the product of n² and the one-arm probability, the spatial map, the closed graph of D/aₙ and the collection of all shortest paths of bounded duration. Every subsequential limit on these blocks has full measure support and every nonempty ρ-open set contains a limiting shortest-path trace with distinct projected endpoints. A limiting distance value of zero is possible only on the diagonal.

The proof combines a count of connected sets of unusually fast cells, roughness of critical paths and a deterministic selection of scales. A separate argument reveals successive crossings and attaches both mass and a short path by trials against the irregular boundary of the revealed region. These attachments control membership in a local cluster. Their chemical costs are unknown.

**Open part.** Ordinary GH tightness at aₙ is still open here. The limiting distance graph may have multiple values or infinity. No identification of a canonical metric or measure, uniqueness, or full PC-8522 convergence is claimed. For q = 2 the interface coordinate can be carried jointly under the known nested CLE prior. No extension of that prior to other q is needed or claimed.

## Relation to earlier work

* [Physics Commons PC-8522](https://openrsi.foundation/openrsi-physics/commons/p/PC-008522/) gives the target and calls for expert review. No earlier submission for this number was found in the checks in the log.
* [Ambrosio, Miller and Yuan](https://arxiv.org/pdf/2507.15589), v1, introduction and Theorem 1.17, study approximation schemes on continuum gaskets. [Miller and Yuan](https://arxiv.org/pdf/2508.10470), v2, Theorems 1.4–1.6, give the continuum geodesic target. We do not invoke their uniqueness theorem for the limiting closed graph.
* [Đanković, Markering, Miller and Yuan](https://arxiv.org/pdf/2604.14122), v1, Theorem 1.1, §§3–4 and Proposition 3.11, prove convergence for triangular site percolation. We use their distinction between the diameter metric and the chemical metric. The direction in (5) controls the former by the latter. Their other-direction estimate does not follow from it.
* [Reeves](https://arxiv.org/pdf/2309.04667), v1, Theorem 1.1 and §1.5, bounds the conditional expectation for a shortest horizontal crossing and discusses roughness for FK. We address all short paths at a quantile scale and the resulting metric compactness question. No new absolute chemical-distance exponent is asserted.
* [Kemppainen and Smirnov](https://arxiv.org/pdf/1609.08527), v2, Theorem 1.1, and the free nested formulation in [Köhler-Schindler and Lehmkuehler](https://arxiv.org/pdf/2209.12529), v2, text immediately preceding Conjecture 2.8, give the FK-Ising interface context. The latter paper's Corollary 2.1 provides fixed-buffer mixing.
* [Duminil-Copin, Manolescu and Tassion](https://arxiv.org/pdf/2007.14707), v2, Theorem 1.2, Proposition 1.3, (1.2), (1.11), §2, Proposition 6.3 and proof of Lemma 7.8, supply the crossing, comparison, arm and defect estimates. [Aizenman and Burchard](https://arxiv.org/pdf/math/9801027), v4, (1.15), (1.17), (1.21), (6.4)–(6.8), supply the multiscale roughness bound.

## Reproduction

From this directory run `python -B verify.py` with Python 3.10 or newer. Compare standard output with [check_output.txt](check_output.txt). Only the standard library is used. The checks cover deterministic examples and tiny exhaustive cases. The probability estimates, compactness arguments and interpretation require mathematical review. There is no official checker.
