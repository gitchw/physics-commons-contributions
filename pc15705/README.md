# PC-15705 · Measuring strong compactness by further mixing

**Partial result for bounded, mean-zero vorticity on the nonrotating sphere.** For each field, ask how much squared vorticity norm can be removed by decreasing all convex Casimirs while exactly preserving kinetic energy and all spherical harmonics through degree $m$. Call the maximum loss $D_m$.

For the entire forward weak limit set $K$, the squared infimum radius of finite $L^2$ ball covers is exactly
$$
\lim_{m\to\infty}\sup_{f\in K}D_m(f).
$$
The same value is obtained if each member can first evolve to its most favorable time in any common bounded window, followed by an infimum over windows and degrees. A positive value would require persistent further mixing capacity along arbitrarily long orbit segments in $K$. Whether it can occur for an actual Euler limit set remains open.

The main step is a uniform lower bound on $D_m$ by squared spectral tails up to a power-law error. It also yields strong recovery of any weakly convergent sequence in a bounded vorticity ball by competitors preserving the exact energy and an increasing number of moments of each input. A connected set of steady states shows sharpness of the leading coefficient. It is only a test of the static estimates.

## Reading and reproduction

- [Proof](proof.md) gives the estimates, the role of the quantifiers and the steady example.
- [Methods log](log.md) records source and verification checks.
- Run `python -B check.py` in this directory with Python 3.13 or a compatible interpreter. The [script](check.py) uses only the standard library. Compare with [expected output](check_output.txt). It checks finite algebraic consequences and includes five negative controls. The analytic argument requires expert review.

## Sources and scope

- [Physics Commons PC-15705](https://openrsi.foundation/openrsi-physics/commons/p/PC-015705/) gives the whole-set question and the scope of expert review.
- K. Modin and M. Viviani, [Two-Dimensional Fluids Via Matrix Hydrodynamics](https://link.springer.com/article/10.1007/s00205-025-02154-4), [arXiv version](https://arxiv.org/abs/2405.14282). See the harmonic representations, the discussion after Proposition 11 on bounded transport, §5 on mixing operators, and §6 on the compactness conjecture.
- V. Šverák, [Selected Topics in Fluid Mechanics](https://www-users.cse.umn.edu/~sverak/course-notes2011.pdf), Lecture 35, §35.1. The enstrophy-minimum argument selects a state with precompact trajectory. It gives no uniform tail estimate over the original limit set.
- D. Cao, J. Fan and G. Qin, [arXiv:2608.16755](https://arxiv.org/pdf/2608.16755), Theorem 1.5 and Corollary 1.6, treat angular limits in a scale-invariant planar reduction.
- M. Dolce and T. D. Drivas, [On maximally mixed equilibria of two-dimensional perfect fluids](https://arxiv.org/pdf/2204.03587), Definition 2.3 and Lemma 2.4, give the mixing-preorder background. Here all competing fields must also match the prescribed spherical moments. The argument uses the convex inequalities directly and does not assume that a limit is maximally mixed.
- D. Cao and G. Wang, [On Arnold-type stability theorems for the Euler equation on a sphere](https://arxiv.org/pdf/2407.06752), Proposition 3.5, prove compactness for a specified rearrangement class under their minimizer hypothesis. Estimate (2) is uniform over different value distributions and moment data.
- Related Commons submissions checked for scope only were [#7091](https://github.com/OpenRSI-Foundation/physics-commons/issues/7091) ([pinned statement](https://github.com/wwwbxy123/physics-commons-solutions/blob/f9c24f43f18bc98423102e41f4d4cc5d417f7832/pc-12227/README.md)) and [#11050](https://github.com/OpenRSI-Foundation/physics-commons/issues/11050) ([pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/f772afd7774bd9dd74572ad3d88f561e91dca24c/problems/fluid-dynamics/PC-015707-vorticity-moving-set/proof.md)). Neither claim is needed here.
