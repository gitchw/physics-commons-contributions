# PC-91356 · Hyperbolic triple bubbles

**Partial result.** For sufficiently small total volume in hyperbolic three-space, the standard triple bubble uniquely minimizes total interface area at the prescribed labeled volumes. The smallness threshold can be chosen uniformly over each compact set of positive volume proportions. This allows three unequal volumes. At arbitrary positive volumes there is a local quadratic perimeter bound.

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091356/) · [Original proposal by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/13198) · [Proof](proof.md) · [Work log](log.md)

## Scope and quantitative statement

Write $V=v_1+v_2+v_3$, and use curvature $-1$. Let $S$ be the standard triple bubble. Let $D(E)$ be the least volume on which the labels of $E$ and an isometric copy of $S$ disagree. Each physical interface counts once, so $P(E)$ is half the sum of all four perimeters, including the exterior. The competitors are measurable finite-perimeter partitions modulo null sets, with no connectedness restriction.

For every compact $K$ inside the positive unit simplex there are $V_K,c_K>0$ such that, if $v/V\in K$ and $0<V<V_K$, then

$$
P(E)-P(S)\ \ge\ c_K V^{2/3}\left(\frac{D(E)}{V}\right)^2 .
$$

For example this covers every sufficiently small triple in proportions $1:2:7$, and uniformly the region where every proportion is at least $1/100$. For an arbitrary fixed positive triple there are $c,\delta>0$ giving $P(E)-P(S)\ge c D(E)^2$ when $D(E)<\delta$. The proof gives no numerical threshold. Global minimality for arbitrary volume triples remains open here.

## What changes relative to prior work

- The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13198) compared small equal bubbles with three separated balls. The small-volume theorem here compares with every admissible partition, including disconnected ones, and proves equality rigidity. It does not give a numerical radius interval comparable to the proposal's restricted check.
- [Milman, Definition 3.1 and Conjecture 3.2](https://arxiv.org/pdf/2510.07078v2) give the family and the conjecture. [Corneli et al.](https://arxiv.org/pdf/0811.3413v2) treated double bubbles, with a volume ratio restriction in hyperbolic three-space. [Wang, Theorem 1.3 and Remark 12.8](https://arxiv.org/pdf/2611.00252v1) addresses hyperbolic double bubbles in dimensions at least three and explains why that proof stops there.
- [Wang, Theorem 1.1](https://arxiv.org/pdf/2611.01367v1) gives the hyperbolic **plane** triple theorem. Its Section 3 already establishes global volume coordinates and uniqueness within the standard family in the dimension needed here. The advance concerns comparison with competitors outside that family in dimension three.
- [Milman and Xu, Remark 1.4, Corollary 1.7 and Theorem 1.8](https://arxiv.org/pdf/2504.11185v1) obtain infinitesimal stability using admissible scalar fields. Here a separate angular and weighted Hessian argument controls all compatible facewise Sobolev fields after removing the volume and isometry directions. The nonlinear flux estimate and selection argument yield a local inequality for measurable competitors.
- [Milman and Neeman, Theorem 1.13](https://arxiv.org/pdf/2205.09102v4) supply the Euclidean classification used at zero curvature. [Leonardi and Maggi, Theorem 1.3](https://arxiv.org/pdf/1505.06709v1) supply improved convergence in Euclidean dimension three. Section 5 of the proof shows why this applies to the selected competitors with varying conformal metrics.
- [Wang on Sullivan's conjecture](https://arxiv.org/pdf/2612.10723v1) and [Lu et al. on cluster comparison](https://arxiv.org/pdf/2612.38858v1) do not give the negative-curvature three-volume perimeter comparison used here. In particular a first-moment inequality for partitions of the sphere at infinity concerns a different functional.

## How to check the result

The proof is analytic. Sections 3.2–3.3 address both four-cell vertices and determine the six isometry modes. Section 4 retains the tangential motion of the triple edges in the error estimates. Sections 5 and 6 remove regularity assumptions and exclude loss of mass to separated profiles.

Run `python -B check.py` in this directory with Python 3. [Expected output](check_output.txt) records four auxiliary checks and their negative controls. They cover the signs on the tetrahedral link, its characteristic polynomial, the polar Hessian integration identity and the flux coefficient. The polynomial comparisons use exact integer grids exceeding the separate degrees, so they check identities by interpolation. These checks do not address the analytic estimates and are independent of the project's expert review.

## Credit and tools

曹皓玮 | 广州工商学院 | | gitchw | solver

OpenAI Codex with GPT-6.3 Astra (xhigh) assisted with literature checks, proof development, drafting and verification. The accompanying log records public methods and limitations.
