# PC-91582 · Approximating the supercritical finite-connection shape

**Partial result.** For nearest-neighbour bond percolation on ℤ³, the normalized shapes vary locally Lipschitz-continuously above criticality. If they have more than one limit as p decreases to p_c, their limits form a connected continuum. An explicit sequence of finite-box calculations has exactly the same set of subsequential limits in support-function coordinates. The limiting shape and its uniqueness remain open.

## Quantitative bounds

Let L pass the local test in [Section 1 of the proof](proof.md). For a Euclidean unit vector u, let F(p,n,u) be minus the logarithm of the probability that the cluster of 0 contains the rounded point nu and stays entirely inside the cube of radius 8n. Normalize in every case by the same axial direction e₁. For n ≥ C L⁴ we obtain

    sup_u | F(p,n,u) / F(p,n,e₁) − ξ_p(u) / ξ_p(e₁) | ≤ C L² / √n.

If the same L passes at p and q, the Hausdorff distance of the two normalized shapes is at most C L^(3/2) |p−q|. Constants are uniform up to any fixed upper parameter strictly below one. Section 6 gives a rational grid using neither p_c nor a critical exponent. Only a further bound on its scale in powers of the inverse distance to criticality uses [Demin's recent preprint](https://zenodo.org/records/25188363).

The argument counts oblique cuts of the filled boundary of a large finite cluster and rounds a convex decomposition to recover a prescribed target. A separate exploration certifies the open connection and rules out escape to infinity. This controls the change in probability under a change of bond parameter. The finite calculations can be extremely large.

## Review and reproduction

- [Proof and references](proof.md) give the definitions, both theorems, the discrete criterion and the relation to the fixed-parameter literature. See the [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091582/) and [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15753).
- [Work log](log.md) records sources, methods and checks. OpenAI Codex assisted with research, proof development, drafting and testing.
- From this directory run `python -B -S check.py` with Python 3.10 or later and compare with [check_output.txt](check_output.txt). The program uses only the standard library. Lines beginning with REJECT are expected negative controls.

The problem is assessed by expert review. The deterministic tests cover finite examples of the ingredients, including boundary conditioning, slab exits, rerouting, tilted slices, adaptive sampling and grid coverage. They neither verify the infinite-volume theorems nor compute the near-critical limit.
