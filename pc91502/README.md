# PC-91502 · How many inclusions near balls can share one far field?

**Partial result for [Physics Commons PC-91502](https://openrsi.foundation/openrsi-physics/commons/p/PC-091502/)**

曹皓玮 | 广州工商学院 | | gitchw | solver

In both dimensions, the high-index pairs constructed near sufficiently large reference pairs of [Wu and Yang, Part II, v2](https://arxiv.org/html/2612.38270v2) **cannot be enlarged to triples by adding another sufficiently spherical body** with scaled radius in a prescribed compact interval of positive radii. The new body can have a different center, break axial symmetry and cross a given boundary.

All three experiments use the same $k,q,\lambda,e$ and full nonzero complex pattern. Distances are measured after scaling by $k\sqrt q$. Fix $\lambda>0$, the reference pair and the compact interval first. The result holds in a neighborhood of that pair for sufficiently large $q$. At $\lambda=1$ the neighborhoods use Hausdorff distance. For $\lambda\ne1$ they use the $C^{1,\alpha}$ norm of radial graphs for fixed $0<\alpha<1$.

More generally, at $\lambda=1$ any compact set of regular ball radii has a neighborhood in which the multiplicity is at most two for large $q$. Regularity means the two exclusions in Wu and Yang (2.6). The bound is attained for sets including suitable matched radii, using their existence result. For a flux jump, see the additional tests in Theorem 1.

**The unrestricted existence question remains open.** There is no restriction in the original problem forcing all candidates to be close to balls, or their scaled radii to stay in a compact interval.

## Reading guide

1. [Main proof](proof.md), §§1–3. Two real fields normalized from the same complex solution force a common center and a scalar constraint on limiting radii. The transfer argument allows a resonant third limit.
2. [Main proof](proof.md), §§4–6. A boundary sign test handles two candidates approaching the same ball at equal density. For a flux jump, a Robin trace estimate on the intersection keeps a nonzero limiting shape difference. Two angular identities then exclude that difference at the large reference pairs. These steps turn a static radius count into a positive-frequency theorem.
3. [Finite-frequency bounds](bounds.md). For $\lambda=1$, at least two bodies of any triple must have $k\max(1,\sqrt q)\operatorname{diam}(D)$ greater than $1/2$ in dimension two or $3/4$ in dimension three. For $(\lambda-1)(\lambda q-1)\le0$, a nested triple requires a Dirichlet index difference of at least four between the endpoint transmission forms.
4. [Method log](log.md). Public sources, scope comparisons, unsuccessful shortcuts and verification times. The main analytical inputs are [Wu and Yang](https://arxiv.org/html/2612.38270v2) for the normalization and ball formulas and [Dong, Theorem 1.2](https://arxiv.org/pdf/2004.09365) for interface estimates. The proofs link to additional sources where used.

## Reproduction

The official verification mode is expert review. Read the proofs for the mathematical claims. From the root of the materials repository, with Python 3.10 or later and Git, run

~~~sh
python -B pc91502/check.py
git diff-tree --root --check HEAD -- pc91502
~~~

Compare the first output to [check_output.txt](check_output.txt). The [standard-library script](check.py) uses rational arithmetic for selected identities, series bounds, constants and eight negative controls. It has no external data or dependencies. It does not solve the transmission equations, certify the literature constructions or prove the limiting arguments.

OpenAI Codex assisted with literature comparison, mathematical development, review, programming and writing. The checks include a separate review of the radial sign and corrected constants. No independent external review or platform verdict is claimed.
