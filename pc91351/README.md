# PC-91351 · A quantitative Payne comparison on rectangles and three families of triangles

For every rectangle of any aspect ratio, every right isosceles triangle, every equilateral triangle and every $30^\circ$–$60^\circ$–$90^\circ$ triangle, the clamped buckling and membrane eigenvalues satisfy

$$
\Lambda_k>\lambda_{k+1}\qquad\text{for all }k\ge1.
$$

This includes all even indices, with no restriction on multiplicities. The last triangle has no nonidentity Euclidean symmetry. The [proof](proof.md) gives an explicit additive margin $r C_n/5000$ in normalized units. For each fixed shape this lower bound grows at least on the scale $\sqrt{\lambda_{k+1}}/\log(2+\lambda_{k+1})$ at high frequency.

The estimate also gives an index-dependent tolerance for inward perturbations. Removing a relatively closed set of zero local $H^1$ capacity preserves the lower bound. Bounded disjoint unions of pieces satisfying the strict comparison at every index inherit the strict comparison. The question on arbitrary bounded planar open sets is unresolved in this work.

## Reading and replay

Read Sections 1–2 of [proof.md](proof.md) for the normalization and the dimension argument, Sections 3–4 for the rectangular lattice, Section 5 for the triangular lattice and Section 6 for transfer to other domains. The proof uses the closure definition of $H^2_0$ throughout.

From the directory containing this README, run the following with Python 3.10 or later. Only the standard library is used. Both commands are offline and write no files.

```sh
python -I -B verify.py
python -I -B audit.py
```

* [verify.py](verify.py) checks the finite rational inequalities of Sections 3 and 5. It also tests constants, reflection orbits and four deliberately weakened estimates. The infinite ranges are proved analytically. The missed inequalities in the negative controls are failures of those estimates, with no implication of a spectral counterexample.
* [audit.py](audit.py) independently sorts selected Dirichlet levels and checks the use of Fourier coefficients. It includes a nearly square rectangle with distinct levels in a single short interval. This diagnostic has no role in proving a continuum of aspect ratios or all indices.
* [check_output.txt](check_output.txt) gives the combined output. [log.md](log.md) records the method, checks and limitations. Physics Commons lists expert review and provides no official program for this question.

## Sources and scope of the advance

1. [Physics Commons, PC-91351](https://openrsi.foundation/openrsi-physics/commons/p/PC-091351/) and [Xiaotian Li's proposal, issue 13178](https://github.com/OpenRSI-Foundation/physics-commons/issues/13178). The proposal handles the second index for long rectangles using a projected derivative and a sine tail. We build on that calculation. The new argument selects a lattice label at each threshold, combines constraints, and reserves weights for neighboring levels.
2. [M. Levitin and I. Polterovich, arXiv:2609.12235v2](https://arxiv.org/pdf/2609.12235v2), Theorem 1 and Remarks 4 and 7. The odd-index theorem already implies the weak comparison at even $k$ with $\Lambda_k=\Lambda_{k+1}$. Their skew form can be invertible in even dimension.
3. [D. Buoso and V. Lotoreichik, arXiv:2610.20097v1](https://arxiv.org/pdf/2610.20097v1), especially Theorem 3.1. A periodic direction in the flat cylinder retains the interval obstruction. The derivative constraints from the two pairs of clamped edges of a rectangle are unavailable there.
4. [P. Wu and Q. Peng, manuscript at 5fba94e](https://github.com/zxcipo753/payne-eigenvalue-comparison-planar-convex-domains/blob/5fba94ef0b36b3c10658d3e872f7b3071c9b4c83/main.tex). They report strict comparisons at indices two and four for planar convex sets, a sixth-index range, odd-index strictness under a corner hypothesis, and all-index comparisons on ellipses and concentric shells. Those overlapping cases are prior work. Their computer-assisted proofs are not inputs here.
5. [E. Ercan, Zenodo record 25750686](https://zenodo.org/records/25750686), Theorems 1.2–1.4 and Question 12.1. The symmetry criteria cover further indices, for example on a domain with threefold rotation when $3$ does not divide $k$. Our estimates do not require a character condition on any buckling eigenspace.
6. [G. Liu, withdrawal notice for arXiv:2109.02561v2](https://arxiv.org/abs/2109.02561v2) and [L. Friedlander's comment](https://arxiv.org/abs/2109.08821). The withdrawn all-index argument is not used.
7. [J. P. Kelliher, Pacific Journal of Mathematics 244 (2010), Theorem 1.1](https://msp.org/pjm/2010/244-1/pjm-v244-n1-p05-s.pdf). The strict same-index result is useful background. We work directly on the clamped closure and need no identification with Stokes eigenfunctions.
8. [P. Wu and Q. Peng, A Uniform High-Index Dirichlet–Buckling Separation for Planar Convex Domains](https://github.com/zxcipo753/uniform-high-index-dirichlet-buckling-separation-planar-convex/blob/529749be1e0fad6c74789cccb00fc012be30693e/main.tex), uniform separation theorem and elongated-domain corollary. They report a stronger index shift of order $\sqrt{k}$ for all sufficiently large indices on convex planar domains, and a strict one-step shift at all indices for sufficiently elongated convex domains. Both thresholds are non-effective. Their [higher-dimensional extension](https://github.com/zxcipo753/uniform-buckling-separation-stokes-obstruction-convex-bodies/tree/dc8f9ef7a8257f967465ff4b1fd2b457e39a49f1) also records the planar overlap.

The contribution concerns the uniform treatment of the listed families at **all** indices and the quantitative bound. No claim of priority is made for special indices covered by earlier work.

## Credit and tools

曹皓玮 | 广州工商学院 | | gitchw | solver

OpenAI GPT-6.3 Astra (xhigh) in Codex assisted with research, proof development, checks and writing. The tools used were web search, GitHub CLI for read-only lookups, PowerShell, Python including PyMuPDF for reading papers, and Git. The two replay scripts require no third-party libraries.
