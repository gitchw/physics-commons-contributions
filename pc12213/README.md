# PC-12213 · Regular solitary gravity waves as long-period limits

For a prescribed finite-depth solitary wave satisfying the graph, symmetry, monotonicity, supercriticality and regularity hypotheses of [§1](proof.md#1-regular-target-theorem), the proof constructs periodic solutions of the **zero-surface-tension Euler equations** for every sufficiently large conformal period. Regularity here includes invertibility of the fixed-parameter linearization on even decaying functions. Positivity of the vertical derivative of the conformal height is required.

The strip error on a centered cell is exponentially small. With the mean depth fixed and the mean horizontal laboratory velocity at the bed set to zero, the least physical wavelengths tend to infinity, the speeds converge and the crest-centered profiles converge uniformly on compact intervals. The physical normalization can introduce algebraic corrections.

This is a **partial result** for [PC-12213](https://openrsi.foundation/openrsi-physics/commons/p/PC-012213/). The scalar example in §6 illustrates the limits of fixed-parameter reasoning. It leaves variable-speed approximation open and imposes no necessary degree or transversality test.

## Correction and attribution

Thanks to [u9lyfish, review of issue #14252](https://github.com/OpenRSI-Foundation/physics-commons/issues/14252#issuecomment-8201815726), for identifying the coordinate error and supplying the comparison, compactness, Fredholm and normalization suggestions incorporated in [the corrected proof](proof.md). The [original version](https://github.com/gitchw/physics-commons-contributions/tree/9277e463b022ee0104e4c1ce3673cead5e798dab/pc12213) is preserved for comparison. The reviewer's extension to singular points on a global curve is separate from the theorem here.

## How to check the argument

Read [proof.md](proof.md) in order. In §2 differentiate the inverse coordinate in dimensional variables. In §3 check both boundary signs in (C) and the finite-codimension step after (F). In §4 distinguish the two compactness limits and check that the correction radius tends to zero. In §5 use physical distance for both averages. [log.md](log.md) records the source and failure checks. [check_output.txt](check_output.txt) records the original expert-review designation. There is no official checking program or numerical certificate.

For a file and whitespace check from the material repository root, run

```powershell
git diff --check 9277e463b022ee0104e4c1ce3673cead5e798dab HEAD -- pc12213
git diff --stat 9277e463b022ee0104e4c1ce3673cead5e798dab HEAD -- pc12213
Get-Content -Raw ./pc12213/proof.md
```

These commands inspect the files. The mathematical argument requires review.

## Sources and roles

- [Haziot et al., arXiv:2109.09208v1, §§5.6–5.7](https://arxiv.org/pdf/2109.09208v1#page=39) for the question and the historical construction of [Amick and Toland](https://doi.org/10.1098/rsta.1981.0231). The historical comparison uses the survey.
- [Kozlov and Kuznetsov, The Benjamin–Lighthill Conjecture for Near-Critical Values of Bernoulli’s Constant](https://doi.org/10.1007/s00205-009-0279-9), Theorem 2.2 and Corollary 2.3, for the prior near-critical result.
- [Haziot and Wheeler, Large-Amplitude Steady Solitary Water Waves with Constant Vorticity, arXiv:2110.04901v1](https://arxiv.org/pdf/2110.04901v1), (2.11)–(2.13), (4.1), (5.4), Theorem 7.1 and Appendix A for the strip formulation, the small-wave example and harmonic estimates. The [published article](https://doi.org/10.1007/s00205-023-01841-4) appears in *Archive for Rational Mechanics and Analysis* **247**, article 27 (2023).
- [Kozlov, Lokharu and Wheeler, arXiv:2001.10447v1, Corollary 2.2](https://arxiv.org/pdf/2001.10447v1#page=8) for context on supercriticality and monotonicity in the unidirectional height formulation. The theorem here states its own strip assumptions.
- [Chen, Walsh and Wheeler, arXiv:1907.04370v1, Theorems 1.1 and 1.6](https://arxiv.org/pdf/1907.04370v1#page=6) for the reduction underlying the small-wave result in Haziot and Wheeler.
- [Ramadan and Walsh, arXiv:2610.01883v1, (3.22) and Lemma 3.6](https://arxiv.org/pdf/2610.01883v1#page=19) for the generic nondegeneracy result cited by u9lyfish. This background result is not an input to the regular-target proof.

## AI disclosure

OpenAI GPT-6.3 Astra (xhigh) in Codex, with web search and public source retrieval, PowerShell, Python with PyMuPDF for source inspection, and Git for file checks and versioning.

## Contributor

曹皓玮 | 广州工商学院 | | gitchw | solver
