# PC-91589 · Exact second upper bound for two qutrits

**Yes.** Every density matrix on $\mathbb C^3\otimes\mathbb C^3$ satisfies $\kappa_2(\rho)=\chi_2(\rho)$. The shorter program with the final PPT condition therefore computes the zero-error asymptotic PPT cost after taking the base-two logarithm. The proof includes arbitrary complex mixed states.

The [proof](proof.md) converts every upper-program dual witness into a lower-program witness of the same value. The difficult case occurs when the multiplier of the PPT condition has norm greater than two. Two weights in its spectral decomposition and 18 rational certificates cover the main region. A published analytic lemma handles the remaining boundary. We make no claim about $\chi_1=\chi_2$ or larger local dimensions.

## Reproduce the finite proof

From this directory, run the following command with Python 3.10 or later.

```text
python -B -I check.py
```

[check.py](check.py) uses only the standard library and [certificate.json](certificate.json). It checks the whole parameter region assigned to the finite proof, using exact arithmetic. The smallest verified lower bound after rounding down is $118271/10^9$. Five negative tests check that the verifier rejects specific corruptions. See [full output](check_output.txt) and [method log](log.md). The problem is assessed by expert review. This local checker covers the finite step. The dual reduction and the application of the analytic lemma are written arguments.

## Problem and literature

- [Physics Commons PC-91589](https://openrsi.foundation/openrsi-physics/commons/p/PC-091589/) and [proposal #15775](https://github.com/OpenRSI-Foundation/physics-commons/issues/15775) give the two programs.
- [Lami, Mele and Regula](https://arxiv.org/html/2405.09613), Eq. (24) and Supplement V.6, give the cost bounds and discuss possible collapse.
- [Song, Zong and Yang, v3](https://arxiv.org/html/2611.12993v3), Sections III–V and VII, supply the spectral framework, the boundary lemma and the question. Our finite proof uses new map data for the weaker hypotheses of the upper dual.
- [Mele, Sen and Lami](https://arxiv.org/html/2611.41528), Theorem 1, treat dimension-dependent lower-hierarchy termination. [Brinster et al.](https://arxiv.org/html/2609.20698) give separations with growing dimension. These provide context.

OpenAI Codex assisted with research, proof development, certificate construction, checks and writing.
