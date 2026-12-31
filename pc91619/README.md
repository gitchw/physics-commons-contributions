# PC-91619 · A cube-root remainder for the joint query budget

[Denis Titov, issue 16103](https://github.com/OpenRSI-Foundation/physics-commons/issues/16103) already gives a public proof of the two leading coefficients for a single exact transposition circuit family. That submission was awaiting review at the time of comparison. The improvement here is a simultaneous **$O(d(\ln d)^{1/3})$ additive bound on total and post-delivery queries** while retaining this order at delivery. Write $X=\ln d$. The [proof](proof.md) gives the following costs for $U\in U(d)$.

| Event | Calls from the start | State or action |
| --- | --- | --- |
| Delivery | $dX/4+O(dX^{1/3})$ | Release the exact transposed data, retaining one input-independent record. |
| Completion | $dX/2+O(dX^{1/3})$ | Return every ancillary register to its initial state up to the shared phase $(\det U)^W$. |

Reset takes $dX/4+O(dX^{1/3})$ additional calls and uses only the workspace. All calls, including preparation, are ordinary forward uses of $U$. No approximation, controlled oracle, adjoint oracle or postselection is used.

## What changes relative to the earlier solution

Zhang, Tang and Wang (ZTW) identify the relevant cost with the largest occupied record width. Finishing an early-delivery schedule with many short columns is cheap in cells but expensive in width. Appendix D.7 of their paper gives total leading coefficient $1/4+1/\ln 4$ for early delivery.

Titov's [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/b3df9b53770cca7a20291c2c52059a2a028ff195/pc-91619/proof.md) reaches total coefficient $1/2$ using fixed log shifts below four and a diagonal argument. Its delivery bound already has a cube-root remainder. Both approaches use log-height profiles, prefix inequalities and the ZTW machinery.

We combine the triangular arrays of ZTW B.11 in amplitude. In log height their two edges are one-sided exponential integrals. A positive profile with slowly varying log slope gives strict dominance at a displacement approaching four. An exact finite prefix formula transfers that margin to all integer cuts, including those near zero where a separate lower bound is needed. Each variable short stage can now shrink the scale by a factor approaching $e^4$. This reduces the additional width to $X/4+O(X^{1/3})$. A **single** terminal diagram remains, so even arbitrarily small positive weights are included. The complement representation clears the record at total call $1+dW$.

Section 7 shows that a log span $Y$ forces displacement loss at least of order $1/Y^2$ under the common window inequality. Our variable slope achieves this order. For the specific linear slope, size law and tail in Titov's fixed proof the total excess above $dX/2$ is at least of order $dX/\ln X$, consistent with the earlier leading term. This comparison depends on those choices. No second-order lower bound for unrestricted circuits is claimed.

The proof is asymptotic and uses very large parameters. It gives no practical dimension threshold or minimum gate count for small instances.

## Verification

The [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091619/) assigns expert review. There is no official checking program. From this folder, using Python 3.13 with the standard library, run

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The [local checks](check.py) invert small arrays cell by cell, test the prefix formulas and a finite three-atom join with exact fractions, bound selected scalar integrals by rational series, and check compensation and the determinant phase. Further checks cover the linear-ramp midpoint obstruction and finite cutoff bounds. Negative controls also cover the entrance offset, failed joins and a missing phase. The finite tests illustrate the construction. The all-dimensions argument is in [proof.md](proof.md). See [log.md](log.md) for source checks, parameters and reproduction notes.

## Sources and scope

* [Physics Commons PC-91619](https://openrsi.foundation/openrsi-physics/commons/p/PC-091619/) and [Xiaotian Li's proposal, issue 15874](https://github.com/OpenRSI-Foundation/physics-commons/issues/15874) specify the task and review criteria.
* Denis Titov, [issue 16103](https://github.com/OpenRSI-Foundation/physics-commons/issues/16103) and [pinned proof, especially Sections 2–5](https://github.com/DTitovAI/physics-commons-research/blob/b3df9b53770cca7a20291c2c52059a2a028ff195/pc-91619/proof.md), for the previous simultaneous result and the comparison in Section 7.
* Lei Zhang, Ziao Tang and Xin Wang, [Optimal Number of Queries for Deterministic and Exact Unitary Transposition](https://arxiv.org/html/2612.48792v1). We use Theorems 1 and 2, Proposition 7, Lemmas 8 and 10, Appendices B.2–B.4 and B.7–B.11, and the canonical eraser of Proposition 21. Appendix A.1 supplies the quantitative delivery lower bound. Proposition 23 gives the original joint benchmark.
* Yu-Ao Chen, [Transposing an Unknown Unitary Takes Theta(d log d) Queries](https://arxiv.org/html/2612.48615v1). Theorems 1 and 3 and Corollary 4 provide context for the marked-diagram method. The construction here uses the ZTW formulation.

OpenAI Codex with GPT-6.3 Astra (xhigh) assisted with research, derivation, drafting and verification. No external review is claimed.
