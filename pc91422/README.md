# PC-91422 · Finite switching and reflection symmetry with one negative block

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91422) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14083) · [Proof](proof.md) · [Work log](log.md)

For each strictly feasible period and acceleration bound, every minimum-cost boundary drive has finitely many switches and least period $P$. On every free arc the acceleration is strictly between zero and $A$. Distinct free arcs have disjoint open velocity ranges.

**If a minimizer has just one connected interval of acceleration $-A$ on the time circle**, its mode is even about the peak and its velocity is odd there. Each half from peak to trough has two interior switches, with $-A$, then $+A$, then the free equation. For every strictly feasible pair the matching equations for this one-block branch have exactly one solution up to translation.

The remaining question is whether a minimizer can have several separated negative saturation intervals. The proof neither establishes that the one-block candidate is always optimal nor classifies symmetric stationary drives with multiple blocks.

## What changes relative to previous work

| Source | Earlier result | Step taken here |
| --- | --- | --- |
| [Xinglang Zhang and Zhiqing Cui, fixed note](https://github.com/DelicateNorman/pendulum-acceleration-threshold/blob/62c7094b4106d57f34010008e21d032f66e17e6e/proof.md), §§2, 8–10 | Variational framework, switch moment and free equation. Uniqueness for sufficiently large $A$ at fixed $P$, with an asymptotic cost expansion. | Sections 3–4 exclude singular behavior above the free range and accumulation of switches without a large-budget limit. The expansion is unchanged. |
| [Zequn Xie, PCR-15302](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15302/), [issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/15302), [fixed proof](https://github.com/zqxie77/physics-commons/blob/0872291187b2cbcd11d75574accb3410dde6b58e/solutions/zqxie77/PC-91422/submission/proof.md), §§1–3 | Threshold, exclusion of repeated exceptional triangles, elliptic approximation and the switching multiplier (6) for all strictly feasible pairs. | We take the threshold and multiplier as inputs. Section 4 rules out **arbitrary** shorter-period minimizers by cutting and rotating closed pieces. A conserved quantity then separates free velocity ranges. |
| Xie, same proof, §§4–6 | Localization, symmetry, analytic opening and uniqueness just above the threshold, and cost results. | Section 5 deduces symmetry from a single negative block for arbitrary strictly feasible parameters, including the analysis of potentially asymmetric joins. Section 6 proves uniqueness and existence of matching on this branch by strict monotonicity. It makes no selection between this branch and multi-block competitors. |

Two background papers by A. Lazarus and E. Trélat treat optimal stiffness. In [arXiv:2507.13125, (1)–(2) and Theorem 1](https://arxiv.org/pdf/2507.13125) the minimized integral is that of the coefficient in the oscillator equation. See also [arXiv:2508.00006](https://arxiv.org/pdf/2508.00006) for the dynamical stabilization setting. For PC-91422 that coefficient is $-(1+u')$, whose integral is fixed at $-P$. Here the objective is the integral of squared pivot velocity. We claim no priority over material we could not inspect, including the full 1981 paper cited by the proposers.

## Reproduction

This is an analytic partial result for expert review. The project provides no official checker for this problem. For local floating-point diagnostics run the following from this directory with Python 3.10 or later, standard library only.

~~~sh
python -B -I check.py
~~~

The [recorded output](check_output.txt) lists acceleration bound, join parameter, critical period, constructed period, switch times from the peak, candidate cost and trace. Seven examples check the reconstructed branch by forward propagation, a second free-time integral, free impulse, conserved quantity, switching signs, the Wronskian and the trace implied by reflection. Additional checks sample the inequalities for the means and the ordering of nearby periods. Eight damaged rows must fail. A ninth test perturbs the positive saturation duration and adjusts the scale to match velocity. It passes the continuity, period and trace tests but fails the switching moment. These samples supply no proof of uniqueness or optimality.

Prepared with OpenAI Codex. No external verification code is needed.
