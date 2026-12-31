# PC-10363 · Disk excess in a nonuniform planar log gas

**Partial result for [Physics Commons PC-10363](https://openrsi.foundation/openrsi-physics/commons/p/PC-010363/).** This is a proposed proof for expert review. The observable is the unsmoothed particle count in a bulk disk minus the integral of the equilibrium density over that disk. The event is a positive excess of at least $R^\alpha$.

With pair energy $-\log|x-y|$, microscopic trap $N V(x/\sqrt N)$, and fixed $\beta>0$, $\beta\ne2$, the [proof](proof.md) gives the following results under the regular droplet assumptions of Section 1. Joint limits allow any $1\ll R\ll\sqrt N$.

| Range | Result for the negative log probability | Scope |
|---|---|---|
| $1<\alpha<2$ | Asymptotic to $\beta R^{3\alpha-2}/(12\pi b(z))$ | General regular trap and bulk center $z$, with microscopic equilibrium density $b$ |
| $\alpha=1$ | Between positive multiples of $R$ | Same scope |
| $1/2<\alpha<1$ | Between positive multiples of $R^{2\alpha-1}$ | Concentric disks in radial traps with globally positive lower bound on $\Delta V$, for $0<\beta<2$ |
| $1/2<\alpha<1$ | At most $C R^{2\alpha-1}$ | General regular traps at all considered temperatures, particle limit first. Also joint for displaced disks under the preceding radial assumptions |

For example the radial results apply to $V(y)=\pi |y|^2/2+\lambda |y|^4$, $\lambda>0$, with exact background mass $\pi R^2+4\lambda R^4/N$ at the origin. Replacing this mass by $\pi R^2$ can change the event on the requested scale.

**What changes when density varies.** Write $Q=R^\alpha$. More generally when $R\ll Q\ll R^2$ the leading cost is

$$
 \frac{\beta\pi Q^3}{3\left(\int_{\partial B(z,R)}\sqrt b\,ds\right)^2}.
$$

This also applies to disks of macroscopic radius staying wholly in the bulk. The potential is constant inside the disk and changes over an exterior width proportional to $1/\sqrt b$ along the circle for the upper estimate. A second profile makes the excess typical for the reverse estimate. The local estimates remain uniform under these perturbations. For smaller charges the proof uses flows preserving the variable background. In the radial case a cancellation between the two coordinate derivatives bounds the finite-volume centering error by $O(\sqrt R\log^{3/2}(2R))$. The proof retains the exact indicator.

**Limits.** A matching general moderate probability upper bound remains open in this work. The proof does not assume bulk universality or an identification of an infinite-volume law. The assumptions on the droplet boundary and effective potential are additional sufficient hypotheses.

## Sources and scope of novelty

* [Serfaty, Lectures on Coulomb and Riesz gases](https://arxiv.org/pdf/2407.21194v1) states the one-sided powers. [Leblé, Section 1.3](https://arxiv.org/pdf/2104.05109v4) discusses the conjecture and hyperuniformity. [Nishry and Yakir](https://arxiv.org/pdf/2403.03603v2) address a hierarchical interaction. [Thoma](https://arxiv.org/pdf/2210.05902v2) gives an overcrowding estimate in another range.
* [Proposal #5786](https://github.com/OpenRSI-Foundation/physics-commons/issues/5786) and [the related thread](https://openrsi.foundation/openrsi-physics/data/records/threads/PCR-6452.json) matter for priority. The proof credits [Bai](https://github.com/wwwbxy123/physics-commons-solutions/tree/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783), [Damböck](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/tree/a898ea2aae0d02cb799fb1d65ba3ddc6cd713d42) and [the revision](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/tree/d9cf41f0844fc5dccf789c0b9e86a794dcefa9e3). The constant-background particle-first results are prior work. See also [the stationary-state argument](https://github.com/kevinH0203/physics-notes/tree/0c49a7ecbc5d2bc212f57e89daa7842d24cef89c/bulk-states) and [the fixed-window universality proposal](https://github.com/kevinH0203/physics-notes/blob/cf842b31658b11b13a31764cea5456cae92cf203/interior-limit/README.md).
* Inputs and methods are identified in Sections 2, 6 and 9 of [proof.md](proof.md), with links to Armstrong–Serfaty on thermal approximation and local laws, the smooth weighted estimate for the Cauchy–Riemann operator, Boursier–Leblé on rotation modes and Lachièze-Rey on variance transfer. The manuscript includes the required rotation and spectral arguments.

## Reproduction

From this directory, using Python 3.10 or later with only the standard library, run

```text
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The checks cover normalization, a variable-density circle, pair derivatives, a finite weighted variance inequality and negative controls. They cannot validate the probabilistic limits. There is no official checking program for this problem. [log.md](log.md) records public-source and calculation details. OpenAI Codex assisted with the mathematical work, writing and checks.
