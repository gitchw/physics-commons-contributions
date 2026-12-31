# PC-91622 • How far apart can two TV thresholds be?

**Partial result.** For every fixed-degree vertex-transitive expander sequence in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091622/), let $h=(d-2)\log(d-1)/d$, $r=\max\{2\sqrt{d-1}/d,1-\delta\}$, $v=\sqrt{1-r^2}$, $b=2v\operatorname{artanh}v$, and $\kappa=(h-b)/(h+b)$. For $0<\beta<\alpha<1$ we obtain

$$
\limsup_n\frac{t_n(\beta)}{t_n(\alpha)}
\le\min\left\{\frac hb,\,
\left(\frac{\alpha(1-\beta)}{\beta(1-\alpha)}\right)^\kappa\right\}.
$$

The bound applies to the official half-lazy discrete walk and rate-one continuous simple walk. Write $L=\log N$. Uniformly on any compact subinterval of $(0,1)$ the threshold gap is $O((\alpha-\beta)L+\log L)$, and $|t_n^{\rm lazy}(p)-2t_n^{\rm cont}(p)|=O(\sqrt{L\log L})$ even without assuming cutoff. The threshold-dependent estimate excludes a plateau at any intermediate height of a limiting TV curve on the logarithmic time scale. It leaves room for gradual decrease when $b<h$. **The universal cutoff conjecture remains unresolved here.**

The [proof](proof.md) also gives a criterion using the mean entropy curve. Failure of cutoff forces an interval of uniformly decreasing slope in a subsequential limit of row entropy divided by $\log N$. The proof tracks log transition densities on overlapping intervals of a stationary walk. Moment decay bounds how much information each endpoint extension gains. A longer interval centered between two shorter ones then bounds the probability of a change between them. Disjoint intervals give independent observations by transitivity.

## Verification

The problem uses expert review. Read [the argument](proof.md) for the asymptotic conclusions. For finite checks run the following command in this folder with Python 3.13 and the standard library.

```text
python -B -I -X utf8 check.py
```

Compare with [check_output.txt](check_output.txt). The script checks heat flow identities, exact finite bridge probabilities, interval comparisons and negative controls. These checks cannot certify an asymptotic theorem. See the [method log](log.md).

## Relation to prior work

- [Proposal and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15880), [Altschuler, Conjecture 1.10 and Corollary 1.13](https://arxiv.org/pdf/2609.14945v2), and [Salez, Problem 2.3](https://arxiv.org/pdf/2508.21055) identify the problem and the long-range expansion benchmark. We use the covering-tree comparison and require only the problem's one-sided gap.
- [Gouëzel, Mathéus and Maucourant, Theorem 1.2](https://arxiv.org/pdf/1209.3378) give the spectral function $B$ for asymptotic entropy on groups. Section 3 proves the finite moment estimate needed for random subintervals. [Bordenave and Lacoin, Theorem B](https://arxiv.org/pdf/1812.06769) give a spectral density condition for cutoff. We do not claim a new Ramanujan cutoff result.
- [Salez, Corollary 1.6](https://www.numdam.org/item/10.5802/ahl.199.pdf) concerns varentropy at mixing times. Section 6 uses the curvature of limiting mean entropy. [Chen and Saloff-Coste, Theorem 3.1](https://arxiv.org/pdf/1304.4587) compare the two clocks and give the threshold ratio under cutoff. Here the absence of interior plateaus yields the fixed-threshold comparison directly.
- [OpenAI Codex and Cinna Davis, reachability estimate](https://itsdavis.com/solved-conjectures/results/transitive-expander-cutoff/reach/) use automorphisms and resampling. Section 4 uses a related elementary counting bound to compare two clock laws. The threshold comparison in Section 5 requires no additional group hypothesis.
