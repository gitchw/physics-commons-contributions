# PC-91348 · Mixing on a partially asymmetric exclusion ring

This is a partial result for [Physics Commons PC-91348](https://openrsi.foundation/openrsi-physics/commons/p/PC-091348/). Use continuous-time rates $p,1-p$ with $1/2<p<1$ fixed and $m=\min(k,N-k)$. For every fixed $0<\varepsilon<1$ the [proof](proof.md) gives the worst-start total variation bounds

$$
 c_{p,\varepsilon}\frac{N^2}{\sqrt m}
 \le t_\varepsilon\le
 C_{p,\varepsilon}\frac{N^2}{m^{1/3}} .
$$

For example, if both densities stay positive the lower and upper powers of $N$ are $3/2$ and $5/3$. The upper bound is $o(N^2)$ whenever $m\to\infty$.

| Question | Result and limit |
| --- | --- |
| Worst initial configuration | The conjectured lower bound holds for all sequences. The upper bound leaves a factor $m^{1/6}$. |
| Cutoff | No cutoff if $\liminf m<\infty$. This includes sequences with a bounded subsequence even if they are unbounded. The case $m\to\infty$ remains open here. |
| Equilibrium contraction | The mean-zero $L^2(\pi)$ operator contraction time has order $N^2/\sqrt m$ for every sequence. It gives an upper bound on this scale for starts with uniformly bounded relative entropy. |

## How to read the proof

1. Section 2 matches the drift to rate-adjusted TASEP. A bound on the difference of semigroups in terms of their norm losses transfers contraction.
2. Sections 3–4 follow a shifted particle label through a thin independent region of periodic last-passage percolation. Averaging over the mark leaves a Fourier statistic of the ordinary configuration. Its slow change and stationary small-ball bound imply the TV lower bound.
3. Sections 5–7 control integrated current by ordered heights. Overlapping partitions and a separate estimate for crowded blocks turn this into an entropy bound uniform in the initial state. Truncation and contraction finish the upper bound.
4. Section 8 proves a positive tail on the diffusive scale for each fixed minority count by decomposing the gap generator into cycles.

[Schmid and Sly](https://arxiv.org/pdf/2203.11896v3) prove the full result for total asymmetry. Their upper bound and independent-weight estimates enter here. [Yau's interval inequality](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=96-205) supplies local entropy control. The scope comparison and references are at the end of [proof.md](proof.md). The results here concern fixed partial bias. No uniformity near symmetry is claimed.

## Reproduction

The problem is reviewed by experts. There is no official checking program. The proof is analytical. From this directory run the supplemental integer checks with Python 3.8 or newer and the standard library.

```text
python -B verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The script exhausts binary words on 3 through 8 sites and checks mass, rate reversal, reflection with particle-hole exchange, current normalization, interval boundary terms, marking and gap-cycle counts. Four negative controls must be rejected. These tests concern local identities only. They cannot certify a mixing exponent or cutoff. See [log.md](log.md) for the dated work record.
