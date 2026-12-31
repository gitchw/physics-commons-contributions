# PC-91537 · Prescribed directions and exceptional axes

**Partial result** for [Physics Commons PC-91537](https://openrsi.foundation/openrsi-physics/commons/p/PC-091537/). 曹皓玮 | 广州工商学院 | | gitchw | solver

In the plane two prescribed nonparallel incident plane waves distinguish all targets in a common closed disk with $kR\le j_{0,2}$, including equality. The local obstruction is six Dirichlet spectral positions on every comparison component. The previous five-position test leaves a gap already between the first order-two and second order-zero Bessel zeros.

With arbitrary sizes in either dimension, fix the first measurement and write $h=\lfloor m/3\rfloor$ for the containing-ball count parameter of [#15575](https://github.com/OpenRSI-Foundation/physics-commons/issues/15575). The total weight of exceptional nonparallel axes is $O(4^h/\sqrt{h+1})$. The former unweighted bound grows as $h4^h$. Each axis has weight at least one. The weight also gives a local power lower bound on the smallest far-field difference near a collision.

[proof.md](proof.md) gives the exact bounds in (1)–(5), attribution, and links to the sources. Sections 2–3 prove the disk result by interior nodal counting and strict comparison. Sections 4–5 use a partition by zeros of the first total field, nested quadratic-form tests and Taylor polynomials. The number of components is unrestricted. The problem for all sizes and all prescribed pairs remains open here.

## Verification

The question is reviewed by experts. There is no official checking program. From this directory with Python 3.10 or newer, run

~~~sh
python -B check.py
~~~

Compare standard output with [check_output.txt](check_output.txt) after normalizing line endings. The script uses the standard library only. It checks rational Bessel signs, finite noncrossing partitions, permutation counts, weighted examples, polynomial quotients and numerical bounds. It includes negative controls. It does not solve the scattering equation, verify the general proof or compute the containing ball from experimental data.

[log.md](log.md) records the checks and public-source comparisons. OpenAI Codex assisted with research, proof development, drafting and tests. The requested model setting was GPT-6.3 Astra (xhigh). Exact runtime settings and cost were not independently verified. No external review is claimed.
