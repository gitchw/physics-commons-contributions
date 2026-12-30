# PC-91371 · The order of the range of the planar balanced excited walk

**Partial result for [PC-91371](https://openrsi.foundation/openrsi-physics/commons/p/PC-091371/).** The first departure from each site is horizontal. Every subsequent departure there is vertical. Start at the origin with independent fair signs and no prior departures. Let $R_t$ count sites through time $t$, including the current site. The [proof](proof.md) gives

$$
 R_t\asymp\frac{t}{(\log t)^2}\quad\text{almost surely for all sufficiently large }t,
$$

with deterministic comparison constants. It also gives the same order in expectation. Whether every site is visited infinitely often remains open.

* For $4\le r\le c_0t/\log^2(2+t)$, the negative logarithm of $\Pr(R_t\le r)$ is comparable to $\max(\sqrt{t/r},\,t/r^2)$, uniformly for large $t$.
* After any finite history, the next $t$ steps contain at most $Ct/\log^2(2+t)$ horizontal departures except with conditional probability at most $C\exp(-c t^{1/8})$.

The key estimate controls a spatial eighth moment of a random field generated at distinct, adaptively selected sites. A test on a narrow sector in Fourier space gives the upper bound. Resolvent estimates on shrinking sectors give the lower bound.

## What changes

The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13442) cites [Angel, Holmes and Ramírez](https://researchers.ms.unimelb.edu.au/~mholmes1%40unimelb/BERW_main.pdf). The closer comparison is [Shmalo, Theorem 2 and Open Problem 2](https://zenodo.org/records/25566180). This proof removes the cubed iterated logarithm from the denominator in his lower bound and replaces the upper scale $t/\log\log t$ by $t/\log^2 t$. His occupation identity and energy method are used explicitly. The small-range estimate extends the regime of matching exponential orders beyond the deep tail covered by [Peres and Qin, Eq. (5.6)](https://arxiv.org/pdf/2611.41119). The proof gives the point-by-point comparison and assumptions.

## Review and reproduction

Read [proof.md](proof.md), especially the stopping argument for (6), the uniform sector estimates (8)–(9), the energy lower bound (14) and the summation (23). The theorem is analytic. The official page specifies expert review. For the supplementary finite checks, run from this directory using Python 3.8 or later and the standard library.

~~~text
python -B check.py
~~~

Compare with [check_output.txt](check_output.txt). The checks exhaust eight-step sign strings, test the Fourier equation on a finite grid, check selected exponents and rectangles, and reject three corrupted examples. They do not certify the asymptotic estimates. The [work log](log.md) records the sources and method.

OpenAI Codex assisted with the literature review, mathematical argument, writing and finite checks. No simulation is used as evidence for the theorem.
