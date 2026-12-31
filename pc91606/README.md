# PC-91606 · The spectral gap of the alternating ball–piston path

For the [isolated path in Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-091606/) with total energy $2N$ and alternating Dirichlet shapes $1,1/2$, we prove

$$
\frac{1}{25000 N^2}\le \operatorname{gap}_N\le \frac{15\pi}{N^2}
\qquad(N\ge1).
$$

The [proof](proof.md) applies to the prescribed jump kernel in the time units of [proposal #15771](https://github.com/OpenRSI-Foundation/physics-commons/issues/15771). It covers every square-integrable energy observable. The upper bound shows that the power of $N$ is sharp.

## How the comparison works

At fixed pair energy $s$, the old piston fraction, new piston fraction and leftover fraction form a weighted Dirichlet triple. Summing three squared differences controls the degeneracy and gives a local bound of $(5\pi/24)\sqrt{s}$ times the conditional variance. Splitting each ball into two half-shape coordinates then gives a homogeneous path of length $3N$ at mean energy $2/3$. A conditioning argument controls the complete graph even near a vertex of the simplex. Moving the larger endpoint energy out and a moderately large fraction back transfers this estimate to the path.

The constants here are not optimized. The argument concerns the equilibrium spectral gap and makes no claim about a hydrodynamic limit or mechanical systems with heat baths.

## Reproduction

Read [proof.md](proof.md) for the argument and [log.md](log.md) for the checks and source review. Run the following in this directory with Python 3.8 or later. Only the standard library is needed.

```sh
python -B check.py
```

Compare stdout with [check_output.txt](check_output.txt). The [script](check.py) checks selected identities with rational arithmetic and rejects five deliberately faulty cases. These tests supplement the analytical proof. Physics Commons specifies expert review for this problem.

## Sources and scope

- Bálint, Gilbert, Nándori, Szász and Tóth, [ball–piston collision kernel](https://arxiv.org/pdf/1510.06408), Eq. (30). The problem absorbs the common geometric factor.
- Bálint, Gilbert, Szász and Tóth, [billiards survey](https://arxiv.org/pdf/2009.06284), Conjecture 6. The problem fixes the path, time and energy conventions. See also the [ESI talk abstract by Szász](https://www.esi.ac.at/events/t3231/).
- Peng, Deng and Zou, [rare-collision chain with stochastic baths](https://arxiv.org/pdf/2612.23908), Section 3.2, Lemma 2. Their fixed-length shell argument allows length-dependent constants. Here we give the dependence for the isolated chain.
- Sasada, [nonuniform exchange rates](https://arxiv.org/pdf/1305.4066), Theorem 1, Eq. (2.1) and Section 3. The homogeneous comparison and moving-particle strategy motivate our reduction. We prove both the path comparison and the complete-graph bound here.
- Carlen, Posta and Tóth, [stochastic exchange](https://arxiv.org/pdf/2504.13533), pp. 2–5 and Section 2. Their uniform split has flat simplex law. Page 5 reports a problem in the earlier sublinear-rate argument of Sasada, so we avoid reliance on it.
- Carlen, Carvalho and Loss, [hard-sphere Kac walk](https://arxiv.org/pdf/1304.5124), Eqs. (1.3)–(1.8) and Sections 2–4. Squared velocities give half-shape coordinates. Their gap in (1.8) uses permutation-symmetric tests. The estimate in Section 4 of our proof permits nonsymmetric functions, as required for the path.
