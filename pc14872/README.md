# PC-14872 | Bulk eigenvector mass for rough real band matrices

**Partial result.** For the real ring ensemble in [Physics Commons PC-14872](https://openrsi.foundation/openrsi-physics/commons/p/PC-014872/), we prove that the two-sided band bounds and stochasticity alone give the pointwise kernel regularity required by [Erdős and Riabov](https://arxiv.org/html/2506.06441v1). Individual variances may vary from site to site with no translation symmetry. The seven deterministic inequalities hold in a fixed bounded bulk domain at arbitrarily small positive heights. The separate bound $1\le\ell\eta$ in their (2.17) requires $\eta\ge\max(N^{-1},W^{-2})$. All uses of the random local laws keep the original fixed power cutoffs in bandwidth and height.

Write $g=W^2/N$. The **random** conclusions below use $g\ge N^\zeta$ for fixed $\zeta>0$. They hold with probability at least $1-N^{-D}$ for any fixed $D>0$ and sufficiently large $N$.

* **Single eigenvectors.** Simultaneously for every bulk rank, every unit vector at the corresponding eigenvalue and every cyclic arc, the absolute mass discrepancy is at most $N^\xi/\sqrt g$ for every fixed $\xi>0$. This applies the cited local law after verifying its variance-profile hypotheses.
* **Consecutive ranks.** Suppose also that $W=o(N)$. Take any $m$ consecutive bulk ranks with $N^\sigma\le m\le g$ for fixed $0<\sigma<\zeta$. For any arc with both length and complement at least $\epsilon N$, the largest absolute discrepancy over unit vectors in their span lies between $c\sqrt{m/g}$ and $N^\xi\sqrt{m/g}$. The average squared off-diagonal overlap for this arc is of order $1/g$. Thus an order-one discrepancy is possible for a superposition of about $g$ adjacent levels. The individual eigenvectors still obey the first bound.
* **Sharp spectral windows.** For $W=o(N)$ and window radii $b/N$ with $N^\sigma\le b\le g$ as above, formula (22) gives a profile-dependent leading term for the sum of squared overlaps, with uniform error after normalization throughout this range. It uses closed spectral projections and allows repeated eigenvalues.

**Remaining question.** For arbitrarily slow $g\to\infty$, the deterministic term in the two-resolvent estimate vanishes at appropriate scales. Controlling the random error there for a fixed bulk rank remains open. In particular we do not prove the logarithmic-margin case.

## Reading and reproduction

Start with [the proof](proof.md), Sections 1–4 for the profile argument, Sections 5–6 for the single-vector result and Sections 7–9 for the window and rank results. The last section of the proof lists the primary references. The probabilistic input is Theorems 3.3–3.4 of Erdős and Riabov. See the [method log](log.md) for scope and source checks.

Run `python -B check.py` in this directory with Python 3.10 or later. The script uses only the standard library. Compare with [check_output.txt](check_output.txt). It checks finite algebra with rational arithmetic, includes intentional invalid inputs and checks rank inclusions by enumeration. The small ring exercises the cell-size inequalities directly. These tests do not verify an asymptotic theorem. Physics Commons lists this problem for expert review and supplies no checker.
