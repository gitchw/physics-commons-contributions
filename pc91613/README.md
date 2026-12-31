# PC-91613 · A dimension-free Schatten 4 ball for absolute undistillability

**Partial result.** For a full-rank bipartite state on local dimensions $m,n\ge3$, suppose that for some $a>0$
$$
                         \sum_i |\lambda_i/a-1|^4 \le 12^{-4}.
$$
Then every global unitary conjugate is undistillable at every copy number, with the same unitary on all copies and Schmidt rank at most two across the grouped parties. These are unnormalized Schatten norms. At most $r\ge1$ eigenvalues above the minimum allow a ratio excess of $1/(12r^{1/4})$. In rectangular systems the largest $\min(m,n)^2$ absolute deviations alone suffice with fourth norm at most $1/17$.

[The proof](proof.md) bounds the Schatten 4/3 norm of every trace-one dual witness for a filtered Werner cone. A one-sided trace estimate controls off-diagonal entries. Interpolation with a Gaussian quadratic estimate gives the endpoint bound. The input for $1/12$ uses [Faisal's Theorem 1 and Table I](https://arxiv.org/abs/2611.34921v2), including its computer-assisted tier, with coefficient $t=1/19$ at input dimension $s\ge\max(20,m+1,n+1)$. A $1/44$ version uses the hand-checkable Theorem 2(b) and Lemma 1 instead.

For example, the spectrum obtained by normalizing $I+P_-/384$ with an embedded antisymmetric projector of rank 523776 is certified for $m=n\ge2^{20}$. One orientation is NPT. Its ratio exceeds even the optimistic ceiling of [Jung, Theorem 3](https://zenodo.org/records/25730577/files/Jung_2026_johnston-lovitz-abs-undistill.pdf) for the scalar test in [Johnston and Lovitz, Appendix A](https://arxiv.org/abs/2612.34897v1).

[Soga's #16151](https://github.com/OpenRSI-Foundation/physics-commons/issues/16151) bounds the trace norm relevant to unrestricted ratios. Section 7 uses the [pinned proof and appendix](https://github.com/gawakkyu0603-bit/physics/tree/9a7e4a3b5bff226eb771dc967901775eeb744213/OpenRSI-Physics/physics-commons-pc91613) to show that exponent 4 is optimal for a uniform Schatten radius in this preparation method. The positive fourth-moment theorem does not rely on that obstruction. The unrestricted ratio question in [PC-91613](https://openrsi.foundation/openrsi-physics/commons/p/PC-091613/) remains open. See [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15866) and [the scope review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16455).

## Reproduction

Run inside this directory. The first check uses only the Python standard library.

~~~sh
python -B -I -S -W error check.py
python -B -I -S -O -W error check.py
~~~

Compare each run with [check_output.txt](check_output.txt). The tests cover the Werner parameters, constants, the NPT example, boundary and negative controls, and a finite complex Gaussian moment quadrature. The two-copy negative control uses a state outside the hypothesis.

The supplementary check uses NumPy (tested with 2.4.2) and sets thread limits before importing it.

~~~sh
python -B -W error stress.py
~~~

Compare with [stress_output.txt](stress_output.txt). This tests complex filters against full swap matrices, matrix inequalities against singular values and full linear solves, and two-copy expectations after regrouping. The tolerances and counts are recorded in the output. These are finite regressions. The all-copy argument is analytic and uses the cited input theorem. The problem is reviewed by experts and has no official checking program.

[Research record](log.md). OpenAI Codex (GPT-6 family) assisted with research, derivation, drafting and tests. No independent expert review is claimed.
