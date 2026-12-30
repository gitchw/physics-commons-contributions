# PC-91349 · What fixation would force on late flips

[Physics Commons PC-91349](https://openrsi.foundation/openrsi-physics/commons/p/PC-091349/) asks whether every spin changes sign infinitely often in the unbiased zero-temperature Ising dynamics on the infinite cubic lattice.

**Partial result.** Write $\tau_k$ for the time of the $k$th actual change at the origin, infinite when missing. If the origin has positive probability of fixing, then every finite flip count has positive probability and, for each $k\ge1$,

$$
\limsup_{t\to\infty}t^2\Pr(t<\tau_k<\infty)>0.
$$

This excludes a finite second moment on the part where the change occurs. Prescribe exactly $k-1$ changes up to a fixed positive time, their ordered open time intervals and the sign at that time. Even within this event, stopping at $k-1$ has positive probability and the displayed limsup stays positive. See [the precise statement and proof](proof.md#1-result).

For the first flip this rules out a positive persistence plateau with excess $o(t^{-2})$. Neither the existence nor the absence of a plateau is proved. The statement allows a nonzero or infinite limsup and gives no asymptotic equivalent.

## Argument

If convergence were that fast, a positive-density set of permanently positive spins could be approximated from independent site inputs within radius $L$ with mean error $o(L^{-2})$. The [spatial lemma](proof.md#4-a-bound-on-lower-deviations-along-a-line) shows that such a positively associated set would internally span arbitrarily large cubes with probability bounded away from zero under three-neighbor bootstrap growth. Repeated finite update schedules then conflict with permanently negative spins. A sequence of legal sweeps transfers this obstruction to the prescribed early changes. The same proof yields a [bound for resampling exterior inputs](proof.md#3-from-a-late-change-to-the-spatial-lemma).

The [comparison and references](proof.md#8-scope-and-comparison) distinguish the proposal's first-change bound, the known implication from fixation to persistence, and the conditional tail result here.

## Reproduction

Read [proof.md](proof.md) for the analytic argument. The problem uses expert review. For optional deterministic checks, run from this directory with Python 3 and the standard library.

```sh
python -B verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The script checks small local rate tables, prefix sweeps, face growth and sample integer inequalities. It tests faulty tie rates, an illegal order and the loss of support behind a face. These checks do not establish the probabilistic estimates. [log.md](log.md) gives the work record and limitations.
