# PC-91386 · Mean-field frozen percolation at the crossover rate

**The answer is yes.** Let $A_n(t)$ be the surviving population from the empty graph under permanent component deletion by independent strikes of rate $\lambda_n$ per living vertex. Let $W_n(t)=tA_n(t)/n$. Assume $n^{1/3}\lambda_n$ stays in a fixed compact subinterval of $(0,\infty)$.

The [proof](proof.md) gives the following estimates for $Z=n^{1/3}(W_n(t)-1)$, uniformly at deterministic times $t$ in any fixed compact subinterval of $(1,\infty)$ and for all sufficiently large $n$.

$$
\Pr(|Z|>b)\le C e^{-c b},
\qquad
\sup_{z\in\mathbb R}\Pr(|Z-z|\le r)
\le C(r+n^{-2/3}),\qquad b,r\ge0.
$$

Taking $b$ large and $r$ small proves the statement of [Physics Commons PC-91386](https://openrsi.foundation/openrsi-physics/commons/p/PC-091386/). In fact, for any fixed $R>0$, every integer $m$ with $|m-n/t|\le R n^{2/3}$ has probability between two positive multiples of $n^{-2/3}$.

## Proof guide

1. Sections 2–4 work directly with the population jump rates in [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13623) and [Ráth, Szőke and Yeo](https://arxiv.org/pdf/2610.37320v1). Exploration bounds control losses that cross the center. Exponential drift controls the tails from the empty start.
2. Sections 5–6 compare the rates to those at the critical population rounded down. The exact ratio (16) controls the error after summing over all jump sizes. Fourier inversion and the forward equation give a bound on individual population probabilities. The first norm improvement alone suffices for the original question.
3. Section 7 proves the additional matching lower bound by reserving a single large loss. Section 8 compares the result with earlier theorems and announcements and lists the sources.

The theorem concerns marginal probabilities. Neither a stationary limit nor a pathwise bound simultaneous over a time interval is claimed.

## Reproduction

The argument is analytic. Read the numbered estimates in [proof.md](proof.md) in order. The problem is reviewed by experts and has no official checker.

For an optional independent check of finite identities, run the following from the repository root with Python 3.10 or newer. Only the standard library is needed.

```text
python -B pc91386/verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The script enumerates all labeled graphs through five vertices with exact rational weights at two edge probabilities. It checks the tree contribution, the adjacent rate identity, conservation of probability and cancellation of reference transitions outside the population range. It also tests five deliberately incorrect formulas. The proposal already describes small-graph checks of the jump law. The checks here focus on identities used in the comparison argument. They do not verify any limit or replace the proof.

See [log.md](log.md) for the work record and tooling.
