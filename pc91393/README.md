# PC-91393 · The long-lifetime frog transition

**On every graph in PC-91393, each positive density admits a finite deterministic lifetime with positive survival.** For an infinite connected locally finite vertex-transitive simple undirected graph whose ball volumes have no polynomial upper bound, write $g$ for the expected total number of visits to the starting vertex by discrete non-lazy simple random walk, including time zero. The [proof](proof.md) gives, for each fixed $0<\alpha<1$,

$$
t_c(\lambda)=g/\lambda+O_{G,\alpha}(\lambda^{-\alpha}),\qquad
\lambda_c(t)=g/t+O_{G,\alpha}(t^{-2+\alpha}).
$$

For $t\to\infty$ and $\lambda t\to a<\infty$, the survival probability divided by $1-e^{-\lambda}$ tends to the survival probability of a branching process with Poisson mean $a/g$ started with one individual. This is conditioning on occupation of the root. The model has independent Poisson counts there and everywhere else, no extra particle and rate-one walks stopped at age $t$.

## What the proof adds

- [Physics Commons PC-91393](https://openrsi.foundation/openrsi-physics/commons/p/PC-091393/) and [proposal #13445](https://github.com/OpenRSI-Foundation/physics-commons/issues/13445) ask for the zero limiting density on graphs with superlinear growth. The listed remaining case is amenable graphs with no polynomial volume bound.
- [Angel, de la Riva, Hermon and Shi, Theorems 1.4–1.5](https://arxiv.org/pdf/2512.06640v3) give existence in the nonamenable and superlinear polynomial cases. See the [journal record](https://doi.org/10.1007/s00440-026-01517-6). We invoke their polynomial result to complete the qualitative assertion. Neither quantitative formula above is claimed here for polynomial growth.
- [Mönch and Klippel, Theorem A](https://arxiv.org/pdf/2609.29699v2) treat regularity and the opposite, short-lifetime limit. They announce related work in preparation. There is no priority claim concerning unseen work.
- [Sri Nesan's manuscript](https://github.com/snesan821/frog-model/blob/1335f0b53997d8f3e8d1db9cdfa3745507c61323/paper.pdf) already claims the endpoint and the logarithmic exponent in the remaining case. Its two-mark expansion motivates Sections 4–6. We prove the estimates used here from scratch, with a different recursion and an operator power series. Section 9 checks the relationship to that argument. The leading constant, error bounds and survival limit go beyond its statements.
- The geometric input is [Tessera and Tointon, Corollary 1.5](https://arxiv.org/pdf/1908.06044v3). Delaying the first observation makes each retained location unlikely. Keeping **all distinct locations** thereafter preserves the range growth rate $1/g$. A bound for many fresh seeds with previously seen rows disabled converts the early branching approximation to survival.

Section 3 gives explicit sufficient inequalities using graph-dependent return probabilities. The bounds are asymptotic and the test can be very conservative. No claim is made about survival at a fixed critical parameter.

## Verification

The problem specifies expert review. Read Sections 2–6 of [proof.md](proof.md) for the estimates up to infinite expected cluster size, Section 7 for actual survival and Section 8 for the probability limit. The [work log](log.md) records the checks.

From this directory with Python 3.10 or later, run

```sh
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). The [script](verify.py) uses only the standard library and exact integers and rational numbers. It checks last visits on a four-cycle and the stopped-row identity and finite-set derivative bound on a four-site directed model with two possible active marks. It intentionally tests erroneous variants. These are finite consistency checks, independent of the proof of the infinite-volume statements.

OpenAI Codex (GPT-6 family) assisted with research, mathematical development, writing and verification.
