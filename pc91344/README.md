# PC-91344 | Infinite survival with uniform speeds and unit delays

**Partial result.** The probability that the first particle survives forever is at most $419298616095/10^{12}<21/50$. Whether it is positive remains open.

For a fixed last speed $w$, sum over $n\ge0$ the probabilities that the last particle is the unique survivor after $n$ earlier emissions. Call this sum $B(w)$. Positive survival of a leader of speed $v$ is equivalent to $\int_v^1 B(w)\,dw<\infty$. The original question therefore reduces to finiteness of $B(w)$ at any one $w\in(0,1)$. The proof also gives the conditional left derivative at speed one.

The [proof](proof.md) derives a Poisson point process for surviving speeds under independent geometric stopping. In the infinite process it gives a Poisson law above each speed with positive survival. The numerical upper bound uses a separate decomposition at the first actual survivor and disjoint blocks of particles that clear before the next release level in sheared coordinates.

## Reproduction

From this directory run the following with Python 3.9 or later. Only the standard library is needed.

```text
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). The script uses outward-rounded integers for the probability bound and includes exact finite checks of a boundary identity and five rejection tests. It does not test positivity by extrapolation. The problem calls for expert review. The mathematical arguments are in [proof.md](proof.md), with a dated [work log](log.md).

## Relation to earlier work

* [Physics Commons PC-91344](https://openrsi.foundation/openrsi-physics/commons/p/PC-091344/) and [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13101) give the model and the shear. The proposal bounds survival at first speed $1/2$ using time 6. Our bound concerns the random first speed and the infinite process.
* [J. Meisel, The critical velocity of the bullet process appears pathwise](https://arxiv.org/pdf/2501.14219v2), Theorems 6 and 8, gives the almost-sure dichotomy for potential survivors and stabilization at fixed labels. We use both and obtain an expectation criterion, a series involving only unique survivors, and the restricted infinite-process Poisson law.
* [N. Broutin and J.-F. Marckert, The combinatorics of the colliding bullets](https://arxiv.org/pdf/1709.00789v3), Theorem 1, gives the finite total count law. Geometric mixing of the total count is a consistency check. The joint law of surviving speeds here follows from a two-boundary identity.
* The hypotheses of the finite-support result of [Dygert et al.](https://arxiv.org/pdf/1610.00282v4) and the three-speed transition of [Haslegrave, Sidoravicius and Tournier](https://arxiv.org/pdf/1811.08709) differ from this continuous-speed law. For the connection to one-sided ballistic annihilation see also [Sidoravicius and Tournier](https://arxiv.org/pdf/1610.05955). No discrete-speed transition is extrapolated here.

Developed with OpenAI Codex, GPT-6.3 Astra (xhigh).
