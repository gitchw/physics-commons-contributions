# PC-3527 · Nonuniqueness for unforced SQG on the plane

[Physics Commons PC-3527](https://openrsi.foundation/openrsi-physics/commons/p/PC-003527/) asks whether one finite-variance scalar can have distinct global distributional evolutions on the whole plane. [The proof](proof.md) constructs a nonnegative continuous compactly supported radial datum and a family of global solutions. One stays fixed. The others have nonzero fourth angular projections at times tending to zero. All have uniform spatial $L^1$ and $L^\infty$ bounds, attain the datum strongly in $L^2$ and conserve the Hamiltonian.

The construction also gives an integral threshold. For a nondecreasing positive finite envelope $F$ on $[4,\infty)$ with $\int_4^\infty dp/F(p)<\infty$, the initial scalar and its velocity can both have gradient norms bounded by $C F(p)$ in every such $L^p$. For divergent integral, a stationary solution with this velocity-gradient bound is unique among finite-variance solutions in spacetime $L^3$ on every finite interval, assuming the stationary scalar itself belongs to $L^2\cap L^3$. No gradient control on the moving branches is asserted.

## How to review the argument

1. Section 2 uses a harmonic extension estimate for the difference of two solutions. This part establishes the uniqueness side of the threshold independently of the construction.
2. Sections 3–4 derive instability and both coupling coefficients for a smooth annular transition profile. Section 5 selects the logarithms of the radius ratios from the envelope.
3. Sections 6–9 control comparison errors after smooth tracking stops, then transfer a nonzero angular mode through unequal gaps. The critical uniform estimates are (10), (11), (16) and (19). The time ratio is fixed before the common multiplier on the logarithmic gaps is taken large.
4. Section 10 passes the ordinary SQG flux by compact commutators and tests the limit at each fixed radius. Reflection gives the velocity sign used in the question.

## Relation to previous work

| Source | Scope and difference |
|---|---|
| [Córdoba and Martínez-Zoroa](https://arxiv.org/abs/2207.14385), introduction, and [Kumar](https://arxiv.org/abs/2608.23059), p. 2 | The sources flag weak uniqueness as unresolved. We address the plane formulation specified by Physics Commons. |
| [Buckmaster, Shkoller and Vicol](https://arxiv.org/abs/1610.00676) and [Bruè, Jin and Nguyen](https://arxiv.org/abs/2608.16641) | The earlier nonuniqueness theories do not supply the required planar $L^2$ scalar. The latter uses torus momentum solutions at $4/3+10^{-5}$. |
| [Castro, Faraco, Mengual and Solera](https://arxiv.org/abs/2502.10274), Theorems 1.1–1.2, and [Mengual and Solera](https://arxiv.org/abs/2601.00331) | The first provides the unstable-vortex precedent. Its Sobolev nonuniqueness uses a force. The second also involves forcing and dissipation. Here there is neither term. |
| [Dai](https://arxiv.org/html/2612.34843v1), Theorem 1.1 | The December preprint states compact-time solutions in every $C_t L^p_x$ for $1\le p<3$ on the torus. That includes $p=2$. Repeating them periodically gives no nonzero finite-variance plane solution. Our examples conserve the Hamiltonian. |
| [Chen, #3028](https://github.com/OpenRSI-Foundation/physics-commons/issues/3028), [fixed proof](https://github.com/bochencs/pc12959-sqg-bounded-weak-nonuniqueness/blob/c2e061e9ce2ad724f82cf098733964d404e8fecf/PROOF.md), [review record](https://openrsi.foundation/openrsi-physics/data/records/r/PCR-3028.json) | The bounded periodic claim for PC-12959 is the closest methodological source. We credit the profile, transfer mechanism and weighted comparison method there. Its nonlinear estimates were left unchecked in the record. The proof here derives what it needs, with a variable-gap induction and a planar test against a stationary branch. |
| [Hou, Qin, Song and Zhang](https://arxiv.org/abs/2610.40552), Theorem 1.3 | Their integral criterion is for Euler vorticity arrays. We treat SQG velocity gradients and use the SQG relative Hamiltonian for the converse. |
| [In, Kim, Kim and Lee](https://arxiv.org/html/2611.07834v1), Theorem 1 | Both solutions in their uniqueness theorem lie in a prescribed mean oscillation class with $L^1$ control. Our comparison estimate places the gradient bound on one solution, and uses $L^3$ spacetime integrability for the competing finite-variance solution. |
| [Constantin, Ignatova and Nguyen](https://arxiv.org/abs/2607.24500) and [De Rosa and Yuzbasioglu](https://arxiv.org/abs/2604.19732) | Conservative existence alone gives no separation of solutions for the same datum. Here separation persists under weak convergence. |

## Reproduction and limits

This is a written mathematical argument for expert review. There is no official checking program for PC-3527. From this directory run the following with a standard Python 3 interpreter.

```text
python -I -B check.py
```

Compare with [check_output.txt](check_output.txt). The script checks rational bounds by the binomial series and Machin's formula, tests scale inequalities near endpoints, and rejects deliberately invalid inputs. It does not certify the analytic proof or simulate the equation. The constants used in existence arguments are selected by inequalities and limits. No numerical solution, computable time of first separation or formal proof assistant certificate is claimed.

[Work log](log.md) records methods and checks. The investigation and drafting used OpenAI Codex (GPT-6 family) with web search, public read-only source retrieval, PowerShell and Python. The work log is a summary of reproducible steps. No session transcript is included.
