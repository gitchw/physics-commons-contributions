# PC-91647 · Dimension loss and the zero-intensity limit

**Partial result.** Write X(λ) for the Hausdorff dimension of the original three-dimensional Brownian loop-catcher. For absolute constants c,C > 0 the following bounds hold almost surely at each fixed intensity in the stated range.

| Intensity | Bound |
| --- | --- |
| 0 < λ ≤ 1 | X(λ) ≤ 2 − c λ^15 |
| Sufficiently small λ > 0 | X(λ) ≥ 2 − C log log(1/λ) / log(1/λ) |
| λ = 0 | X(0) = 2 |

Both essential extrema tend to two at zero. The bounds exclude the possibility in [Cai, Section 1.5](https://arxiv.org/abs/2607.18070v2) of dimension two at every intensity below one. They leave determinism in the interior and continuity away from zero open, including the left limit at one.

## Reading the proof

[proof.md](proof.md) starts with the [original problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091647/) and uses its direct-loop recovery law throughout. Sections 2–3 use several independent decorations of one catcher at one intensity to transfer local Brownian packings to the catcher. Sections 4–6 show that a measure of dimension too close to two would force more gaps in Brownian visiting times than its entropy allows. A separate return estimate controls distant visits to the same neighborhood.

[The proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15992), [Cai, Li and Shiraishi](https://arxiv.org/abs/2610.12047v1) and [Cai, Croydon, Li and Shiraishi](https://arxiv.org/abs/2612.24071) give the problem context, normalization and range convergence results. Section 7 identifies the relevant statements. [log.md](log.md) records the source and method checks.

## Reproduction

This is an expert-review problem. Read the proof for the analytic estimates. The optional [finite checks](check.py) use the Python standard library. From this directory run

```sh
python -B -I -S check.py
```

Compare stdout with [check_output.txt](check_output.txt). The tests include finite configurations where recursive decoration, independence of outputs, a single time grid or truncation of the outer return interval gives an incorrect conclusion. They neither simulate Brownian dimension nor verify the continuum theorem.
