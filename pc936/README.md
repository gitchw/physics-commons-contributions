# PC-936 · Two local densities in stationary coexistence

**Partial result for the infinite lattice.** Fix d ≥ 3, parameters satisfying (A1)–(A3) of [Physics Commons PC-936](https://openrsi.foundation/openrsi-physics/commons/p/PC-000936/) and any sufficiently large **fixed finite** L. Put h = exp(−ε⁻³). Use the original absorbing dynamics and any translation-invariant stationary law with zero mass on the two consensus configurations. Such laws exist by Cox–Durrett–Perkins for each sufficiently small ε, with the threshold allowed to depend on L.

In diffusion coordinates hℤᵈ, as ε tends to zero, every subsequential empirical profile is a random constant Z taking values in {a(L), 1−a(L)}. The finite-range root uses the actual coalescing voter genealogy and tends to u* as L increases. Given Z, each fixed microscopic stencil has the voter equilibrium law at Z in the limit. The result excludes a spatially homogeneous half-density limit and stationary limits with nonconstant diffusion-scale profiles. It allows a **mixture** of the two constants. For a symmetric stationary law both weights are exactly one half in the limit.

There is also a test at positive ε. If ρ is the stationary density, the stationary autocovariance of the spin at one site at times 0 and 1 in the problem's clock is

    (ρ − a(L)) (1 − a(L) − ρ) + o(1)

uniformly over those laws as ε decreases. Section 9 of the [proof](proof.md) gives a space-time version with the microscopic meeting correction. Existence of laws making this autocovariance tend to zero would imply selection of the two individual roots by reflection. **We have not proved that existence or the two-law conjecture.** No conclusion is uniform in diverging L.

## What the proof adds

The existing coexistence construction controls an interval of densities. We use stationarity of a smoothed energy to show that empirical densities change little over times up to ε² exp(ε⁻³/40) in the final clock. One nonlinear mark in the graphical ancestry already gives enough linear response to rule out unstable profiles. A bounded second-moment change of measure supplies the initial fluctuation. Translation invariance and positivity of the linearized heat kernel then force a stable profile to be constant.

## Reproduction and limits

From this directory, with Python 3.10 or later and no third-party packages, run

    python -B check.py

Compare stdout with [check_output.txt](check_output.txt). These are finite checks of identities and failure cases, including all 52 five-label partitions, direct versus shifted sums for a pivotal endpoint, generator remainders, and a forward/backward covariance test. Small cycles are diagnostic examples only. They are not evidence of an infinite-volume phase transition. The problem is judged by expert review. See [proof.md](proof.md) for the argument and [log.md](log.md) for the public-source and verification record.

## Context

* [Huang and Durrett, Conjecture 1.8](https://arxiv.org/pdf/2006.03090) and [Durrett, Dec 18, 2026 manuscript, Conjecture 7.7.6](https://sites.math.duke.edu/~rtd/PASTA/PASTA1218.pdf) give the question. The positive-rate modification in §7.8 is a separate model.
* [Cox, Durrett and Perkins, arXiv version](https://arxiv.org/pdf/1103.1676), especially Proposition 1.4, Theorem 1.15 and its one-sided construction on p. 87, provide the coexistence input. See also the [published version](https://www.numdam.org/item/AST_2013__349__R1_0.pdf), Theorem 1.4 and pp. 91–95. Section 2 of our proof details the sampling convention and seed construction.
* [Hughes and Lin, §7.2](https://arxiv.org/pdf/2408.02817) study generalized front propagation. We use no curvature-flow limit. [Farfan, Landim and Tsunoda](https://arxiv.org/abs/1606.07227) address stable stationary profiles for a periodic one-dimensional exclusion and spin-flip process.
* [Physics Commons review 1522](https://github.com/OpenRSI-Foundation/physics-commons/issues/1522) describes finite-time influence and persistence estimates for a [positive-rate problem](https://github.com/MColbrook/AIM/blob/29860350ae22fb3bd104cc0ba0c1051a9219b537/problems/186-positive-rate-nonlinear-voter.md). Its discussion informed the finite-lag comparisons. We give the estimates needed here directly and do not rely on the removed submission.

The research, proof draft and diagnostic code were prepared with OpenAI Codex. No independent expert or formal verification is claimed.
