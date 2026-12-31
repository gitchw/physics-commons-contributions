# PC-11494 · Uniform kinetic concentration for cutoff hard potentials

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011494/) · [Proof](proof.md) · [Method log](log.md) · [Finite checks](check_output.txt)

**Partial result.** On the normalized three-dimensional torus take the kernel, normalization and initial bound of PC-11494. In particular 0 < γ ≤ 1, the angular factor is bounded above and below by positive constants, and the initial upper envelope is A ⟨v⟩^(−β) exp(−α|v|^κ) with α > 0, β > 2 and 1 < κ < 2.

For each A there are m and C depending only on A and the fixed parameters. If all nonzero spatial Fourier modes of max-norm at most m of all initial velocity monomials of degree at most m have absolute integral at most 1/m, there is a global mild solution with

    sup_{t≥0} ess sup_{x,v} exp(α|v|^κ) F(t,x,v) ≤ C.

Thus the requested velocity integral **of the spatial essential supremum** is uniformly bounded for every α′ strictly between 0 and α and every fixed k ≥ 1. Every datum P(nx,v) with the same envelope and normalization qualifies for all integers n > m. The profile P can depend on n, have vacuum and be far from equilibrium in both entropy and strong norms. The thresholds are nonconstructive.

For the canonical maximal solution, Section 9 also proves a reduction for unrestricted initial modes. Set b(t) = ess sup_x ∫ ⟨v⟩^γ F(t,x,v) dv. A finite maximal time requires divergence of ∫ b(t) dt. If sup b ≤ B, the solution is global and the displayed estimate holds with a constant depending only on A, B and the fixed parameters. A bound on b from arbitrary initial data remains open. Comparison with other solutions is in the dissipative mild class of He et al. We assert no uniqueness for arbitrary non-dissipative characteristic formulas.

## Relation to prior work

[He et al., v3](https://arxiv.org/html/2610.12093v3) give conditional coercivity from the local moment and relaxation from a mixed bound. [Goel, v2](https://doi.org/10.5281/zenodo.25771235) gives weak-neighborhood stability and thin-period applications for hard spheres with polynomial weights, and Gaussian propagation for Gaussian data in the relaxing class. Here weak stability is extended to the stated kernels with the original stretched-exponential rate. The reduction uses a bounded-output estimate for the gain and a high-speed comparison that works before any positive density floor. [Zhu](https://arxiv.org/html/2612.02164v1) and [Chen, PC-667](https://github.com/bochencs/pc0667-boltzmann-occupancy-continuation/blob/5738500c898991de3d102c3c42ad162ead644826/THEOREM_AND_PROOF.md) give related hard-sphere comparisons. [Alonso, Gamba and Tasković](https://arxiv.org/pdf/1711.06596v2) supply homogeneous propagation. See proof Sections 2–7 and 9 for hypotheses and attribution.

## Reproduction

Run in this directory with standard Python 3, no external packages or network.

```text
python -B check.py
```

Compare stdout with [check_output.txt](check_output.txt). [check.py](check.py) checks numerical integral identities, collision geometry, concentration examples and negative controls. It does not solve the evolution numerically or verify the theorem. The official verification route is expert review.

The research, proof draft and finite checks were produced with OpenAI Codex. The linked references are inputs and comparison works, not independent endorsements.
