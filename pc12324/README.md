# PC-12324 · Failure of renormalization for 1 ≤ p < 94/93

**Partial result for expert review.** We construct one unforced distributional Euler flow on the flat two-torus with continuous L² velocity and continuous Lᵖ vorticity simultaneously for every 1 ≤ p < 94/93. The velocity starts at zero and ends at a nonzero shear. A smooth compactly supported function that equals the square near the endpoint vorticities has different spatial integrals at the two ends. This violates the exact bounded-test identity in [PC-12324](https://openrsi.foundation/openrsi-physics/commons/p/PC-012324/).

The proposed bound is **94/93 ≤ p* ≤ 3/2**. The lower bound is the contribution. The argument leaves **94/93 ≤ p < 3/2** unresolved, including 94/93. It assumes no energy inequality, viscosity selection or extra equation for the product of velocity and vorticity. The example gains energy and is outside the dissipative class.

## What changes in the construction

[Bruè, Colombo and Kumar](https://arxiv.org/pdf/2408.07934v1) introduced the moving Lamb–Chaplygin dipole scheme for this problem. Their Proposition 3.1 uses 1 + 1/6500. Remark 5.1 discusses a possible improvement to 1 + 1/2000. Our [proof](proof.md) develops different iteration estimates.

1. A positive spatial convolution gives a relative derivative bound for a majorant of the stress, including its covariance term. The full time variation of the smoothed stress enters the time corrector.
2. A variable-radius dipole completes exactly one circuit per plateau. The cutoff is fixed at the transverse orbit spacing. Matching both source masses retains the factor 2π.
3. Bounding any partial occupation by that of the full circuit saves a factor N/L in the L² estimate of the time corrector. The scales in §2 then allow summable vorticity increments before subsequent mollifications. Section 8 treats those mollifications separately.

The condition for the dominant power in (19) to decay is 2 − 2/p < 1/47. The same scales work for all these p. The proof includes a derivation of the dipole estimates and the passage to the distributional limit.

## Relation to other results

- [Huysmans, Theorems 1.1–1.2](https://arxiv.org/pdf/2612.05928v1) and [Colombo–Sorella, Corollary 1.3](https://arxiv.org/pdf/2612.02149) give the positive endpoint. Section 9 verifies the passage from the stated momentum class to the transport hypotheses, including traces and the possible mean flow. Sharpness for passive scalars does not impose the Euler coupling.
- [Hou, Qin, Song and Zhang](https://arxiv.org/abs/2610.40553) describe exact transport in their plane construction. [Coiculescu, Part II](https://arxiv.org/abs/2611.10211) explicitly addresses renormalized solutions. The [periodic PC-9263 manuscript](https://github.com/bochencs/pc9263-periodic-2d-euler-l4-nonuniqueness/blob/622ccb0302653e3ecd1768f040c5a25efeb93c5b/PROOF.md) also includes the renormalized identity. Having two evolutions does not supply the violation required here.
- The plane vortex-sheet constructions of [Li](https://arxiv.org/abs/2611.39779) and [Demmel–Wiedemann](https://arxiv.org/pdf/2612.48557) address signed data and L¹ or measure control. Those statements do not give the uniform higher-exponent periodic counterexample here.

## Reproduction

Read [proof.md](proof.md) for the argument and [log.md](log.md) for the dated checks. In this directory run

    python -B -I -S check.py

Compare stdout with [check_output.txt](check_output.txt). Only the Python standard library is needed. The recorded run used Python 3.14.6. No network, downloads or random seeds are needed for this command.

The local [diagnostic script](check.py) uses fractions for power counts and floating-point checks for selected dipole fluxes, area integrals, Fourier modes, variable-speed trajectories, ramp contributions and shear tests. REJECT lines are expected negative controls. The script neither constructs the limiting flow numerically nor certifies the PDE proof. The problem is reviewed by experts and has no official checking program.
