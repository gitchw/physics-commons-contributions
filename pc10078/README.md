# PC-10078 · Nonuniqueness for every prescribed autonomous L² force

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010078/) · [Proof](proof.md) · [Public method log](log.md) · [Checks](check_output.txt)

**Proposed full answer for expert review.** On a fixed flat three-torus with ordinary viscosity ν > 0, one can choose a mean-zero solenoidal L² velocity *before* specifying the time-independent force. The same velocity admits a continuum of Leray–Hopf evolutions for every mean-zero solenoidal g ∈ L². Such velocities are dense. The family is defined on a common short interval for each bounded force ball and satisfies energy equality between any two times on that interval. For a fixed force the pairwise L² separation is asymptotic to

    ν |α−β| (νt)^(1/4+μ),       0.105 < μ < 0.12,    α,β ∈ [−1,1].

The result concerns singular initial velocities. It makes no assertion of nonuniqueness from a smooth start. A global Leray–Hopf continuation argument is included. The quantitative and analytic conclusions concern the short interval only.

## What is added

Zero force already fits the question. [Denis Titov, PC-714 #640](https://github.com/OpenRSI-Foundation/physics-commons/issues/640) proposed periodic unforced branching with smooth backgrounds. See the [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/d2d585b9a8726e45b908bf4316f7a6f97346462d/pc-714-periodic-stresses/periodic.md) and [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2780). The related [#641 localization](https://github.com/DTitovAI/physics-commons-research/blob/2e584e61caef09fd1c1ed1bf39eb9ee2fa8fd900/pc-714-isotropic-bands/localization.md) concerns multiple unforced sites.

Dave Goel’s [2612.05263v2, Theorem 1.1, §§3, 5 and 6](https://hexagonmath.org/pdf/2612.05263v2) gives almost-every-center insertion for arbitrary L² backgrounds in unforced ℝ³, a time-one spectral split, shooting in faster directions and local separation by a leading mode. His [2612.06941v1, equation (1), Theorem 1.1 and §1.2](https://hexagonmath.org/pdf/2612.06941v1) includes the mean-zero torus and deterministic solutions at zero noise. It has no additional deterministic force. Both the earlier periodic work and this zero-noise result already address the existential question at g = 0.

The increment here is a single datum for **every prescribed autonomous L² force**, with joint real analyticity in force and branch amplitude on the interior of each bounded parameter set for a common short time. The leading difference estimate is on the entire torus with an error proportional to the amplitude gap, uniformly over the force ball. The background condition is narrower than arbitrary L². It includes L³ backgrounds at almost every center. We do not claim a first rough insertion, unforced counterexample, spectral split or separation mechanism.

The proof combines stress localization with a weighted estimate on the common forced flow and a linear inverse acting on L² stresses. It keeps the initial velocity fixed as the force varies. This differs from continuity of a selection in the initial velocity.

## Dependencies and comparison

- [Hou, Wang and Yang, v3](https://arxiv.org/pdf/2509.25116v3), Theorem 2 and (1.12), supply the whole-space profile setting. Remark 3 discusses periodic localization.
- [George et al., v1](https://arxiv.org/pdf/2612.04720v1), Theorem 4.3 and the discussion at the end of §5, give the precise original profile and eigenpair used here. This external computer-assisted input is taken as a theorem. Its numerical certificates and formal proof were not rerun. The present transfer has no formal certification.
- [Cheskidov and Foias, §3](https://homepages.math.uic.edu/~acheskid/papers/Navier-Stokes-attractors.pdf) gives the periodic energy convention. [Albritton, Bruè and Colombo, Theorem 1.1](https://arxiv.org/pdf/2209.03530) treats a common time-dependent force. Recent whole-space alternatives include [Hou et al.](https://arxiv.org/pdf/2611.06117), [Cadiot et al.](https://arxiv.org/pdf/2611.27984) and [Buckmaster, Coiculescu and Li](https://hexagonmath.org/pdf/2611.00143v1). The latter also studies a separation power in the whole space. None is used to infer the periodic, arbitrary-force assertion.

## Reader checks

Check (4) for the zero-trace mode, (7)–(8) for the choice of spectral circle, (9) for the weighted force estimate, (12)–(15) for contraction, and (17)–(19) for pressure, energy and separation. There is no official checking program for this problem.

From this directory, with Python 3.9 or later and no third-party packages, run

    python -B -S verify.py

Compare standard output with [check_output.txt](check_output.txt) after normalizing line endings. [verify.py](verify.py) checks rational exponents, ordered tensor coefficients, the cell signs, a scalar recurrence, Fourier projection and shear-flow scaling. It also rejects deliberately wrong variants. These are algebraic checks only. They do not verify the profile, locate the spectrum, establish the estimates or certify the PDE proof.
