# PC-5679 · Nonzero total force at rest and in prescribed coflow

**Partial result for mathematical review** of [the whole-plane problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005679/).

Fix a compactly supported H⁻¹ force. In some oriented coordinates suppose its curl G is odd across y = 0 and pairs nonnegatively with every smooth compactly supported odd test nonnegative for y > 0. For **every b ≥ 0**, the same force admits a stationary solution on ℝ² with finite Dirichlet integral, the original pressure equation, and velocity tending uniformly to (b,0). If G is nonzero, the total force points strictly in the positive x direction. No relative smallness is required. General forcing, opposite flow and oblique flow remain open here.

For example, a fixed horizontal line load (h(x)δ₀(y),0) with nonzero compactly supported nonnegative h in L² is covered at rest, at arbitrarily low positive speeds and at every higher speed. The distributional sign condition includes the axis.

## How the proof works

The [proof](proof.md) uses uniform drag as a temporary approximation. The curl sign makes circular means monotone. A transport test prevents an accumulated loss across many scales, and positivity of the stream function confines any vorticity jump in an escaping limit to the symmetry axis. Differentiation along that axis rules out nonconstant limits. The final equation contains no drag.

The starting point is [Guillod, Korobkov and Ren](https://arxiv.org/pdf/2111.11042). Uniform convergence to some constant uses [Korobkov, Pileckas and Russo, Theorem 1.2](https://arxiv.org/pdf/1802.04656). The scale and streamline methods build on [Denis Titov's PC-727 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13870). Sections 1 and 7 of the proof give fixed links, the distinction from prior results and the limits of the claim.

## Reproduction

This is an expert-review problem. Read Sections 2–6 in order. The most important checks are (9)–(12) on arbitrarily long intervals, the uniform bound used in (17), the filled-cycle test in Section 5.2 and the direction of (19).

From this folder use Python 3.9 or later with the standard library.

    python -B -I -X utf8 verify.py

Compare stdout line by line with [check_output.txt](check_output.txt). The [script](verify.py) uses rational polynomial integration, including comparisons between circle and area integrals and between full momentum and scaled curl. Negative controls include reversed loads, a sign-changing curl with positive resultant, and incorrect drag terms. These finite tests cannot establish existence or validate the compactness arguments. See the [methods log](log.md) for scope and timing. AI-assisted derivation, writing and local checks, pending external review.
