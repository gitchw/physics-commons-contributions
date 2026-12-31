# PC-90746 — Uniform velocity stability in a full periodic pipe

For every fixed axial period L, the [proof](proof.md) derives alternative **(S)** of [PC-90746](https://openrsi.foundation/openrsi-physics/commons/p/PC-090746/) from the nonlinear estimates in [Chen, Masmoudi, Wei and Zhang, arXiv:2612.46348v1](https://arxiv.org/pdf/2612.46348v1). With small ν and ‖u₀‖_{H²} ≤ r₀ν the unique global perturbation obeys

```text
‖u(t)‖∞ ≤ C (‖u₀‖_{H²}/ν) exp(−dνt).
```

The pipe has no slip, a fixed pressure gradient and periodic perturbation pressure. There is no restriction on the axial Fourier support or the angular dependence.

## What is added

[Ma, PCR-12512](https://openrsi.foundation/openrsi-physics/commons/r/PCR-12512/) obtained sup-norm stability for a preserved short subperiod. The recent preprint by Chen and coauthors already supplies global existence, the full-period L² threshold and essential estimates in moving coordinates. Section 2 specifies exactly which of those estimates are used. The preprint's full proof has not been independently verified here.

The new estimates compare the mean of a three-dimensional solution to the solution from its initial mean alone. The error is quadratic in the size of the initial fluctuation. At H² radius rν this controls the gain from spending part of that radius on axially varying modes. The worst velocity excursion exceeds the corresponding mean-only supremum by at most C r exp(−c/√ν). The mean-only supremum in turn exceeds the limiting nonlinear disk gain by an amount bounded above and below by positive constants times rν². See Theorem 2 for the resulting radius at a prescribed velocity cap.

The separate non-decay milestone remains open.

## Reproduction

Review [the argument](proof.md) and its linked references. For the exact arithmetic, polynomial checks and negative controls run the following from this folder with Python 3 and the standard library.

```sh
python -B -I verify.py
```

Compare standard output line by line with [check_output.txt](check_output.txt). The problem has no official checking program. This script checks selected identities and does not certify the analytic input or the PDE argument.

[Research and verification log](log.md) · [Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5778) · [Earlier solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/12512)

AI assistance was used for literature review, mathematical derivation, writing and verification.
