# Three-component Lebwohl–Lasher directors in dimensions d ≥ 30

**Partial result for [PC-90750](https://openrsi.foundation/openrsi-physics/commons/p/PC-090750/), Beyond (b).** For the standard nearest-neighbour interaction P₂ on the hypercubic lattice, in every spatial dimension d ≥ 30 there is a positive finite inverse temperature βₜ where the jump of the infinite-volume pressure derivative is at least 3d · 0.003. The maximal orientational eigenvalue is at most 0.128 below βₜ and at least 0.150 above it. The three-dimensional question and dimensions 4–29 remain open in this work.

[Proof](proof.md) · [Arithmetic certificate](check.py) · [Recorded output](check_output.txt) · [Research record](log.md)

## Relation to earlier work

[Biskup and Chayes, Theorem 2.6](https://arxiv.org/pdf/math/0207242) prove jumps for sufficiently high dimension. [Feng-Yuan Kuang, PCR-9099](https://openrsi.foundation/openrsi-physics/commons/r/PCR-9099/) proved an explicit pressure jump above 3d · 0.0007 for d ≥ 192. The [fixed study](https://github.com/fykuang02/open-problem/tree/386087aaff67bfdc9f9c00e258f3c895348abee5/problems/PC-90750) supplies the conditional trial family and two tilts used here.

The new range is d = 30 through 191. A directed entropy bound uses the information between a spin and the mean of its d preceding neighbours. Exponential Gaussian domination turns this into a family of joint energy and order constraints. A graph field comparison selects the maximal eigenvalue, while a polynomial moment estimate sharpens both trial pressures. These steps also give explicit simultaneous jumps in the overlapping dimensions. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5783) distinguishes the energy question from the stronger order statement.

## Reproduction

Run from this directory with a standard Python installation, tested with Python 3.13.9.

    python -B -I -X utf8 check.py

No dependencies, input files, network access or worker processes are required. Compare standard output with [check_output.txt](check_output.txt) after normalizing line endings. All decisions use integers and rationals. The certificate covers the interval of reciprocal dimensions and checks scalar, two-neighbour and covariance identities. It includes failures of the comparison in d = 3 and of an extrapolation in d = 29. These failures have no implication for continuity of the physical pressure derivative.

The platform uses expert review. This program checks the arithmetic of the written argument. It does not formally verify the proof.
