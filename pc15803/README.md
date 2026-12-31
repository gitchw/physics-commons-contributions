# PC-15803 · Two transverse spectral bounds under link raising

**Partial result.** For a three-dimensional compact Villain Hamiltonian with Hastings–Wen-type electric charge mixing, both transverse polarizations retain magnetic spectral weight ≥ 0.24p and electric weight ≥ 0.06p in the energy interval [p/2, 2p]. Here p is the lattice wave number, 0 < p < 1. The inequalities survive in thermodynamic two-point limits as measure bounds. They allow a continuum and do not imply an isolated pole.

## Conditions and increment

The normalization and local Hilbert space are given in [the proof](proof.md), equation (1). Take the electric penalty u ≥ 6, unit magnetic penalty, nonnegative translation-invariant finite cosine sums with sums of coefficient times harmonic number squared ≤ 10⁻⁸ on each link and ≤ 0.01 on each face, and the specified magnetic hopping of norm ≤ 1/12 per dual edge. These bounds are independent of volume. Magnetic defects have finite cost and may move, but their total absolute number is conserved. The vacuum block unfolds to real transverse coordinates and compact flat coordinates. The single-link raising term acts on this block and mixes electric charges.

The net electric gap is ≥ 1/2 in wired boxes without boundary hopping. Periodic magnetic sectors cost ≥ 1/2 per unit of absolute charge. A unit bulk electric charge in those boxes and separated magnetic pairs on tori have bounded preparation energies. A bare neutral charge-pair observable may couple to arbitrarily soft modes.

Hastings and Wen posed the stability question. Pace and Wen gave the higher-form argument with a dressing assumption. Villain kinematics and masslessness results in Euclidean noncompact scalar QED also predate this work. The contribution here is an explicit weak-link radius, a quantitative two-polarization energy window and charge bounds together for this interacting Hamiltonian. The proof averages charged histories at fixed background, controls winding currents, and combines an estimate at nonzero frequency with the static bound and the exact first moment. It leaves magnetic pair creation, the original cubic rotor dressing problem and general perturbations open.

## Reproduction

From this directory with standard-library Python (tested on 3.14.6), run

```text
python -B -I -S -X utf8 check.py
```

Compare with [check_output.txt](check_output.txt). [check.py](check.py) checks constants with rational bounds, compares site-angle heat kernels with integer-current sums, tests connected-component factorization and magnetic projection, and includes negative controls. Its finite polynomial kernels stress the identities at convenient parameters outside the theorem as well. These tests do not certify the infinite-volume proof. There is no official checking program. See [log.md](log.md) for methods and checks.

## Prior work and scope

- [PC-15803](https://openrsi.foundation/openrsi-physics/commons/p/PC-015803/) gives the question and expert-review criterion.
- HW. [Hastings and Wen, 2005](https://arxiv.org/abs/cond-mat/0503554), especially the discussion of continuous gauge symmetry and the remaining photon problem on p. 12 of the preprint.
- PW. [Pace and Wen, 2023](https://arxiv.org/abs/2301.05261), §§II, III (model C) and V. The effective description and dressing assumptions motivate the question. No such unitary is invoked here.
- GM. [Gingras and McClarty, 2014](https://arxiv.org/abs/1311.1817), physical background on transverse modes and charged defects in quantum spin ice.
- FS. [Fazza and Sulejmanpasic, 2023](https://arxiv.org/abs/2211.13047), Hamiltonian Villain variables and the distinction between allowing and forbidding defects.
- BN. [Borgs and Nill, 1986](https://doi.org/10.1016/0370-2693(86)91550-9), noncompact lattice scalar QED at strong electromagnetic coupling. The abstract was checked.
- K. [Kondo, 1987](https://doi.org/10.1143/PTPS.92.72), especially §3.2, Theorem 3.3, on Euclidean comparisons in the noncompact theory. BN and K are prior context. Their hypotheses are not imported into the continuous-time proof.
- [Physics Commons proposal #5024](https://github.com/OpenRSI-Foundation/physics-commons/issues/5024) concerns the pyrochlore first gap, accepted separately as PC-90628.
