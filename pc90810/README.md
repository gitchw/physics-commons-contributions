# PC-90810 · From Ma's cutoff-free Kubo measure to the full kinetic spectrum

**Partial result.** After the volume and ultraviolet limits of [Yue Ma, PCR-13243](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13243/), the thermal Fröhlich mobility satisfies, for every fixed inverse temperature β > 0 and probe ratio λ > 0,

    lim_{α↓0} α σ(αλ) = Bβ(λ) = (β/3) ⟨p,(λ+A)⁻¹p⟩_Maxwell.

A is the nonnegative linear Boltzmann operator for the original singular vertex, with both optical channels and the factor α removed. The rescaled folded spectral law converges to the corresponding mixture of folded Cauchy laws. The error in ησ is o(1) uniformly over all η>0. Even a possible zero-frequency atom has mass o(1) at fixed β. No momentum smoothing, product-state assumption or finite collision cap occurs in the conclusion.

For b=1/(exp(β)−1), exp(−β) Bβ(l b) tends to 1/(l+2) for each l≥0. At l=0 the expansion is 1/2 + 55/(72β) + O(β⁻²). Here Bβ(0) is obtained by sending λ to zero **after** the weak-coupling limit. The [official Task](https://openrsi.foundation/openrsi-physics/commons/p/PC-090810/) takes η to zero **before** weak coupling. The error in ησ cannot be divided by η/α uniformly using this proof. The DC prefactor, the Milestone and Beyond (a)–(c) remain open.

## How to read the argument

[Proof](proof.md) §§1–3 reduce the Gibbs correlation with explicit errors and purify the free thermal field. Sections 4–6 bound the error of an ordered approximation to a single resolvent. An auxiliary damping at large phonon number controls the full tail. Integration over two consecutive recoil energies controls removal of an earlier phonon. Different orders of the modes concentrate on mutually singular energy constraints. Section 7 integrates the resulting probabilities, recovers every jump and extends to all positive probe ratios. Section 8 bounds the infinite energy chain from both sides. Section 9 tests the remaining DC inference with atomless counterexamples.

## Reproduction

With Python 3.10 or later, from this directory, run

    python -B check.py

Compare stdout with [check_output.txt](check_output.txt). The script uses only the standard library and no data files. It checks scalar constants, threshold and complex-energy formulas, the canonical weight, finite occupation-number combinatorics, time versus resolvent normalization, angular quadrature and the energy-chain calculation. It includes deliberate omissions and examples where a narrow probe detects an error hidden at positive probe ratios. It does not verify the analytic limit theorem. The problem has expert review and no official checking program. See the [methods record](log.md).

## Attribution and comparisons

- [Proposal #6360](https://github.com/OpenRSI-Foundation/physics-commons/issues/6360) sets the normalization, order of limits and numerical comparison. [Ma's accepted #13243](https://github.com/OpenRSI-Foundation/physics-commons/issues/13243) proves cutoff convergence and a high-frequency tail. We use its [fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/e31ba6e1eee20d9f204146ae709043695eeebf0e/results/pc-090810-polaron-spectrum/polaron-spectrum.md) §§1–2 for the thermal expansion and bounds, §3 for uniqueness and the inner limits. Our low-frequency result uses no deduction from the high-frequency asymptotic.
- [Erdős, math-ph/0108025](https://arxiv.org/abs/math-ph/0108025) established a phonon kinetic limit. Its smooth fast-decay condition (1.24) excludes the vertex here. See also the condition (3.8) in [arXiv:0802.1229](https://arxiv.org/abs/0802.1229). [De Roeck and Kupiainen, arXiv:1107.4832](https://arxiv.org/abs/1107.4832) work with a lattice particle and dispersive reservoir assumptions. None of these theorems is invoked as an estimate for the present model.
- [Kadanoff, Phys. Rev. 130, 1364](https://journals.aps.org/pr/abstract/10.1103/PhysRev.130.1364) and [Langreth, Phys. Rev. 159, 717](https://journals.aps.org/pr/abstract/10.1103/PhysRev.159.717) discuss low-temperature Boltzmann transport and finite-temperature corrections respectively (abstracts consulted). We make no novelty claim for either a numerical kinetic prefactor or a temperature correction in isolation.
- [Mishchenko et al., Eq. (5)](https://arxiv.org/abs/1812.10336) discuss the 1/2 prediction. [Sels and Brosens, Eq. (IV.4)](https://arxiv.org/abs/1310.3041) and [Los', Eq. (48)](https://arxiv.org/abs/1612.04619) give the competing factor of three. [Devreese's lectures](https://arxiv.org/abs/1611.06122) discuss the limit-order issue near Eq. (1.61). The theorem concerns what can be derived from the specified Kubo model on the kinetic frequency scale. It does not adjudicate between the competing fixed-coupling DC claims.
