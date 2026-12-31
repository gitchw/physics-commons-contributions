# PC-4072 · The homogeneous limit and the summed Efimov determinant

**Partial result.** At any fixed order with positive masses and
noncollapsing subclusters, [the proof](proof.md) establishes the
Dirichlet thermodynamic limit of the fugacity coefficient and its
equality to the opening-trap limit times (M/m̄)^(3/2). It uses the
scale-invariant contact form of §2, with a regular many-body branch
and the resonant two-body s wave. It gives a normalized meromorphic
relative angular determinant and the real-spectrum to imaginary-axis
identity for it. The signed references are specified by graded ideal
assembly of proper packets.

For the actual fourth-order operators, [Yixiong Chen's trapped
theorem #6366](https://github.com/OpenRSI-Foundation/physics-commons/issues/6366)
is the input at **positive** frequencies. The new identification in
§9 proves that the summed cutoff density agrees almost everywhere with
the logarithmic derivative above. Its first moment is absolutely
convergent after the channel sum. This yields Castin (33) on these
intervals, with α = m↑/m↓.

| Sector | Range | Exchange inside the mass prefactor |
| --- | --- | --- |
| 3+1 | 0 < α ≤ 9/2 | 0 |
| 1+3 | 0 < 1/α ≤ 9/2 | 0 |
| 2+2 | 5/68 < α < 68/5 | 1/32 |

No extra cut or discrete term survives in this sum. The proof neither
continues individual uncut channels nor widens Chen's mass intervals.
For higher orders the connection to an independent STM determinant
remains open. Section 10 gives a sufficient uniqueness test and shows
why the real roots alone do not fix the integral. All results concern
individual coefficients, without a uniform-in-order claim.

## Reproduction

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004072/)
uses expert review. Read [proof.md](proof.md) for the argument, its
hypotheses and point-of-use citations. Run the following in this
directory with Python 3.10 or later. No third-party packages are used.

```text
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The computations
are floating-point consistency tests except for the rational occupation
test. They do not certify the proof or recompute the finite-mass
interacting spectra. The [log](log.md) gives the public research and
verification record. The earlier Lean proof is used as a cited result
and was not rebuilt here.

## How to audit the checks

* The free center Gaussian is integrated in physical coordinates.
  The resonant pair is checked from the image term for the Neumann
  minus Dirichlet half-line kernels and against the oscillator ladders.
  The trace with the two-packet swap uses the shell degeneracies
  (n+1)(n+2)/2. A separate finite Fock-space enumeration compares a
  direct log expansion with graded cycles, including an odd trimer.
* Synthetic signed levels |2j+a| minus |2j+b| for integer j admit an
  independent determinant ratio (cosh πS − cos πa)/(cosh πS − cos πb).
  For example, the logarithmic derivative of the numerator is the
  periodic sum in a of 2S/[(2j+a)²+S²]. For S > 0 its Fourier
  coefficients on a period of two are π exp(−π|k|S), by the elementary
  Cauchy density transform. Summing the geometric series gives
  π sinh(πS)/(cosh(πS)−cos(πa)). The check compares the direct real
  exponential sums, squared-level heat quadrature and this analytic
  density, including zero, coincident and reversed shifts. Deliberate
  changes test deletion of a threshold state, an entire multiplier,
  a discrete factor and a square-root cut.
* The static impurity is a **known boundary check** outside the
  positive-mass-ratio theorem. At α = 0 in Endo–Castin (14)–(17) the
  azimuthal average projects onto m_x = 0. The two reflected angular
  vectors have components exp(−iηmθ/2) ⟨ℓ,ηm|ℓ,0_x⟩, η = ±1.
  Only parity (−1)^ℓ occurs. The squared angular norms with du are
  two, and their overlap is (−1)^ℓ times the integral of P_ℓ(u)
  from −1 to 1 by the zero-projection rotation matrix element.
  For ℓ > 0 these vectors are orthogonal, so independent multiplication
  by the phases (1+exp(2ηx))^(iS/2) removes S by unitary conjugation.
  Only ℓ = 0 remains. The script evaluates all four reflected radial
  terms with the factor 2/π from u and the azimuth, differentiates
  a midpoint matrix Cholesky factorization, and integrates in S by
  Simpson quadrature. It compares with the coefficient of z³ in the
  quotient of the two single-particle Fermi products from (23)–(27)
  and the established 1/16 limit. It also changes the reflection
  signs deliberately. The grids and tolerances are convergence checks,
  with no rigorous quadrature error claim.

## Main sources

- [Castin, equations (20), (21), (31)–(33) and footnote 22](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.244.pdf)
- [Endo and Castin, equations (2)–(5), (14)–(17), (23)–(27), (34)–(36)](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.108.pdf)
- [Yue Ma's fourth-order proposal and cutoff discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/5275)
- [Yixiong Chen's fixed proof and definitions](https://github.com/Schuture/physics-commons-solutions/tree/2d6d318084463b13ce49a2b95f8db9cc31c66cdf/PC-90799-virial4)
- [Coulhon and Sikora, Theorem 3.4](https://arxiv.org/pdf/math/0609429)
- [Moser and Seiringer, Proposition 3.1 on localization for an impurity](https://arxiv.org/pdf/1807.00739)
