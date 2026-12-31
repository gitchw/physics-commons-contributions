# PC-8275 | From Whitham averaging to a uniform Euler error for prepared Stokes trains

**Partial result for [PC-8275](https://openrsi.foundation/openrsi-physics/commons/p/PC-008275/).** For finite-depth pure gravity waves with a flat bed, the proof gives an O(δ) error for the leading Whitham reconstruction on 0 ≤ t ≤ T₀/δ. The error is uniform in time in W^{1,∞} on the line for the surface and in L∞ throughout the fluid for velocity at equal fractional heights. The same velocity bound holds on the common physical domain.

The result uses an analytic neighborhood of a right-moving Stokes wave with dimensionless wavenumber one and sufficiently small **fixed positive** first harmonic. Both mean quantities, amplitude and wavenumber can vary. Slow initial parameters are 2π-periodic, sufficiently close on a fixed complex strip, with spatial averages one for the wavenumber and zero for the mean surface-potential derivative. The cell inverse is proved locally by harmonic separation and a nonzero moment Jacobian. The data include higher-order corrections through order floor(γ/δ) for a sufficiently small fixed γ. The conclusion holds for all sufficiently small real δ and some fixed positive T₀, which may be short.

[Whitham's wave-parameter theory](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/nonlinear-dispersion-of-water-waves/8CAD635117CBF39CA3822ABE25A02712) supplies the context. [Düll §3.3](https://arxiv.org/pdf/1612.06242) identifies the periodic validity question. [Hsiao and Maspero](https://link.springer.com/article/10.1007/s00220-026-05776-1) give a linear Bloch splitting. The proposed advance is the nonlinear Euler comparison for this analytic prepared class. It allows exponential linear growth. No claim is made for general smooth modulations, arbitrary O(δ) perturbations, spectral stability, or all times before a slow singularity.

## Reading the proof

1. [Sections 1–3](proof.md#1-result-and-scope) specify the theorem and construct the projected wave family. The missing scalar equation is recovered by a local momentum law.
2. [Sections 4–5](proof.md#4-a-factorial-estimate-with-one-derivative-per-order) give a convergent weighted coefficient construction, a parity cancellation, optimal truncation and harmonic extension. Equation (8) defines the prepared data.
3. [Sections 6–8](proof.md#6-linear-estimate-with-a-uniform-exponential-rate) bound the linearized evolution on a lifted torus, correct the exponentially small defect by smoothing and restrict to the physical line. The choice of T₀ is made after the residual exponent is fixed.

## Reproduction

From this directory, with standard-library Python 3, run

    python -B -X utf8 check.py

Compare stdout with [check_output.txt](check_output.txt). See the [method log](log.md) for the search and checks. The [test script](check.py) evaluates explicit harmonic potentials on moving graphs, integrates in depth, differences boundary variations, tests degenerate modes and checks several coefficient inequalities. Its negative cases are deliberate. This problem uses expert review. The script does not certify the theorem or simulate Euler evolution through the claimed time.

The proof and tests were developed with OpenAI Codex. The review and publication decision remain with the contributor.
