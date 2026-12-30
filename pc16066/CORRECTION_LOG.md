# Correction log and reproducibility for PC-16066

Read [CORRECTION.md](CORRECTION.md) in place of the theorem and proof in the original README and submission. The published [issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/14394) is for a partial result. The conditional scope notice correctly identifies the gap in the original proof. This replacement develops a direct estimate under the precise small-state hypothesis. No grade or external verification is claimed here.

## Dated checks (UTC, 2026-12-30)

- 02:19:02. Reopened the original version at 708a09321c278c21f32a4a8802bf06c84713209c. The theorem's first alternative asserted exact flatness. The argument would at most give decay to a laminar state.
- 02:20:34. Checked the scope of the original dispersion test. A sampled scalar dispersion identity cannot detect a gap in half-line tracking.
- 02:22:09. Checked the all-line premise and the hypotheses for Hamiltonian reduction against the sources now listed in Section 10. A bounded forced unstable coordinate need not vanish.
- 02:23:56. Fixed the flux and actual Bernoulli value in the strip. Checked the spectral equation at zero separately and computed the sign of the mass form on the oscillatory eigenfunction.
- 02:24:52. Checked the complementary Fourier inverse including the mean. The trace estimate in Section 5 retains the finite endpoint and precedes the small-nonlinearity absorption.
- 02:26:05. Checked successive matches in a common phase coordinate, recovery of the transverse norm, the physical horizontal offset and the sign of the surface term in the force.
- 02:28:12. Compared the original six file objects with the published object list. Ran the ten exact local algebra checks and their mutations below. Checked the simple-zero assumption in Chen, Walsh and Wheeler.
- 02:44:56. Checked Iooss and Kirchgässner, Theorems 2.2 and 5.1, including the near-critical finite-depth torus result. The present smallness threshold depends on the fixed supercritical parameters.
- 02:46:12. Checked the integrated identities by horizontal regularization. The original nonlinear forcing is convolved, so this test does not require a nonlinear equation to commute with smoothing.

## Reproduce

From the materials directory, with Python 3.13.9 and SymPy 1.14.0 as used here, run

```text
python -B audit_identities.py
```

Compare stdout with [audit_output.txt](audit_output.txt). This optional check uses exact expressions. The proof itself requires no computation. The old validator and its output apply only to the old scalar checks. There is no official checking program for PC-16066.

## What could falsify the proof

1. In (1)–(7), reversing the normal or discarding the constant Fourier coefficient changes the boundary operator. The script tests the boundary law, its constant mode, the root-slope identity and the cancellation of the normal derivative in (6).
2. In (11)–(14), missing the finite cut term would incorrectly give exact matching at finite distance. The script uses a harmonic polynomial with a nonzero cut term and a polynomial weight vanishing at the other end. It tests the integration identity only. By hand, check that (8) controls the top component, then choose the exponential weight rate before the smallness radius. Losing either strict sign would stop absorption.
3. In Section 6, an error that is merely small at each cut can accumulate. The test is to transport each parameter to the same origin using (10) and to sum the resulting bounds including the linear factor in the cut number. In Section 7, the bulk derivative does not by itself bound its trace. Check the second application of the conjugacy identity before differentiating (2) a second time at the top.
4. For (16)–(18), the script tests a tilted cut, the quadratic force, both parts of the Legendre energy and the physical frequency. Each check also rejects a deliberate change. The force must be constant across the core by physical momentum balance. Its strict local dependence on squared radius is the step that identifies the two end orbits.

These tests do not decide the large-tail question or construct a solitary pulse. The correction was prepared with OpenAI Codex, web and paper retrieval, PowerShell, Python with SymPy and Git. The model designation recorded for the original submission was OpenAI GPT-6.3 Astra (xhigh).
