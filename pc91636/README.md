# PC-91636 · Local stability of the circular clamped plate

**Partial result.** For a homogeneous planar plate clamped on the entire boundary, let R = Γ₂/Γ₁ with multiplicity and let R★ be its value on the disk. The frequency ratio is √R. The [proof](proof.md) treats bounded open convex domains, including nonsmooth ones.

* **Near the disk.** The disk is a strict local maximizer modulo similarities in the Hausdorff topology. Center at the area centroid, normalize the radial mean to one, and let L² be the angular mean square of the radial deviation. The sharp lower limit of (1 − R/R★)/L² is 4G, between 6.3471321 and 6.3471323. For the relative frequency deficit it is 2G. The proof controls both eigenvalues coming from the disk doublet. It also proves a strict local bound on (Γ₂+Γ₃)/(2Γ₁), with its own sharp coefficient.
* **Other convex shapes.** Every noncircular ellipse satisfies R < R★. Every rectangle has R < 4.32. If a diameter is at least nine times the longest chord perpendicular to it, R < 4.224. Section 9 gives a further test using an inscribed ellipse. The convex supremum is attained.
* **Still open.** The local theorem gives no numerical neighborhood radius. The results do not identify the global maximizer or exclude all intermediate convex shapes. Disk root multiplicities outside the first two clusters play no role.

The disk values are 4.33107569 < R★ < 4.33107570 and 2.08112366 < √R★ < 2.08112367. The distinction matters when comparing the bounds above.

## How to read the argument

Sections 2–4 match the boundary traces of projection errors at the disk. The large derivative terms cancel in the averaged energy difference before any coefficients are estimated. Sections 5–7 evaluate the resulting Fourier expression, separate the lower member of the doublet and construct sharp examples. Sections 8–10 give geometric estimates independent of that expansion.

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091636/) and its [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15988) specify expert review. [Dai, Sun and Zhang](https://arxiv.org/pdf/2611.17606v2) give perforated counterexamples and ask about convex domains on p. 33. [Tanaka](https://hexagonmath.org/2612.00376v1) reports unrestricted upper bounds above the disk constant in dimension two. [MathWorld](https://mathworld.wolfram.com/Clamped-PlateEigenvalue.html) gives background. The ellipse proof invokes the planar Rayleigh inequality in [Ashbaugh, §2.4](https://arxiv.org/pdf/math/0008087). See [Buoso and Freitas, §3](https://arxiv.org/pdf/1908.06483) for known first-mode rectangle estimates. The ratio comparisons and sharp local asymptotics are the claims submitted for review.

## Reproduction

Run from this directory in a single-threaded environment.

    python -B check.py

This uses only Python's standard library. Compare stdout line by line with [check_output.txt](check_output.txt). The script verifies the scalar enclosures and inequalities, and rejects five invalid tests. It does not check the functional analysis. There is no official checking program for this problem.

An independent, optional numerical diagnostic uses mpmath 1.3.0.

    python -B ritz.py

The diagnostic uses a conformal polynomial map and finite clamped trial spaces. Its estimates of ratios of Ritz values have no certified one-sided error. See [log.md](log.md) for the method, results and limitations. No diagnostic output is needed for the proof.

OpenAI Codex assisted with research, mathematical derivation, drafting and verification. The method record contains public and reproducible work only.
