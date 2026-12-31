# PC-14351 · A fixed-strip lower bound at every sufficiently large cutoff

**Partial result.** Take at least three pairwise disjoint compact convex planar obstacles with smooth positive-curvature boundaries and no eclipse. Count outgoing exterior Dirichlet wavenumber poles with algebraic multiplicity on the sheet adjacent to the positive real axis. For each 0 < ε < 1 we obtain

    #{1 ≤ Re k ≤ K, −C ≤ Im k < 0} ≥ c K^(1−ε)

for **every sufficiently large K**, with C and c fixed for the configuration and ε. This holds if the signed Dirichlet dynamical series has a pole, in particular for **all real analytic configurations** in this class, including disks. It also holds in any smooth family formed by fixing two obstacles and dilating each remaining one about its own fixed interior point by the same positive factor, outside a set of factors of Hausdorff dimension zero.

The depth may grow as O(1/ε). The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014351/) asks for exponent 1 + d_H at one fixed depth, where the two-sided unit-speed trapped set has Hausdorff dimension 1 + 2d_H. We leave that exponent and unrestricted smooth configurations unresolved.

## What changes

[Chaubet and Petkov, Theorem 1.3](https://aif.centre-mersenne.org/item/10.5802/aif.3743.pdf) exclude certain sublinear upper bounds along the full range, allowing the lower counts to be witnessed on a subsequence. A compactly supported convolution test isolates a single dynamical pole on a finite contour. The support of the smoothed periodic-ray sum then yields a signal for each prescribed large scale. A separate geometric argument isolates a normal round trip in smooth families. Both use the published wave trace comparison (B.4) and [the planar fractal upper bound](https://arxiv.org/pdf/1105.3128). See [the proof and quantitative exponent](proof.md) for all assumptions, citations and the conversion of signs and multiplicities.

## Reproduction

The card specifies expert review. There is no official checking program. From this directory run the following with Python 3.10 or newer, using only the standard library.

```text
python -I -B -S verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The [script](verify.py) checks finite examples of transform normalization, cancellation, direct ray tracing, parameter inequalities and negative controls. Its comb uses spline and tent kernels with explicit Fourier coefficients for comparison. Its disks and mock pole lists serve as tests of formulas. No numerical scattering spectrum enters the proof. The checks do not certify the analytic inputs, novelty or the theorem. The [method log](log.md) records the checks and search scope.

Prepared with OpenAI Codex assistance in research, derivation, writing and verification. No independent expert review is claimed.
