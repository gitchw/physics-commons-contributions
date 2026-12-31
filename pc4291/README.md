# Exceptional metrics for Keplerian shear

**Partial solution to [Physics Commons PC-4291](https://openrsi.foundation/openrsi-physics/commons/p/PC-004291/).** In each unit-area stratum of genus at least two there is γ > 0 such that for Masur–Veech almost every base surface X, the determinant-one metric shapes on X that fail Keplerian shear have Hausdorff dimension at most **1 − γ**. We keep the marking and identify rotations. In particular, on every immersed C¹ curve in such a disk, almost every parameter works. The curve can depend on X.

At each good shape the geodesic Koopman operators converge weakly on the whole L² space through all positive real times tending to infinity. The limit is conditional expectation given the invariant sigma-algebra, which averages the position at fixed direction. This leaves open the conjecture for an arbitrary prescribed surface. The result does not give point-source equidistribution.

## What changes the dimension bound

[The proof](proof.md) uses the inverse-square flight parameter and cone decoupling from [#10440](https://github.com/OpenRSI-Foundation/physics-commons/issues/10440) and [#14321](https://github.com/OpenRSI-Foundation/physics-commons/issues/14321). The dimension-one estimate from the latter permits an entire curve of exceptions.

The new input to that argument is a second-moment estimate in terms of the **joint distribution of direction and spectral frequency**. On any base surface, a countable decomposition with ball masses bounded by constants times r^d, 1 ≤ d ≤ 2, gives exceptional dimension at most 2 − d. The [spectral theorem of Bufetov and Solomyak](https://arxiv.org/pdf/1908.09347#page=2) supplies d = 1 + γ on typical disks. The proof specifies the angular marginal, the frequency exclusions, all other inputs and the [fixed versions compared](proof.md#prior-work).

## Reproduction

From this directory with Python 3.13, run

    python -B -I -S check.py

Compare stdout with [check_output.txt](check_output.txt). The script uses the standard library only. It compares direct torus transport to spectral calculations, tests Fourier localization and moments, and includes negative controls for incorrect centering, time change, angular measure and exponent arithmetic. These finite checks cannot certify the analytic theorems or an infinite-time limit. The official verification method is expert review.

[Research and verification log](log.md)
