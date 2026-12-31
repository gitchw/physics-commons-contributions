# PC-13249 · Uniform small balls and a spectral test at the requested radius

**Partial result, for expert review.** On any smooth closed connected strictly negatively curved surface, take any orthonormal Laplace eigenbasis, including arbitrary complex bases in repeated eigenspaces. Put k = √λ, T = log k, L = log T and R = L log(L) / T. On one natural-density-one set the ball mass divided by its normalized area converges to one uniformly over all centers and all radii from R to a small fixed constant. This includes every fixed logarithmic exponent below 1.

**At the exact radius r = λ^(−1/2+ε)** with fixed 0 < ε < 1/2, [Theorem 2](proof.md#1-results) isolates the remaining obstruction in a finite band of spatial frequencies of the intensity,

    1/R < κ < 2L/r = o(k).

The approximation error in supremum norm is o(1) times **one plus** the largest relative discrepancy. An absorption argument makes the [original conjecture](https://openrsi.foundation/openrsi-physics/commons/p/PC-013249/) equivalent to the vanishing of a bounded Cesàro mean of explicit spatial norms of order 2⌈log(1/r)⌉. This preserves the relative error, every center and a single set of indices. **The vanishing of that scalar is open here.** The proven radius R is much larger than r. Neither the endpoint R = 1/T nor a power-law equidistribution theorem is claimed.

## Method and comparison

A geodesic typically spends O(R) time in a single passage. Bounding the angular cost of each return on the universal cover gives factorial moment control within a time block. Exponential mixing across alternating blocks then works at moment order proportional to log T. An operator truncation transfers the resulting tail bound to an arbitrary eigenbasis. At the requested radius the argument changes. Rescaled eigenfunctions cannot put a fixed fraction of the largest local mass in a vanishingly thin circular shell. This permits a smooth spectral cutoff while retaining the disk transform, including its sign changes. The logarithmic result removes low spatial frequencies.

- [Hezari, §1.5](https://arxiv.org/pdf/1606.08066) poses the scale question and records the baseline. [Chatzakos, Frot and Raulf, §1.2, (1.11)](https://arxiv.org/pdf/2007.11473) discuss the general and arithmetic settings.
- [Han, Corollary 1.9](https://arxiv.org/pdf/1410.3911) gives uniform comparability for logarithmic exponents below 1/6 on surfaces. [Hezari and Rivière, Proposition 2.1 and §3](https://arxiv.org/pdf/1411.4078) treat exponents below 1/4. Their Appendix A supplies the method for separating correlations. The gain here comes from the return estimate and an explicit dependence on the growing order. A finer net alone would not give the new range.
- [Liverani, §2 and p. 1284](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n3-p06.pdf) supplies the contact Anosov estimate. [Calegari, §5](https://math.uchicago.edu/~dannyc/courses/riem_geo_2013/riem_geo_notes.pdf) gives the geometric background. [Zworski, Chapters 4, 5, 9, 13 and 14](https://math.jhu.edu/~lindblad/633/Zworski_final.pdf) supplies the semiclassical ingredients. The [proof](proof.md) specifies the norms and checks the hypotheses.

[PC-14047](https://openrsi.foundation/openrsi-physics/commons/p/PC-014047/) asks about fixed position tests on all sequences on real hyperbolic manifolds. [PC-5598](https://openrsi.foundation/openrsi-physics/commons/p/PC-005598/) asks for fixed phase-space tests on all such sequences and uses λ for the wavenumber. The present problem allows variable negative curvature in dimension two and density-zero exceptions. Its shrinking-ball test is sensitive to errors invisible to fixed tests. There is no Hecke assumption.

## Reproduction

From this directory, with a standard Python 3 installation, run

    python -B check.py

Compare stdout with [check_output.txt](check_output.txt). See [log.md](log.md) for timing, comparisons and verification limits. The finite tests include deliberately incorrect variants. They do not validate the infinite-dimensional arguments, certify a spectral sequence or provide an official verdict.
