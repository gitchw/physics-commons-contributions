# PC-91497 · Strict long-run echo bounds near truncated balls

This is a partial result for [Physics Commons PC-91497](https://openrsi.foundation/openrsi-physics/commons/p/PC-091497/). It concerns smooth positively curved rooms, unit speed, uniform wall and cosine initialization, specular probability 1/8, and the variance at a fixed number of collisions. Write Z = (7/9)Γ − 1/8.

The [proof](proof.md) establishes Z > 0 in a Hausdorff neighborhood of each fixed reference shape below. Offsets use a sphere of radius one.

* One plane at any offset −1 < t < 1. For 0 ≤ t < 1 the limiting lower bound for Z is (1−t)²/1000.
* Two parallel planes with opposite normals and offsets at least 4/5 and less than one.
* Finitely many cuts in arbitrary directions with disjoint open caps, each of depth at most 1/50. Section 7 also gives a quantitative enclosure.

For example, let Q be the unit ball cut by x₃ ≤ 1/2. Every admissible K between (1−10⁻¹²)Q and Q has **Z > 3/1000** and one-flight excess **f < 1/20**. These rooms cannot be ellipsoids. Smooth examples exist by the explicit construction in Section 7. The nonsmooth reference bodies enter only through geometric integrals.

## What changes

[Zhang and Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14433) supplies the variational formula including all correlations. Their [note](https://github.com/DelicateNorman/long-run-echo-spread/blob/22d26e850bad68a74b16c15dc87d0a2b7254f310/proof.md) proves the test f ≥ 4/49 and covers all ellipsoids. [Xie's accepted result](https://github.com/OpenRSI-Foundation/physics-commons/issues/15296) proves uniform local stability near the ball. We use the shared projection and reversal formulation from [Section 1 of that proof](https://github.com/zqxie77/physics-commons/blob/0872291187b2cbcd11d75574accb3410dde6b58e/solutions/zqxie77/PC-91497/submission/proof.md). Its local theorem serves as a comparison.

We measure the two missing segments of a line in the enclosing sphere. Chord reversal turns their difference into an orthogonal projection error. Separate estimates on planar and spherical parts bound the mirror loss for finite cuts. The explicit example stays separated from the sphere after normalization and lies below the previous large-variance threshold. The comparison for arbitrary convex rooms is still open.

## Reproduction

Use standard Python 3 (tested with 3.13.9). From this directory run

    python -B verify.py

Compare with [check_output.txt](check_output.txt). The rational tests check finite identities, Bernstein coefficients, angular bounds, enclosure constants and a finite Markov example. Independent bisection and midpoint integration are floating-point diagnostics. The displayed length-trial gap is f − (8/49)N/μ² for the geometric reference body. It is not a simulation of Γ. REJECT lines are deliberate negative controls. See [log.md](log.md) for the correction caught by these tests.

There is no official checking program. The proof of the geometric and limiting arguments requires expert review.
