# PC-9316 · All reduced braids with a dominant primary

**Proposed full solution for expert review.** At each fixed negative energy and for all positive masses with both secondary-to-primary mass ratios sufficiently small, all reduced braid classes occur at **each** sufficiently small nonzero total angular momentum. The mass threshold is independent of the relative sizes of the two secondaries. The angular momentum threshold may depend on the masses and energy and is common to every class. Both signs are included.

[Moeckel and Montgomery](https://arxiv.org/abs/1412.2263) established realization near equal masses using the three Euler configurations. In the planetary regime the heavy-middle Euler configuration loses the spiral used by that construction. The new argument uses just one of the other two. The two ends of its collinear ordering yield loops around different binary punctures. Each loop can be traversed in either direction. A finite set of these passages suffices for words of unbounded length.

## How to read the proof

The [full argument and sources](proof.md) address the [official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009316/). The main points for review are as follows.

| Sections | What needs to hold |
| --- | --- |
| 2–3 | An equilateral-to-Euler connection crosses the stable sheet and avoids all binaries, even when one secondary is much lighter than the other. |
| 4 | The two auxiliary collinear binary passages intersect transversely within the collinear problem at fixed energy. |
| 5 | Matching at a regularized section gives nonzero degree on both sides of the binary. The actual matched paths avoid collision. |
| 6 | The equilateral parabolic passage has no exceptional masses sufficiently near the planetary limit. |
| 7–8 | The common perturbation bound survives products of arbitrarily many factors. The two meridians generate the based group. |

The proof gives existence without explicit numerical thresholds. Closure is up to a common rotation of positions and velocities. It makes no claim at zero angular momentum or about realizing prescribed unreduced syzygy sequences.

## Reproduction

Run from this directory with standard Python 3. No external packages, downloads or data files are needed.

    python -B check.py

[Recorded output](check_output.txt) was produced with Python 3.14.6. [Method log](log.md) gives source and verification details. Floating-point diagnostics can vary slightly across platforms.

* [collinear.py](collinear.py) minimizes a discretized action in adjacent gaps. It estimates the slope of the section curve after rescaling neighboring half-orbits to common energy. It deliberately displays the unstable whole-grid energy estimate alongside an interior estimate. For (0.008, 0.012, 1), singular endpoints make the whole-grid estimate unstable, even reversing the sign on the coarse grid. The analytical proof is independent of both estimates.
* [check.py](check.py) also solves the collinearity equations from Cartesian accelerations, evaluates a vertical force variation, quadratures for the collision bounds, windings after squaring a binary coordinate, degree for example reflected spirals including a tangency, and two-mesh numerical transport of the spin variational planes. Controls include the equal-mass case, a zero impact parameter, and the singular zero-eigenvalue limit.

These checks are independent diagnostics for individual steps. They do not certify a periodic orbit, formally verify the proof or establish the uniform quantifiers. Physics Commons lists expert review without a checking program.
