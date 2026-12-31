# PC-9317 · Local reachability for every fixed Newtonian beam

**Partial result for [Physics Commons PC-9317](https://openrsi.foundation/openrsi-physics/commons/p/PC-009317/).** Fix N ≥ 3, d ≥ 2, positive masses, positive energy and one incoming mass-unit direction s₋ with distinct labeled entries. All statements are on the full centered mass sphere. The straight-passage direction is ω = −s₋.

- **Noncollinear input.** The interior of the attainable set has spherical volume density one at ω. More precisely, exclude a finite union of proper linear subspaces in the tangent space, given explicitly in [Section 1](proof.md). Along every compact family of remaining unit tangent directions, all sufficiently short positive radial segments in a sphere chart are attained in the interior. The length bound can depend on the family.
- **Collinear input.** In the chart of transverse velocity relative to the incoming configuration, open products with widths proportional to λ perpendicular to the spatial line and λ² along it are attained for every sufficiently small λ > 0. This proves nonempty interior approaching ω also for these exceptional beams.
- **Trajectory conditions.** The incoming direction stays fixed. Every realizing trajectory exists for all time, is collision-free and has pairwise distinct future limiting velocities. In the constructions the minimum pair distance grows at least as a positive constant times 1/λ.

There is no conclusion here that the whole attainable set is open or dense on the sphere, that ω itself is reached, or that collinear inputs have the density-one property. Volume density at one point is a local limit of cap fractions.

## Method and prior work

The [proof](proof.md) constructs a smooth small-coupling family with the required logarithmic tails, then rescales it to Newtonian gravity at the given energy. For noncollinear inputs a polygon cycle survives in the intersection pattern of the straight-line pair collision subspaces. This forces a critical point of an exact scattering potential on each admissible slice, even if the first approximation has degenerate critical points. For collinear inputs a signed sum over triples makes the longitudinal second variation definite after removal of time shifts.

[Montgomery, draft Ch. 4](https://www.crm.cat/wp-content/uploads/2022/06/bookQ-copy.pdf) poses the problem. [Duignan et al., arXiv Section 5](https://arxiv.org/pdf/1910.05871) obtain open subsets for planar noncollinear and generic nonplanar inputs. The present statement gives local density one for every noncollinear input and an open family for every collinear input. Section 7 of the proof compares the isosceles, strong-force and earlier planar equilateral work, including the pinned PC-9318 materials. No differential cross section is claimed.

## Reproduction and limits

Read [proof.md](proof.md) for the mathematical argument. In this folder use Python 3.10 or later with the standard library only.

    python -B -X utf8 check.py

Compare stdout with [check_output.txt](check_output.txt). The tests use no network, generated data files or random inputs. The recorded run used Python 3.13.9. The checks are supporting tests for expert review. They do not prove the general theorem or supply an official checker verdict.

| Check | Independent comparison and boundary cases |
| --- | --- |
| Scaling, tails and equations (1)–(3) | Euler and equilateral hyperbolas parametrized by anomaly, including zero coupling. Direct force quadrature versus finite log differences. A finite difference of the force tests the one-form coefficient, including a rotation with zero potential derivative. |
| Equation (4) | Integer elimination of the pair parallelism constraints and direct binary boundary ranks, including configurations with collinear subsets and a fully collinear control. The code checks the polygon cycle against the entire boundary space and counts preimages of the chosen flag. |
| Slice and equation (5) | Test generic and excluded covectors, a direction inside two kernels at infinity, and an ordinary direction. |
| Equations (6)–(8) | Differentiate force integrals numerically in transverse and longitudinal directions. Integrate the original second coefficient with an explicit primitive of each free force, then take a centered difference. Compare with the triple expression, a pure time shift and an incorrect doubled factor. |
| Invalid inputs | Coinciding velocities and a zero pair impact are rejected. |

The quadrature uses 160 Gauss–Legendre nodes after the tangent substitution. Reported floating point values are reproducibility checks with tolerances in the code, without certified error bounds. The finite tests do not check a limiting flow for all parameters or the global scattering relation. See the [work log](log.md).
