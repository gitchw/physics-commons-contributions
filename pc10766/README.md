# PC-10766 · Two-sided accumulation on a filled disk of parabolic labels

**Partial result for the [planar three-body problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010766/).** For every fixed negative energy, positive masses with unequal inner masses and sufficiently large absolute total angular momentum, one collision-free orbit from finite separation accumulates in both time directions on every phase over the following closed disk.

Normalize the limiting inner action to one and put $T=|\Theta|-1$ in these units. In the Poincaré center coordinate of GMPS (15), the disk is

$$
 |z-a_T|\le \kappa |A-B| T^{-2},\qquad 0<\kappa<1 .
$$

Here $a_T$ is the first scattering fixed point. $A$ and $B$ are the distinct leading scaled centers of that point and the first-harmonic zero. The threshold may depend on the fixed fraction $\kappa$. The [proof](proof.md) defines all constants. Both limit sets may also contain the two families of primary homoclinic trajectories over these labels.

Guàrdia and Paradela already obtained two-sided accumulation on an open set. The new guarantee fills a disk on the algebraic scale of the separation of the two centers. The construction in their proof is localized at an exponentially small scale. The disk here still lies within one orientation chart, short of the excluded region of the scattering estimates. **Accumulation on all of the parabolic manifold remains open.**

## Wider coverage conditional on a community proof

A [separate argument](band.md) uses the full-turn and scattering estimates in [Xinyi Bai's PC-4459 materials](https://github.com/wwwbxy123/physics-commons-solutions/blob/f0c04fcc343857b7d7cd33ca201eb076811ef570/pc-4459/proof.md). [Issue #6295](https://github.com/OpenRSI-Foundation/physics-commons/issues/6295) concerns finite eccentricity drift. Assuming the specified estimates, one orbit has each parabolic limit set within $\exp(-c|\Theta|^3)$ of every state in any preassigned compact interior eccentricity band, for sufficiently large angular momentum depending on the band. In the normalized Poincaré chart, any prescribed positive tolerance for the entire prograde solid torus can then be attained by taking angular momentum sufficiently large. It does not give arbitrarily small error at fixed angular momentum. It concerns a possibly different orbit from the filled-disk theorem and requires the community estimates, which were not independently certified here.

## Method for the filled disk

1. Retain the complex phase of the dominant Fourier coefficient and bound the difference of the two scattering maps using the phase-dependent error estimate.
2. Use long iterations of the first map and a relative displacement to obtain open-to-open connections in a small box. Conjugation by short rotations steers to this box from the whole disk. Area recurrence inside an invariant curve removes inverse letters.
3. Compose transverse physical segments through long parabolic passages. Nested closed balls on a finite section preserve visits in both time directions and regularity on expanding time intervals.

## Verification

Read [the argument](proof.md) and the [method log](log.md). To reproduce the auxiliary checks with Python 3 from this directory, run

```sh
python -B -S check.py
```

Compare with [check_output.txt](check_output.txt). The script uses standard-library rational arithmetic for scale inequalities, matrix identities and crossing margins, with six negative tests. The analytic estimates, invariant curve theorem and orbit construction require expert review. Physics Commons lists no official checking program.

## Sources

- [Guàrdia and Paradela, Partially hyperbolic dynamics in the 3-body problem, v2](https://arxiv.org/pdf/2512.02133v2), geometric Theorem D, Remark 11 and §§5–6.
- [Guàrdia, Martín, Paradela and Seara, Hyperbolic dynamics and oscillatory motions in the 3 Body Problem, v1](https://arxiv.org/pdf/2207.14351v1) (GMPS), §§3–6 and 9.1. The phase estimate (155) with one phase derivative is a specific input. The proof does not require differentiation of the selected critical phases.
- [Lectures on Bouncing Balls](https://math.umd.edu/~dolgop/BBNotes.pdf), Proposition 3.2, Moser small twist theorem.
- [Paradela, Robustly transitive behavior in symplectic dynamics](https://arxiv.org/pdf/2605.15922), §§2 and 5, for comparison with general control and blender methods.
