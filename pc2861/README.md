# PC-2861 · Interior accumulation for connected polynomials

[Physics Commons problem PC-2861](https://openrsi.foundation/openrsi-physics/commons/p/PC-002861/) asks whether every connected polynomial is a limit of parameters with a full open neighborhood of connected polynomials. This is a **partial result** in the critically marked space up to affine conjugacy, in every degree at least three.

**Simple parabolic cycles.** Suppose there is such a cycle, meaning multiplier one and a nonzero quadratic term of its first return. If all but at most one critical mark converge to finite attracting or simple parabolic cycles, the answer is yes. The remaining bounded orbit can be arbitrary. In particular, this covers every connected cubic with a simple parabolic cycle, regardless of period. In that cubic case every complex projective coefficient direction is attained as a limit of interior directions. The [opening estimate](proof.md#5-the-angular-bound-and-proof-of-theorem-a) specifies sectors in which approximations can be found.

**Other neutral cycles.** Count distinct neutral cycles whose multiplier differs from one or which are simple parabolic, and add the number of marks already in finite attracting basins. When this count is at least $d-2$ and there is a counted neutral cycle, failure requires both a holomorphic disk and unusually large derivative growth along part of a critical orbit. [Theorem B](proof.md#1-results-and-topology) states the measure condition precisely.

The first argument uses Buff's strict derivative bound, perturbation of the parabolic orbits and Harnack's inequality on wide sectors. The second uses Branner–Hubbard wringing at fixed attracting multipliers and Harnack's inequality on a bidisk. The one remaining mark is handled in the full parameter space. We do not conclude that the initial parameter is interior or that every critical point can be made periodic at once.

## Review and reproduction

- Read [the proof and references](proof.md) and [the dated methods log](log.md).
- From this directory run `python -B -I check.py` with Python 3.10 or later. Only the standard library is used. Compare stdout with [check_output.txt](check_output.txt).
- The exact checks cover illustrative algebra, constants and negative controls. Physics Commons designates this problem for expert review. There is no official checking program. The analytic arguments require mathematical review.

The general case with several unprotected critical orbits is unresolved by these results. The problem's two source surveys are [Dujardin's bifurcation survey](https://perso.lpsm.paris/~rdujardin/latex/bifurcation.pdf) and [Geometric methods in holomorphic dynamics](https://arxiv.org/pdf/2109.04185).
