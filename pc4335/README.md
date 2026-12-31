# PC-4335 · Scattering from a lower bound on triple diameters

**Partial result for [Physics Commons PC-4335](https://openrsi.foundation/openrsi-physics/commons/p/PC-004335/).** Fix any $N\ge4$ and any positive masses in three dimensions. Let $D$ be the smallest diameter of any three bodies. In one time direction, at maximal classical lifetime $T$, test whether

$$
\liminf_{t\uparrow T} D(t)/(1+t)^a>0
\quad\text{for some }a>2/7.
$$

Except on a countable union of closed null subsets of the **full initial-data space**, this test is equivalent to complete scattering into singles and bound Kepler binaries in that direction. The same holds at both ends simultaneously, using elapsed time in each direction. Centers have distinct limiting velocities with at most logarithmic position errors. Binary convergence includes phase. An explicit parabolic square shows why exceptions are necessary.

The scattering set is open. Consequently the original residual-set question is equivalent to asking whether the forward test holds on a positive-volume subset of **every** nonempty open set. We have not proved this local condition. A four-body consequence is that at positive energy in the rest frame, almost every failure of forward scattering has a triple of negative limiting internal energy that returns to bounded diameter along a sequence while the fourth body separates linearly.

## How the argument works

The [proof](proof.md) uses a corrected pair energy to handle very close binary passages. A weighted force estimate separates the remaining centers at least at the parabolic scale inside each equal-velocity group. At this scale the proof bounds terminal volume by successively conditioning on the slower coordinates of the linearization. The estimate allows different time-dependent forcing for every trajectory. It needs neither isolated central configurations nor uniform control of derivatives of the binary phases. Bounds on entire finite histories permit taking closed null covers, which supplies the category assertion separately from the volume assertion.

## Relation to other work

The problem sources and the four mathematical inputs are listed in [Section 9](proof.md#9-sources). The following comparisons delimit the claim.

- [#6086, fixed proof](https://raw.githubusercontent.com/wwwbxy123/physics-commons-solutions/685c24c47936a2eebb84dd9ab2fba6fd31e6c04c/pc-10252/proof.md) studies superhyperbolic motion. Excluding velocity blowup still allows many bodies at equal asymptotic velocity. Here even equal-velocity groups perturbed by bound binaries are tested for parabolic exceptions.
- [#11261, Sections 5–6](https://raw.githubusercontent.com/bochencs/pc90838-three-body-quantitative-escape-analytic-accessibility/7f5def65819681990dc3ad183adb3969d577ddb5/modules/PROOF-90838.md) bounds three-body flux near central configurations on constrained levels. Our estimate concerns ambient terminal volume for arbitrary numbers of centers and uses several spectral cuts. [#12819](https://raw.githubusercontent.com/yuema137/physics-commons-tasks/5122889b7604d70d1b31c385bc9a7654437d750b/results/pc-090838-escape-phase/phase.txt) separates direct escape from first return in the three-body problem. [#14201](https://raw.githubusercontent.com/hmyuuu/OP/a1888b07b8b5eb8384c76271c6f2f1f73605ff42/problems/pc-010765-inner-planet-collision-near-polar-diffusion/proof.md) constructs a spatial four-body collision in a planetary regime.
- Positive measure of quasi-periodic motions in a planetary regime, as in [Pinzari's announcement](https://www.aimsciences.org/article/doi/10.3934/era.2015.22.55), does not imply that bounded motions contain an open set. A single invariant torus of positive codimension has empty interior. Neither that observation nor a finite-time stability estimate settles the interior of the whole bounded set. A nonempty open set of permanently bounded triples would obstruct the conjecture. No such set is established here.

## Reproduction

Use Python 3.10 or later, standard library only, from this folder.

~~~text
python -B -S verify.py
~~~

Compare the output with [check_output.txt](check_output.txt). The script checks selected identities, exponents and negative examples using exact rational arithmetic. It does not prove the dynamical estimates. The official review is by experts. See the [work log](log.md) for source and test history.
