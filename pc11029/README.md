# PC-11029 · Uncountably many recurring spike sheets in one vacuum solution

**Yes.** In one smooth spatially inhomogeneous four-dimensional Ricci-flat metric, two Cantor families of fixed spatial sheets carry infinitely many narrowing spike transitions. Every sheet in the first family crosses every sheet in the second. A fixed normal timeline at a crossing sees both types infinitely often on the way to the spacelike singular end.

For a sheet with incoming Kasner parameter $y$, the centre goes from $y$ to $y-2$ while fixed off-sheet neighbours exhibit the intermediate $y-1$ on the selected visits. In the spatial label chart the set admitting inhomogeneous pointed limits under the normalization of [Theorem 2](proof.md#9-one-aperiodic-metric-carrying-uncountably-many-sheets) has Hausdorff dimension two and zero volume. The result is local, with at least one spacelike Killing field. It does not require a geodesic centre or establish stability under perturbations.

## What is added

[Physics Commons issue #16137](https://github.com/OpenRSI-Foundation/physics-commons/issues/16137) already reports a type VIII inversion for every periodic orbit. Its [fixed proof](https://github.com/sultan11th/physics-commons-research/blob/d7d941145cd9fe437f3d0f21971fbffc1aa3477d/pc-11029/proof.md) gives a quadratic estimate and treats a relatively open sheet excluding zeros for other vertices. We credit that mechanism. Our periodic model treats the intersection of two such sheets. The main theorem then uses one **aperiodic** orbit and selects a Cantor set of returns in each of two independent spatial coordinates. In particular the uncountable families occur for the same initial data. The dimension bound uses a covering by shrinking strips. We claim no priority for bare existence. Two other relevant preprints are [Li on polar returns](https://hexagonmath.org/2612.03823v2) and [Li on repeated spikes](https://hexagonmath.org/2612.10818v2).

Li also gives an upper bound of two for a different exceptional-label criterion in a specified neighbourhood of data ([source, lines 102–126](https://hexagonmath.org/api/v1/works/2612.10818v2/source?path=part07a-analytic-data.tex)). Our equality is for the pointed-limit test in this particular solution. No equivalence of the tests or inclusion in that neighbourhood is assumed.

## How to read and reproduce

- [Written proof and sources](proof.md). Sections 2–3 construct the orbit by nested intervals. Sections 4–8 verify the vacuum metric, singular end, local limits and curvature. Section 9 gives the main aperiodic theorem. Section 10 compares the prior claims.
- [Research notes](log.md) record public sources, dates and checks.
- From this folder run `python -B -I -X utf8 check.py` with Python 3.13 or a compatible Python 3. The [checker](check.py) needs only the standard library. Compare with [the recorded output](check_output.txt).
- [The official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011029/) uses expert review. The local script checks algebra, finite samples of the symbol rule, and second derivatives of an explicit limit metric in exact arithmetic. It also verifies both constraint identities by polynomial interpolation on 1,125 exact grid points. It rejects four mutations, including an incorrect scalar-curvature derivative. The shooting, spacetime convergence, infinite recurrence and Hausdorff dimension are proved on paper.

The construction and writing used OpenAI Codex with AI assistance. The notes distinguish local checks from external review.
