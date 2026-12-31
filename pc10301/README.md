# Seven nonmaximal lengths and asymmetric billiards

Partial result for [Physics Commons PC-10301](https://openrsi.foundation/openrsi-physics/commons/p/PC-010301/).

**曹皓玮 | 广州工商学院 | | gitchw | solver**

The full set of lengths marked by rational rotation determines each member of a constructed family of asymmetric real analytic convex billiards among all smooth strictly convex tables. There are 13 parameters up to isometry at fixed perimeter. The tables can approach the disk in every fixed smooth norm. The comparison table can have arbitrary Fourier content and is initially allowed to have zero curvature.

An orbit's rotation number does not tell us its actual impact count. [The proof](proof.md) handles this ambiguity before using any two-bounce or grazing measurements. In particular it only needs equality of the full sets at marks $1/n$ for all sufficiently large $n$, together with the presence of the seven shortest distinct reference lengths at $1/2$. The reference has eight different two-bounce lengths. Every one of the seven used here is nonmaximal.

For positive curvature the long-period input can be reduced to perimeter and fourteen linear combinations of grazing coefficients. Section 9 gives a noncongruent analytic comparison matching those fourteen quantities and perimeter exactly, with at least one of the seven short lengths missing. This does not give a pair sharing all maximal marked lengths. The full question for arbitrary smooth references remains open here.

## Reading and replay

* Sections 2–4 of [proof.md](proof.md) obtain smooth functionals of support and a coercive quadratic form on the modes above eight. Sections 5–6 address the unordered critical values of the width and provide an explicit choice of low modes.
* Sections 7–8 select an analytic tail, prove quantitative growth on the constraints and control arbitrary smooth competitors. Section 10 compares earlier results. This work uses the flat-point construction in [#14361](https://github.com/OpenRSI-Foundation/physics-commons/issues/14361) and the action expansion from [#14693](https://github.com/OpenRSI-Foundation/physics-commons/issues/14693).
* Run the following command here with standard Python 3.9 or newer, then compare the entire output to [check_output.txt](check_output.txt).

~~~text
python -B -I -S verify.py
~~~

[verify.py](verify.py) checks finite Taylor series, rank, positivity, phase relations, permutations and the example. It includes five algebraic negative controls, a sixth test rejecting an extra lift derivative in the integration by parts for (4), and an independent comparison with the curvature formulas. Expert review is required for the proof. No official checking program is listed. The smallness thresholds are qualitative.

The [public methods log](log.md) records source checks and reproducible calculations. OpenAI Codex assisted with research, proof development, verification and writing.
