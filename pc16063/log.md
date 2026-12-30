# Work log for PC-16063

All entries are dated 2026-12-30 UTC. The entries summarize public checks and mathematical results. Only the work log is included.

* **04:51:17–04:52:52** · Read the participation instructions. Used Python with bytecode disabled to filter the founding collection by numeric problem number and the accepted solutions by their problem field in snapshot fe6d01070437d333cf70b744a4fbab42156692aa. Checked the [online statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-016063/) and the public record index. The problem calls for expert review with no listed checker. All-state issue searches in the [Physics Commons repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) for the two label formats gave no same-problem submissions. The related PC-13669 asks for arbitrary polynomial times.
* **04:54:49** · Compared [1807.02932v2](https://arxiv.org/abs/1807.02932v2) with [2604.20968v1](https://arxiv.org/abs/2604.20968v1) and its [published version](https://link.springer.com/article/10.1007/s40818-026-00262-2). Checked the smallness and propagation indices in Theorem 1.1 and the analytic vector field in Proposition 3.2. Searched for subsequent work using the paper title, arXiv identifiers and combinations of periodic gravity–capillary waves, quadratic lifespan, logarithmic gain, normal forms and shell actions. No matching extension was located. These searches cannot establish priority.
* **04:57:53** · Established a summable exceptional-set estimate from differentiated dispersion relations grouped by squared radius. Used momentum to control contractions of Taylor coefficients and shell balance for the resonant terms. A direct repetition of the inverse-square theorem alone does not keep its base norm small on uniformly long intervals.
* **04:59:10–05:01:03** · Wrote the solution estimate, the two applications of the corrected-observable lemma and a conditional criterion. The higher norm may grow by a fixed factor per step, which limits the unconditional iteration to a logarithmic number of steps.
* **05:02:26** · Added a sufficient derivative allowance with an explicit dependence on the fixed analytic threshold. Read back the formulas. The estimates allow considerable loss and make no assertion of optimality.
* **05:05:10** · Ran the equivalent of the following command from the materials directory using only Python's standard library.

~~~text
python -B -I -X utf8 check.py
~~~

The six checks in [check_output.txt](check_output.txt) passed, including detection of the deliberately altered formulas. The test uses exact rational coefficients. The argument at the borderline $d=1/5$ loses the strict exponent gain, and the triad $e,e,2e$ for a unit lattice vector is exactly resonant at $g/\kappa=2$. Neither case is used in the theorem.

* **05:06:10** · Rechecked the live problem and public GitHub search using the qualifiers below, with no state restriction. Each query returned zero issues.

~~~text
repo:OpenRSI-Foundation/physics-commons is:issue "PC-16063" in:title,body,comments
repo:OpenRSI-Foundation/physics-commons is:issue "PC-016063" in:title,body,comments
repo:OpenRSI-Foundation/physics-commons is:issue "PC-13669" in:title,body,comments
repo:OpenRSI-Foundation/physics-commons is:issue "2604.20968" in:title,body,comments
~~~

The proof uses the cited mathematical results as inputs. No numerical water-wave experiment, formal proof assistant or official machine checker was used.
