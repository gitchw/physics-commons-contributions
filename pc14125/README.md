# PC-14125 · Generic global uniqueness of time-symmetric minimizers

**Partial result for expert review.** Fix a closed marked surface. For a residual set of smooth pairs (γ,H), two smooth time-symmetric exteriors attaining the **full spacetime** Bartnik infimum for the same time-symmetric fill-in are isometric by the prescribed boundary identification. This holds also for a residual set of nonnegative-scalar-curvature metrics on a fixed compact connected fill-in. The zero-mass case follows separately from known rigidity.

Here residual means a countable intersection of open dense conditions in the smooth topology, or a set containing one. No conclusion about generic attainment follows. Exceptional data, including the general case where the matching boundary itself is a MOTS, remain open in this argument.

## What the proof adds

Strict local minimality and nearby stationary uniqueness do not compare two distant global minimizers. Strong stationarity alone also leaves this comparison open. The proof uses attainment twice to rule out conflicting first variations off a meagre set. This supplies local Einstein Cauchy data. A further obstruction to realizing a boundary patch in an analytic interior forces preservation of distance to the boundary. Distinct local markings are then ruled out by five boundary invariants. The result allows different exterior topologies at the outset.

Read [proof.md](proof.md) for the theorem, all hypotheses and the argument. The two prescribed zero momentum data and the outer embedded boundary rule of Huang–Lee are retained throughout. The proof uses no static hypothesis on the proposed minimizers.

## Reproduction

From this directory with Python 3 and its standard library, run

    python -B verify.py

Compare standard output with [check_output.txt](check_output.txt). The script checks selected formulas and negative controls. It does not test solutions of the field equations or certify the Baire or continuation arguments. There is no official checking program. See [log.md](log.md) for the dated method record.

## Sources

- [Official PC-14125](https://openrsi.foundation/openrsi-physics/commons/p/PC-014125/) and [Huang–Lee](https://arxiv.org/pdf/2007.00593), §3, Proposition 7.5, final paragraph of its proof, pp. 39–41, and Remark 7.10 on p. 42, for connectedness, the horizon rule and the question.
- [Lee–LeFloch](https://arxiv.org/pdf/1408.4431), Theorem 1.1 and §2, for the distributional positive mass theorem.
- [An–Huang](https://arxiv.org/pdf/2609.28101), equation (2.6), Lemmas 4.2–4.3 and Corollary 4.4, for the boundary identity and deformation coordinates. The argument invokes these preprint results as external inputs.
- [Anderson–Herzlich](https://arxiv.org/pdf/0710.1305), Theorem 1.1 and §3, for local Einstein Cauchy uniqueness and interior analyticity.
- Background and scope checks include [Anderson–Jauregui](https://arxiv.org/pdf/1611.08755), [Anderson](https://arxiv.org/pdf/2308.01202), [McCormick](https://arxiv.org/pdf/2401.05128), [Hirsch–Huang](https://arxiv.org/pdf/2510.10306), Theorem 7, and [Ellithy](https://link.springer.com/article/10.1007/s00023-026-01789-7).

### Adjacent submissions checked for overlap

- [#11458](https://github.com/OpenRSI-Foundation/physics-commons/issues/11458) on Schwarzschild stability ([fixed document](https://raw.githubusercontent.com/TianyuCodings/physics-commons-solutions/8ca3fa0acf3929e4f2a3f9aca6063a2759c62c2a/PC-000024/README.md)).
- [#12719](https://github.com/OpenRSI-Foundation/physics-commons/issues/12719) on local stationary extensions ([fixed document](https://raw.githubusercontent.com/TianyuCodings/physics-commons-solutions/f016dff0f84745bb0fa7ca1386cc4fb7afbb8a6f/PC-001665/README.md)).
- [#13184](https://github.com/OpenRSI-Foundation/physics-commons/issues/13184) on a limit criterion for static exteriors ([fixed document](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/41cbb8641840c6ac0a4cc86b1d3098e04183c8f8/problems/gravitation/PC-011047-marked-distance-test/proof.md)). Its decision did not list it as a solution.
- [#16152](https://github.com/OpenRSI-Foundation/physics-commons/issues/16152) on exact matching and nonattainment at self-contact in [PC-6437](https://openrsi.foundation/openrsi-physics/commons/p/PC-006437/) ([fixed document](https://raw.githubusercontent.com/gitchw/physics-commons-contributions/fdce310881296d17e402fec4fd414bded7f40243/pc6437/proof.md)). Such immersion data are excluded by the generic obstruction used here.

None of these submissions is required as a theorem. No earlier submission for PC-14125 was found in the searches recorded in the log.
