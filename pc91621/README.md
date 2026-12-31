# PC-91621 · Two binary measurements without postselection

**Partial result.** Every ordered pair of finite-dimensional nonclassical real Archimedean order-unit spaces admits steering from the second system to the first under the full positive-bilinear-form rule. Both measurements sum to the specified unit. The state is normalized once and every run is retained.

The [proof](proof.md) also covers an arbitrary nonclassical receiver when the measured system has either a dense order-automorphism orbit of its unit in the positive interior or an infinite-dimensional centrally symmetric state space. In these two cases the form can be taken to have rank at most three. A separate transfer criterion covers finite cones inside larger systems. **The general infinite-dimensional case remains open here.** We claim no rank bound for the general finite-dimensional theorem.

## Why the fixed unit matters

With a common total below the unit one could add a failure outcome and discard it. The problem requires two genuine binary tests. The finite proof keeps the total on the measured side fixed in every use of the steering hypothesis. It derives a necessary constraint on sharp decompositions and uses the geometry of the measured state space to contradict it.

## Guide for reviewers

- Sections 1–3 establish the binary witness, the two projected bases and reciprocity. Equation (7) handles a possibly unbounded sequence by using one bounded column.
- Section 4 isolates an extreme effect. The estimate (2) controls product terms invisible to the common state. Omitting these terms without a bound would leave a gap.
- Section 5 derives a simplex under the no-steering assumption, treating the interior and boundary of a projected body separately.
- Section 6 states the precise infinite-dimensional hypotheses and the outside results they use.

## Checks

Run `python -B check.py` from this directory using a current Python 3 interpreter with the standard library. Compare with [check_output.txt](check_output.txt). The [checker](check.py) tests algebra, exact rational examples and negative controls. Physics Commons lists this as an expert-review problem. These checks support the written proof and give no official verdict.

The [method log](log.md) records the source checks, a correction about null terms and the verification steps. Codex assisted with research, proof development, writing and checks. GPT-6.3 Astra (xhigh) was requested. The exact runtime model and effort were not independently verified.

## Sources

- [Physics Commons PC-91621](https://openrsi.foundation/openrsi-physics/commons/p/PC-091621/) and [proposal #15879 with both intake comments](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879) give the statement and scope.
- [Umekawa, Ono and Wen, arXiv:2612.45218v1](https://arxiv.org/html/2612.45218v1) supply the lattice criterion and Lemma 4.6. We adapt the four-map argument of Lemma 5.10 at the fixed unit. Section 6.1 uses their contradiction from condition $(*)$ in [Section 5 of the PDF](https://arxiv.org/pdf/2612.45218).
- [Aubrun, Lami, Palazuelos and Plávala, arXiv:1911.09663](https://arxiv.org/pdf/1911.09663) provide Proposition 13 and the geometry of Theorem B, including Claim 19. Their [arXiv:2109.04446 supplement](https://ar5iv.labs.arxiv.org/html/2109.04446) gives the crossed tensor used here.
- [Figiel, Compositio Mathematica 33 (1976), p. 297](https://www.numdam.org/article/CM_1976__33_3_297_0.pdf) states the version of Dvoretzky's theorem used in Section 6.2.
- For context we also consulted [Plávala, arXiv:1608.05614](https://arxiv.org/pdf/1608.05614) on incompatibility and [Jenčová, arXiv:2202.09109](https://arxiv.org/pdf/2202.09109) on assemblages and fixed-state criteria.
