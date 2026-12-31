# PC-91645 · Periodic multipliers of outer billiards

**Partial result.** A residual set of C² support functions with strictly positive curvature radius has a positive hyperbolic orbit of every reduced winding type 0 < p/q < 1/2. All primitive return traces are algebraically independent over the rationals, in the sense of finite lists of distinct orbits. The same holds after almost every small smooth random perturbation specified in the [proof](proof.md). This also settles the generic statement of Conjecture 5.15 in the smooth topology.

There is a separate deterministic result. In a sufficiently small C⁵ support-function neighborhood of each ellipse, **every nonellipse** has a positive hyperbolic and an elliptic orbit of the same least period. Theorem A also covers quantified C² perturbations and a second range using only C² and C¹ bounds. No conclusion for all nonelliptic C² tables is claimed.

## Main steps

- Use a signed area action and compute its periodic and antiperiodic Hessian determinants. They detect trace − 2 and trace + 2 respectively. For PC-91645 exactly the first must be nonzero.
- For the local result, choose a dominant weighted Fourier coefficient and a coprime winding number near a half turn. Rescaling consecutive angle differences gives a uniform inverse on the zero-mean space. Two critical points of opposite signs survive the higher harmonics and nonlinear errors.
- For the global generic result, repeated contacts impose an additional independent constraint on support heights. On configurations without repetitions, vary second derivatives in disjoint blocks while fixing heights and slopes. The argument uses only C¹ parameter charts even at C² base tables.

## Reproduce

Run from this directory with Python 3.10 or later and the standard library.

```sh
python -B -I verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The checker is an author-supplied consistency test. Exact rational tests compare Cartesian derivatives with both Hessian determinants and include failed examples. Floating-point tests solve the full midpoint equations for ten mixed harmonic tables and compare the two linearizations. They do not establish the theorem, enclose the roots rigorously or supply numerical smallness thresholds. See [proof.md](proof.md) for the argument and [log.md](log.md) for the dated record.

## Sources and attribution

- [PC-91645](https://openrsi.foundation/openrsi-physics/commons/p/PC-091645/) and [Xiaotian Li's proposal #15976](https://github.com/OpenRSI-Foundation/physics-commons/issues/15976) specify the least-period test and expert review.
- L. Baracco, O. Bernardi, A. Chavez Caliz, C. Fierobe, A. Sorrentino and S. Tabachnikov, [Dissipative outer area billiards](https://arxiv.org/html/2612.25586v1#S5.SS3), v1, 15 December 2026. See Theorem 5.5, Corollary 5.10, Proposition 5.11 and Conjectures 5.14–5.16. They propose a transversality approach to 5.15 and give the implication used here for 5.16.
- Bo Chen, [PC-12481, #8856](https://github.com/OpenRSI-Foundation/physics-commons/issues/8856), [fixed proof, §§1–2](https://github.com/bochencs/pc12481-outer-billiard-coexisting-rational-curves/blob/831b69975e86dc60e15e8da0ef5696f36ea647f6/PROOF.md). The fixed-period tangent-area reduction and cyclic averaging are prior work. Here the period is selected from the table, the estimates are uniform in that period and the signs of both periodic and antiperiodic determinants are controlled.
- M. Bialy, [Integrable Outer billiards and rigidity](https://arxiv.org/pdf/2306.12494), Theorem 1.1, assumes a full invariant foliation. We use no implication from degeneracy to such a foliation.
- For comparison, [Generic properties of planar symplectic billiards](https://arxiv.org/abs/2607.21223) by L. Baracco, O. Bernardi and J. P. Gaivão and [Generic Oval Billiards](https://arxiv.org/abs/0705.0948) by M. J. Dias Carneiro, S. Oliffson Kamphorst and S. Pinto-de-Carvalho study different maps. Their generic conclusions are not used as theorems about this map.

The December 31 search found no earlier proof of these outer-area statements. This is a search outcome, with no claim of priority. The proposed results are subject to expert review. OpenAI Codex assisted with research, proofs, drafting and checks.
