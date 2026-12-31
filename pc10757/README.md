# From affine leaf density to the ends of polynomial leaves

**Partial result for [Physics Commons PC-10757](https://openrsi.foundation/openrsi-physics/commons/p/PC-010757/).** Fix any degree d ≥ 2 in two complex variables. The Khudai-Verenov–Ilyashenko density theorem, in the form recorded by Goncharuk and Kudryashov, gives density of each affine leaf. We prove an end-by-end refinement on an open dense set of full Lebesgue measure in the affine coefficients.

- Across all leaves, exactly **2d² + d + 1 ends** converge to singularities. Each is a puncture. Every other end has every tail dense in C², and each leaf has at least one such end. At degree two this gives eleven puncture ends. They may share leaves.
- If the proposed disc-or-cylinder topology holds at such a parameter, exactly 2d² + d + 1 cylinders each have one puncture end. Infinitely many more have two dense ends, using Goncharuk and Kudryashov's independent cycles. This conclusion about cylinders is conditional.

The proof uses the invariant line at infinity and its noncommuting peripheral holonomy. The open full-measure set also requires simple singularities with nonreal eigenvalue ratios and density of all affine leaves. Section 4 checks these conditions. No projective open set is transferred to the affine space.

## What would settle the question

Full measure, residuality and density of parameters satisfying the proposed topology are equivalent here. More precisely, it suffices and is necessary to prove **both** statements below, potentially on different dense sets.

1. Parameters with at least one leaf of finite first Betti number are dense.
2. Parameters where every affine leaf has abelian holonomy are dense.

The parameter argument combines Ilyashenko's covering theorem with the countable holonomy method used by Firsova. Outside the interior of the failure set, every failure lies in a countable union of proper local complex hypersurfaces. Multiple fixed points are included.

There is a quantitative obstruction to the first test. On the open full-measure set above, if a noncontractible affine loop has identity holonomy, then **every leaf** has infinite first Betti number. In every dense end, for one fixed starting point per tail and each n ≥ 1, at least 2^(n−1) disjoint, homologically independent loops of bounded length can be reached within length Cn. All these paths stay in one compact regular region for the field. This extends an end obstruction familiar from Alvarez and Brum's compact minimal laminations to the singular affine setting, allowing the exceptional punctures.

Neither density test is settled here. The result does not establish the almost-everywhere disc-or-cylinder assertion or produce an open counterexample.

## Reading and reproduction

[The proof](proof.md) gives the parameter argument in §3, the end theorem in §§4–5, the short-loop dichotomy in §6 and the density criterion in §7. [The method log](log.md) records the public checks. Expert review is required.

From this directory run the following with standard-library Python 3.

```text
python -B -S check.py
```

Compare with [check_output.txt](check_output.txt). Floating-point gaps are rounded and the script tests tolerances. All tests run serially. The [script](check.py) independently integrates two return orders from affine coefficients, checks a local branch count in homogeneous coordinates, and tests multiple roots, finite deletions from a binary tree and cellular homology. Commuting, split, overlapping and annulus controls illustrate failures of weaker arguments. These are finite diagnostics. They cannot certify genericity, global topology or the proof.

## Sources and scope

- [Physics Commons, PC-10757](https://openrsi.foundation/openrsi-physics/commons/p/PC-010757/), the formulation, coefficient quantifier and attribution to Problem 13. [Crossref metadata for Ilyashenko's 2008 list](https://api.crossref.org/works/10.1088/0951-7715/21/7/t01) was checked. The full 2008 text was unavailable. See also [his 2024 foreword, pp. v–vi](https://content.e-bookshelf.de/media/reading/L-22725409-990c03d494.pdf).
- [Ilyashenko, covering manifolds, Theorem 1.1](https://www.tmna.ncu.pl/static/files/v11n2-11.pdf) supplies the Hausdorff space of based universal covers. [Firsova, §§4.1–4.3](https://arxiv.org/pdf/1105.2019) gives the countable holonomy approach and pair test in the analytic setting.
- [Goncharuk and Kudryashov, Cheap Complex Limit Cycles](https://arxiv.org/pdf/1702.00897), Definition 3, Corollary 1 and Theorem 2, for local linearization, independent cycles and the classical affine density theorem. [Their bounded limit cycles paper](https://arxiv.org/pdf/1504.03313), Lemma 4 and §4.1, treats noncommuting peripheral germs and rescaling. [Their genus paper](https://arxiv.org/pdf/1407.7878), Theorems 1 and 3 and §2.2, gives dense high genus, symmetry results and the chart at infinity.
- [S. Alvarez and J. Brum, Proposition 2.3](https://arxiv.org/pdf/2005.09050) gives the isolated-end and genus comparison for compact minimal hyperbolic laminations. [Sibony and Wold, Theorem 1.2](https://arxiv.org/pdf/1612.00439) treats a different compact setting.
- [Dinh and Sibony, §4](https://arxiv.org/pdf/1807.05640) distinguishes the two parameter spaces. [Rodríguez Guzmán, Theorems 1–2](https://arxiv.org/pdf/1909.10610) concerns invariant curves and logarithmic foliations. [A. Alvarez and B. Deroin, Theorem 9.5](https://arxiv.org/pdf/2303.09313), [Gehlawat, proof of Theorem 1.2](https://arxiv.org/pdf/2609.35597) and [his December follow-up, abstract](https://arxiv.org/abs/2612.26468) concern the projective regime.

OpenAI Codex assisted with literature review, the proofs, writing and finite tests. No session export is included.
